"""
    DDPlan(fₕ, Δf, nf, δt, dms)
    DDPlan(fₕ, Δf, nf, δt, dmₗ, dmₕ, ndms)
    DDPlan(spec::DynamicSpectrum, dms)
    DDPlan(spec::DynamicSpectrum, dmₗ, dmₕ, ndms)

Precomputed delay tables and DM tiling for direct dedispersion of `nf`
channels, sampled every `δt` seconds, at each DM in `dms` (pc cm⁻³), or at
`ndms` DMs evenly spaced from `dmₗ` to `dmₕ`. A `DynamicSpectrum` `spec` gives
its own band and sampling time.

Channel `c` (`1 ≤ c ≤ nf`) is centred at `fₕ - (c - 1) * Δf / nf` MHz, so `fₕ`
is the centre of the highest channel and `Δf` is the total bandwidth. Delays are
measured relative to `fₕ`, rounded to the nearest sample.

DMs are sorted and grouped into tiles of `tdm` trials whose per-channel delay
spread is at most one time tile, so that every trial in a tile can be summed
from one staged window of each channel.
"""
struct DDPlan <: AbstractDedispersionPlan
    nf::Int
    dms::Vector{Float64}
    order::Vector{Int}          # tile slot → DM index (DMs sorted ascending)
    delays::Matrix{Int}         # nf × ndm, in the order of `dms`
    tdm::Int                    # DM trials per tile
    spread::Int                 # largest delay spread inside any tile
    base::Matrix{Int}           # nf × ntiles: smallest delay in the tile
    spreads::Matrix{Int}        # nf × ntiles: largest minus smallest delay
    offs::Matrix{Int}           # nf × ndm (slot order): delay minus base
    maxdelay::Int
end

"""Samples per time tile: the output length of one unit of work."""
const TIME_TILE = 512

"""Largest number of DM trials that share one set of staged windows."""
const MAX_TILE_DM = 256

function DDPlan(fₕ::Real, Δf::Real, nf::Integer, δt::Real, dms::AbstractVector{<:Real})
    checkband(fₕ, Δf, nf, δt)
    checkdms(dms)

    dms = collect(Float64, dms)
    ndm = length(dms)
    freqs = [chanfreq(fₕ, Δf, nf, c) for c in 1:nf]
    delays = [delay(f, fₕ, δt, dm) for f in freqs, dm in dms]
    order = sortperm(dms)

    tdm, spread = choose_tile(delays, order)
    ntiles = cld(ndm, tdm)
    base = zeros(Int, nf, ntiles)
    spreads = zeros(Int, nf, ntiles)
    offs = zeros(Int, nf, ndm)
    for t in 1:ntiles
        slots = tile_slots(t, tdm, ndm)
        for c in 1:nf
            lo, hi = extrema(delays[c, order[s]] for s in slots)
            base[c, t] = lo
            spreads[c, t] = hi - lo
            for s in slots
                offs[c, s] = delays[c, order[s]] - lo
            end
        end
    end
    return DDPlan(nf, dms, order, delays, tdm, spread, base, spreads, offs, maximum(delays))
end

"""Tile slots (indices into the sorted DM order) covered by tile `t`."""
tile_slots(t, tdm, ndm) = ((t - 1) * tdm + 1):min(t * tdm, ndm)

"""
    choose_tile(delays, order)

Largest power-of-two DM tile (up to [`MAX_TILE_DM`](@ref)) whose per-channel
delay spread is at most [`TIME_TILE`](@ref) samples, with that spread.
"""
function choose_tile(delays, order)
    ndm = length(order)
    t = MAX_TILE_DM
    while t ≥ 2
        if t < 2ndm
            s = tile_spread(delays, order, t)
            s ≤ TIME_TILE && return t, s
        end
        t ÷= 2
    end
    return 1, 0
end

function tile_spread(delays, order, tdm)
    ndm = length(order)
    s = 0
    for t in 1:cld(ndm, tdm), c in axes(delays, 1)
        lo, hi = extrema(delays[c, order[i]] for i in tile_slots(t, tdm, ndm))
        s = max(s, hi - lo)
    end
    return s
end

"""Number of channels of `plan`."""
nchans(plan::DDPlan) = plan.nf

"""Number of DM trials in `plan`."""
ndms(plan::DDPlan) = length(plan.dms)

"""DMs (pc cm⁻³) of the trials in `plan`, one per output column."""
dms(plan::DDPlan) = plan.dms

"""
    nsamples(plan, nt)

Number of fully dedispersed output samples from `nt` input samples: every
channel contributes to each of them, so this is `nt - plan.maxdelay`.
"""
nsamples(plan::DDPlan, nt::Integer) = nt - plan.maxdelay

function Base.show(io::IO, plan::DDPlan)
    return print(
        io,
        "DDPlan(",
        plan.nf,
        " channels, ",
        ndms(plan),
        " DMs in tiles of ",
        plan.tdm,
        ", max delay ",
        plan.maxdelay,
        " samples)",
    )
end
