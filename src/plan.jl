"""
    DDPlan(fₕ, Δf, nf, δt, dms)

Precomputed delay tables and DM tiling for direct dedispersion of `nf`
channels, sampled every `δt` seconds, at each DM in `dms` (pc cm⁻³).

Channel `c` (`1 ≤ c ≤ nf`) is centred at `fₕ - (c - 1) * Δf / nf` MHz, so `fₕ`
is the centre of the highest channel and `Δf` is the total bandwidth. Delays are
measured relative to `fₕ`, rounded to the nearest sample.

DMs are sorted and grouped into tiles of `tdm` trials whose per-channel delay
spread is at most one time tile, so that every trial in a tile can be summed
from one staged window of each channel.
"""
struct DDPlan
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

"""Dispersion constant, in MHz² pc⁻¹ cm³ s."""
const 𝓓 = 4.1488064239e3

"""Samples per time tile: the output length of one unit of work."""
const TIME_TILE = 512

"""Largest number of DM trials that share one set of staged windows."""
const MAX_TILE_DM = 256

"""
    delay(f, fₕ, δt, dm)

Dispersion delay of frequency `f` relative to `fₕ` (both in MHz), at DM `dm`,
in whole samples of `δt` seconds.
"""
delay(f, fₕ, δt, dm) = round(Int, 𝓓 * dm * (inv(f)^2 - inv(fₕ)^2) / δt)

function DDPlan(fₕ::Real, Δf::Real, nf::Integer, δt::Real, dms::AbstractVector{<:Real})
    nf ≥ 1 || throw(ArgumentError("need at least one channel, got nf = $nf"))
    δt > 0 || throw(ArgumentError("sampling time must be positive, got δt = $δt"))
    Δf ≥ 0 || throw(ArgumentError("bandwidth must be non-negative, got Δf = $Δf"))
    isempty(dms) && throw(ArgumentError("need at least one DM"))
    all(≥(0), dms) || throw(ArgumentError("DMs must be non-negative"))
    fₗ = fₕ - (nf - 1) * Δf / nf
    fₗ > 0 || throw(ArgumentError("lowest channel frequency must be positive, got $fₗ MHz"))

    dms = collect(Float64, dms)
    ndm = length(dms)
    freqs = [fₕ - (c - 1) * Δf / nf for c ∈ 1:nf]
    delays = [delay(f, fₕ, δt, dm) for f ∈ freqs, dm ∈ dms]
    order = sortperm(dms)

    tdm, spread = choose_tile(delays, order)
    ntiles = cld(ndm, tdm)
    base = zeros(Int, nf, ntiles)
    spreads = zeros(Int, nf, ntiles)
    offs = zeros(Int, nf, ndm)
    for t ∈ 1:ntiles
        slots = tile_slots(t, tdm, ndm)
        for c ∈ 1:nf
            lo, hi = extrema(delays[c, order[s]] for s ∈ slots)
            base[c, t] = lo
            spreads[c, t] = hi - lo
            for s ∈ slots
                offs[c, s] = delays[c, order[s]] - lo
            end
        end
    end
    DDPlan(nf, dms, order, delays, tdm, spread, base, spreads, offs, maximum(delays))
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
    1, 0
end

function tile_spread(delays, order, tdm)
    ndm = length(order)
    s = 0
    for t ∈ 1:cld(ndm, tdm), c ∈ axes(delays, 1)
        lo, hi = extrema(delays[c, order[i]] for i ∈ tile_slots(t, tdm, ndm))
        s = max(s, hi - lo)
    end
    s
end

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
    print(io, "DDPlan(", plan.nf, " channels, ", ndms(plan), " DMs in tiles of ",
        plan.tdm, ", max delay ", plan.maxdelay, " samples)")
end
