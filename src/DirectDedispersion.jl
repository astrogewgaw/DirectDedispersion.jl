"""
Direct dedispersion of radio dynamic spectra, into a single dedispersed time
series ([`dd`](@ref) at one DM) or a DM transform ([`dd`](@ref) over a DM
range). Both run on one tiled, multithreaded engine ([`dedisperse!`](@ref))
driven by a precomputed [`DDPlan`](@ref).
"""
module DirectDedispersion

export DDPlan, dd, dd!, dedisperse, dedisperse!, ndms, nsamples

include("plan.jl")
include("kernels.jl")
include("engine.jl")

"""
    dd(I, fₕ, Δf, δt, dm)

Dedisperses the `nf × nt` dynamic spectrum `I` at DM `dm` into a time series of
`nt - maxdelay` fully dedispersed samples. `fₕ` is the centre of the highest
channel (the first row of `I`), `Δf` the total bandwidth (both in MHz), and
`δt` the sampling time (in seconds).

See [`dedisperse`](@ref) to skip the transpose of `I`, for data already stored
as `nt × nf`.
"""
dd(I::AbstractMatrix, fₕ, Δf, δt, dm::Real) =
    vec(dedisperse(permutedims(I), DDPlan(fₕ, Δf, size(I, 1), δt, [dm])))

"""
    dd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms)

DM transform of the `nf × nt` dynamic spectrum `I`, over `ndms` DMs evenly
spaced from `dmₗ` to `dmₕ`: an `(nt - maxdelay) × ndms` matrix, with each
column the time series at one DM. Arguments are as for the single-DM `dd`.
"""
dd(I::AbstractMatrix, fₕ, Δf, δt, dmₗ, dmₕ, ndms::Integer) =
    dedisperse(permutedims(I), DDPlan(fₕ, Δf, size(I, 1), δt, range(dmₗ, dmₕ, ndms)))

"""
    dd!(X, I, fₕ, Δf, δt, dm)

In-place version of the single-DM [`dd`](@ref): `X` must have length
`nt - maxdelay`.
"""
function dd!(X::AbstractVector, I::AbstractMatrix, fₕ, Δf, δt, dm::Real)
    dedisperse!(reshape(X, :, 1), permutedims(I), DDPlan(fₕ, Δf, size(I, 1), δt, [dm]))
    X
end

"""
    dd!(DMT, I, fₕ, Δf, δt, dmₗ, dmₕ)

In-place version of the DM-transform [`dd`](@ref), over `size(DMT, 2)` DMs from
`dmₗ` to `dmₕ`. `DMT` must have `nt - maxdelay` rows.
"""
dd!(DMT::AbstractMatrix, I::AbstractMatrix, fₕ, Δf, δt, dmₗ, dmₕ) =
    dedisperse!(DMT, permutedims(I), DDPlan(fₕ, Δf, size(I, 1), δt, range(dmₗ, dmₕ, size(DMT, 2))))

end
