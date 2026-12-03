"""
Direct dedispersion of radio dynamic spectra, into a single dedispersed time
series or a DM transform ([`dd`](@ref)). Both run on one tiled,
multithreaded engine driven by a precomputed [`DDPlan`](@ref).
"""
module DirectDedispersion

using LinearAlgebra: Adjoint, Transpose

export DDPlan, dd, dd!, dms, ndms, nsamples

include("plan.jl")
include("kernels.jl")
include("engine.jl")
include("transpose.jl")

"""
    dd(I, fₕ, Δf, δt, dm)

Dedisperses the `nf × nt` dynamic spectrum `I` at DM `dm` into a time series of
`nt - maxdelay` fully dedispersed samples. `fₕ` is the centre of the highest
channel (the first row of `I`), `Δf` the total bandwidth (both in MHz), and
`δt` the sampling time (in seconds).
"""
dd(I::AbstractMatrix, fₕ, Δf, δt, dm::Real) =
    vec(dd(I, DDPlan(fₕ, Δf, size(I, 1), δt, [dm])))

"""
    dd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms)

DM transform of the `nf × nt` dynamic spectrum `I`, over `ndms` DMs evenly
spaced from `dmₗ` to `dmₕ`: an `(nt - maxdelay) × ndms` matrix, with each
column the time series at one DM. Arguments are as for the single-DM `dd`.
"""
dd(I::AbstractMatrix, fₕ, Δf, δt, dmₗ, dmₕ, ndms::Integer) =
    dd(I, DDPlan(fₕ, Δf, size(I, 1), δt, range(dmₗ, dmₕ, ndms)))

"""
    dd!(X, I, fₕ, Δf, δt, dm)

In-place version of the single-DM [`dd`](@ref): `X` must have length
`nt - maxdelay`.
"""
function dd!(X::AbstractVector, I::AbstractMatrix, fₕ, Δf, δt, dm::Real)
    dd!(reshape(X, :, 1), I, DDPlan(fₕ, Δf, size(I, 1), δt, [dm]))
    X
end

"""
    dd!(DMT, I, fₕ, Δf, δt, dmₗ, dmₕ)

In-place version of the DM-transform [`dd`](@ref), over `size(DMT, 2)` DMs
from `dmₗ` to `dmₕ`. `DMT` must have `nt - maxdelay` rows.
"""
dd!(DMT::AbstractMatrix, I::AbstractMatrix, fₕ, Δf, δt, dmₗ, dmₕ) =
    dd!(DMT, I, DDPlan(fₕ, Δf, size(I, 1), δt, range(dmₗ, dmₕ, size(DMT, 2))))

end
