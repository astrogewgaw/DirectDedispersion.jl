"""
Direct dedispersion of radio dynamic spectra, into a single dedispersed time
series or a DM transform ([`dedisp`](@ref)). Both run on one tiled,
multithreaded engine driven by a precomputed [`DDPlan`](@ref).
"""
module DirectDedispersion

using LinearAlgebra: Adjoint, Transpose

export DDPlan, dedisp, dedisp!, ndms, nsamples

include("plan.jl")
include("kernels.jl")
include("engine.jl")
include("transpose.jl")

"""
    dedisp(I, fₕ, Δf, δt, dm)

Dedisperses the `nf × nt` dynamic spectrum `I` at DM `dm` into a time series of
`nt - maxdelay` fully dedispersed samples. `fₕ` is the centre of the highest
channel (the first row of `I`), `Δf` the total bandwidth (both in MHz), and
`δt` the sampling time (in seconds).
"""
dedisp(I::AbstractMatrix, fₕ, Δf, δt, dm::Real) =
    vec(dedisp(I, DDPlan(fₕ, Δf, size(I, 1), δt, [dm])))

"""
    dedisp(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms)

DM transform of the `nf × nt` dynamic spectrum `I`, over `ndms` DMs evenly
spaced from `dmₗ` to `dmₕ`: an `(nt - maxdelay) × ndms` matrix, with each
column the time series at one DM. Arguments are as for the single-DM `dedisp`.
"""
dedisp(I::AbstractMatrix, fₕ, Δf, δt, dmₗ, dmₕ, ndms::Integer) =
    dedisp(I, DDPlan(fₕ, Δf, size(I, 1), δt, range(dmₗ, dmₕ, ndms)))

"""
    dedisp!(X, I, fₕ, Δf, δt, dm)

In-place version of the single-DM [`dedisp`](@ref): `X` must have length
`nt - maxdelay`.
"""
function dedisp!(X::AbstractVector, I::AbstractMatrix, fₕ, Δf, δt, dm::Real)
    dedisp!(reshape(X, :, 1), I, DDPlan(fₕ, Δf, size(I, 1), δt, [dm]))
    X
end

"""
    dedisp!(DMT, I, fₕ, Δf, δt, dmₗ, dmₕ)

In-place version of the DM-transform [`dedisp`](@ref), over `size(DMT, 2)` DMs
from `dmₗ` to `dmₕ`. `DMT` must have `nt - maxdelay` rows.
"""
dedisp!(DMT::AbstractMatrix, I::AbstractMatrix, fₕ, Δf, δt, dmₗ, dmₕ) =
    dedisp!(DMT, I, DDPlan(fₕ, Δf, size(I, 1), δt, range(dmₗ, dmₕ, size(DMT, 2))))

end
