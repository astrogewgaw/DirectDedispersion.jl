"""
Direct dedispersion of radio dynamic spectra, into a DM transform or a single
dedispersed time series ([`dd`](@ref)), on a tiled, multithreaded engine driven
by a precomputed [`DDPlan`](@ref), on whole arrays or block by block
([`Dedisperser`](@ref)).

Every function takes either a plain `nf × nt` matrix with its frequencies and
sampling time, or a TimeDomainRadioData `DynamicSpectrum`, which carries them. The
latter returns a `DMTransform` or `TimeSeries`.
"""
module DirectDedispersion

using DedispersionBase:
    KDM as 𝓓,
    AbstractDedispersionPlan,
    Dedisperser,
    @dedispersion_api,
    @planforms,
    chanfreq,
    checkband,
    checkdms,
    dedisperse,
    dedisperse!,
    delay,
    process!,
    reset!,
    tforeach,
    timefirst,
    transpose_blocked
using TimeDomainRadioData:
    DynamicSpectrum,
    TimeSeries,
    bandwidth,
    descending,
    fhigh,
    info,
    sampletime,
    starttime

import DedispersionBase: dedisperse_kernel!, outeltype
import TimeDomainRadioData: dms, nchans, ndms, nsamples

export DDPlan,
    Dedisperser, dd, dd!, dedisperse, dedisperse!, dms, ndms, nsamples, process!
export reset!

include("plan.jl")
include("kernels.jl")
include("engine.jl")

@planforms DDPlan
@dedispersion_api dd dd! DDPlan

include("timedomain.jl")

"""
    dd(I, fₕ, Δf, δt, dm::Real) -> Vector

Dedisperses the `nf × nt` dynamic spectrum `I` at the single DM `dm` into a
time series of `nt - maxdelay` fully dedispersed samples.
"""
function dd(I::AbstractMatrix, fₕ::Real, Δf::Real, δt::Real, dm::Real)
    return vec(dd(I, DDPlan(fₕ, Δf, size(I, 1), δt, [dm])))
end

"""
    dd!(X::AbstractVector, I, fₕ, Δf, δt, dm::Real)

In-place version of the single-DM [`dd`](@ref): `X` must have length
`nt - maxdelay`.
"""
function dd!(
        X::AbstractVector, I::AbstractMatrix, fₕ::Real, Δf::Real, δt::Real, dm::Real
    )
    dd!(reshape(X, :, 1), I, DDPlan(fₕ, Δf, size(I, 1), δt, [dm]))
    return X
end

# The single-DM forms above also match a `DynamicSpectrum` with four numbers,
# as do the forms of `@dedispersion_api`: these settle which applies.
function dd(spec::DynamicSpectrum, a::Real, b::Real, c::Real, d::Real; kw...)
    return dedisperse(spec, DDPlan(spec, a, b, c, d; kw...))
end
function dd!(
        out::AbstractVector,
        spec::DynamicSpectrum,
        a::Real,
        b::Real,
        c::Real,
        d::Real;
        kw...,
    )
    return dedisperse!(out, spec, DDPlan(spec, a, b, c, d; kw...))
end

end
