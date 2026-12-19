# Methods on TimeDomainRadioData's containers. A `DynamicSpectrum` carries its own
# frequencies and sampling time, and is put highest-frequency first with
# `descending`, so none of `fₕ`, `Δf`, `δt` need to be passed. Output sample `t`
# is aligned with input sample `t` at the highest frequency, so results keep the
# input's start time, with that frequency as their `reffreq`.

"""
    dd(ds::DynamicSpectrum, dm) -> TimeSeries

Dedisperses `ds` at DM `dm` into a `TimeSeries` of `nsamples(ds) - maxdelay`
fully dedispersed samples.
"""
function dd(ds::DynamicSpectrum, dm::Real)
    d = descending(ds)
    x = dd(parent(d), fhigh(d), bandwidth(d), sampletime(d), dm)
    return TimeSeries(x, sampletime(d), starttime(d), dm, info(d), fhigh(d))
end
