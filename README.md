<div align="center">
<h1><code>DirectDedispersion.jl</code></h1>
<h4><i>Direct dedispersion, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package implements the **direct dedispersion algorithm** in pure Julia. Quoting from [**Barsdell et al. (2012)**](https://doi.org/10.1111/j.1365-2966.2012.20622.x):

> The direct dedispersion algorithm operates by directly summing frequency channels along a quadratic dispersion trail for each time sample and dispersion measure. In detail, the algorithm computes an array of dedispersed time series $D$ from an input data set $A$ according to the following equation: 
>
> $$\boxed{D_{d, t} = \sum_{\nu}^{N_{\nu}} A_{\nu, t + \Delta t(d, \nu)}}$$
> 
>where the subscripts $d$, $t$ and $\nu$ represent dispersion measure, time sample and frequency channel, respectively, and $N_{\nu}$ is the total number of frequency channels.

Install it by typing and running:

```bash
] add DirectDedispersion
```

in the Julia REPL.

## Usage

```julia
using DirectDedispersion

# I: an nf × nt dynamic spectrum, with the highest frequency channel first.
# fₕ: centre of the highest channel (MHz), Δf: total bandwidth (MHz),
# δt: sampling time (s).

ts = dd(I, fₕ, Δf, δt, dm)               # dedispersed time series at one DM
DMT = dd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms)  # DM transform: one column per DM
```

Only **fully dedispersed** samples are returned: every frequency channel contributes to each one. So the output has `nt - maxdelay` samples, where `maxdelay` is the dispersion delay across the band at the highest DM, in samples. The DM transform is an `(nt - maxdelay) × ndms` matrix, so each DM's time series is a contiguous column. Data with fewer than `maxdelay + 1` samples throws an `ArgumentError`.

Both run on one cache-tiled, SIMD-vectorised and multithreaded engine, modelled on the direct dedispersion (DDMT) CPU engine in [**`dmt`**][dmt]. Start Julia with `-t auto` to use every core. To dedisperse data repeatedly with the same parameters, build the plan once:

```julia
plan = DDPlan(fₕ, Δf, nf, δt, dms)  # delay tables and DM tiling
out = dd(I, plan)                   # nsamples(plan, nt) × ndms(plan)
dd!(out, I, plan)                   # in place
```

The engine reads each channel's samples contiguously, so an `nf × nt` matrix is transposed once before dedispersion. If your data is already stored time-first (`nt × nf`, as `It`), pass it as a lazy transpose, `transpose(It)` or `It'`, and no copy is made:

```julia
out = dd(transpose(It), plan)
```

8-bit data is summed exactly into `Int32` outputs. Floating-point data keeps its own precision.

## The shared API

`DirectDedispersion` is built on [**`DedispersionBase.jl`**](https://github.com/astrogewgaw/DedispersionBase.jl), and has the same API as its sibling packages: only the names, `dd` and `DDPlan`, and the keywords of the plan change. Every form takes either a plain `nf × nt` matrix `I`, with the centre of its highest channel `fₕ` and its total bandwidth `Δf` (both in MHz) and its sampling time `δt` (in seconds), or a TimeDomainRadioData `DynamicSpectrum` `spec`, which carries them, in either channel order. The latter returns `DMTransform`s, with their start time, sampling time and reference frequency set.

```julia
plan = DDPlan(fₕ, Δf, nf, δt, dms)             # any vector of DMs (pc cm⁻³)
plan = DDPlan(fₕ, Δf, nf, δt, dmₗ, dmₕ, ndms)  # ndms DMs evenly spaced from dmₗ to dmₕ
plan = DDPlan(spec, dms)                       # the band and sampling of a DynamicSpectrum

out = dd(I, plan)                              # I: nf × nt, highest frequency first
out = dd(I, fₕ, Δf, δt, dms)                   # building the plan on the way
out = dd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms)
dmt = dd(spec, plan)                           # a DMTransform
dmt = dd(spec, dms)
dmt = dd(spec, dmₗ, dmₕ, ndms)
dd!(out, …)                                    # in place, for every form above

sd = Dedisperser(plan)                         # a stream, block by block
out = process!(sd, block)                      # every output sample now ready
reset!(sd)                                     # start a new stream
```

`dedisperse` and `dedisperse!` do the same as `dd` and `dd!`, for the plan of any of these packages. Delays use the dispersion constant `KDM = 4.1488064239 × 10³` MHz² pc⁻¹ cm³ s. `dd(I, fₕ, Δf, δt, dm)` and `dd(spec, dm)`, with a single DM, return a single time series (a `TimeSeries` for `spec`).

## Example

Here is the time series of **FRB 010724**, the [**Lorimer burst**](https://doi.org/10.1126/science.1147532), dedispersed by `DirectDedispersion.jl` at its DM of 375 pc cm$^{-3}$:

<br/>

![Plot: Dedispersed time series of FRB 010724 via DirectDedispersion.jl](./assets/frb010724_dd.png)

The data are 2 seconds around the burst from beam 7 of the Parkes multibeam receiver, which recorded 96 channels of 3 MHz, from 1230 to 1518 MHz, with 1-bit samples every millisecond. The burst saturated the digitisers in beam 6, the brightest, so beam 7 is used instead. The dispersion delay across the band (about 0.35 s) leaves 1651 fully dedispersed samples, and the burst peaks 0.689 s in. The data come from the [**Parkes archival FRB data**](https://dmc.datacentral.org.au/dataset/parkes-frbs-archival-data) released by Evan Keane, and are included in this package as a SIGPROC filterbank file [**here**](./test/data/frb010724.fil):

```julia
using DirectDedispersion

# Skip the SIGPROC header: the data are 2000 samples of 96 8-bit channels.
data = read("test/data/frb010724.fil")
I = reshape(data[end-96*2000+1:end], 96, :)
ts = dd(I, 1516.5, 288.0, 1e-3, 375.0)
```

The plot can be made again with [**this script**](./scripts/plot/plot_example.jl):

```bash
julia --project=scripts/plot -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/plot scripts/plot/plot_example.jl
```

</div>

[gitmoji]: https://gitmoji.dev
[presto]: https://github.com/scottransom/presto
[dmt]: https://github.com/pravirkr/dmt
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/DirectDedispersion.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/DirectDedispersion.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/DirectDedispersion.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/DirectDedispersion.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/DirectDedispersion.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/DirectDedispersion.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
