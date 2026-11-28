<div align="center">
<h1><code>DirectDedispersion.jl</code></h1>
<h4><i>Direct dedispersion, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]

<br/>
</div>

<div align="justify">

This package implements the **direct dedispersion algorithm** in pure Julia. Quoting from [**Barsdell et al. (2012)**](https://doi.org/10.1111/j.1365-2966.2012.20622.x):

> The direct dedispersion algorithm operates by directly summing frequency channels along a quadratic dispersion trail for each time sample and dispersion measure. In detail, the algorithm computes an array of dedispersed time series $D$ from an input data set $A$ according to the following equation: 
>$$\boxed{D_{d, t} = \sum_{\nu}^{N_{\nu}} A_{\nu, t + \Delta t(d, \nu)}}$$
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

ts = dedisp(I, fₕ, Δf, δt, dm)                 # dedispersed time series at one DM
DMT = dedisp(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms)     # DM transform: one column per DM
```

Only **fully dedispersed** samples are returned: every frequency channel contributes to each one. So the output has `nt - maxdelay` samples, where `maxdelay` is the dispersion delay across the band at the highest DM, in samples. The DM transform is an `(nt - maxdelay) × ndms` matrix, so each DM's time series is a contiguous column. Data with fewer than `maxdelay + 1` samples throws an `ArgumentError`.

Both run on one cache-tiled, SIMD-vectorised and multithreaded engine, modelled on the direct dedispersion (DDMT) CPU engine in [**`dmt`**][dmt]. Start Julia with `-t auto` to use every core. To dedisperse data repeatedly with the same parameters, build the plan once:

```julia
plan = DDPlan(fₕ, Δf, nf, δt, dms)          # delay tables and DM tiling
out = dedisp(I, plan)                       # nsamples(plan, nt) × ndms(plan)
dedisp!(out, I, plan)                       # in place
```

The engine reads each channel's samples contiguously, so an `nf × nt` matrix is transposed once before dedispersion. If your data is already stored time-first (`nt × nf`, as `It`), pass it as a lazy transpose, `transpose(It)` or `It'`, and no copy is made:

```julia
out = dedisp(transpose(It), plan)
```

8-bit data is summed exactly into `Int32` outputs. Floating-point data keeps its own precision.

## Examples

> [!NOTE]
> The plots below were made with v0.0.x, which also returned the partially dedispersed samples at the end of the data. Since v0.1.0 those samples are dropped.

Here is an example of the same time series, obtained via `DirectDedispersion.jl` and [**`PRESTO`**][presto], respectively, from 30 seconds of simulated FRB data. The FRB has a DM of 1000 pc cm$^{-3}$, and an arrival time of 5 seconds:

<br/>

|   |   |
| - | - |
| ![Plot: Example dedispersed time series via DirectDedispersion.jl](./assets/example_dd.png) | ![Plot: Example dedispersed time series via PRESTO](./assets/example_presto.png) |

The slight incline in both plots is due to the fact that the DM of the simulated FRB is quite high, and the length of the file is low. Thus, we run out of samples to add as we go to lower frequency channels. In fact, the dispersion delay across the band at this DM (about 29.4 s) is longer than the file, so v0.1.0 and later return no fully dedispersed samples for it. The simulation was carried out using the [**`simulateSearch`**](https://bitbucket.csiro.au/projects/PSRSOFT/repos/simulatesearch/browse) library, and is included in this package as a part of its testing suite [**here**](./test/data/frb.fil). The time series from [**`PRESTO`**][presto] was obtained by using the following command:

```bash
prepdata -dm 1000.0 -nobary frb.fil -o frb.dedisp
```

Here is another example, this time using real data taken for **FRB180916**, from the **Giant Metrewave Radio Telescope (GMRT)**:

|   |   |
| - | - |
| ![Plot: Example dedispersed time series for FRB180916 via DirectDedispersion.jl](./assets/frb180916_dd.png) | ![Plot: Example dedispersed time series for FRB180916 via PRESTO](./assets/frb180916_presto.png) |

</div>

[gitmoji]: https://gitmoji.dev
[presto]: https://github.com/scottransom/presto
[dmt]: https://github.com/pravirkr/dmt
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/DirectDedispersion.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/DirectDedispersion.jl?style=for-the-badge
