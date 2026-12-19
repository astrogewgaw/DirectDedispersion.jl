# Benchmarks of the dedispersion engine on random 8-bit data.
#
# Run from the repository root with, for example:
#
#     julia --project=bench -t auto bench/bench.jl

using Pkg
# `[sources]` in bench/Project.toml needs Julia 1.11; before that, it is
# ignored and the registered release would be benchmarked instead.
VERSION < v"1.11" && Pkg.develop(; path = dirname(@__DIR__))
Pkg.instantiate()

using BenchmarkTools
using DirectDedispersion

const fₕ, Δf, δt = 498.4375, 200.0, 1.31072e-3

const CASES = [
    (nf = 128, nt = 2^18, dms = [1000.0]),
    (nf = 128, nt = 2^18, dms = range(0, 1000, 256)),
    (nf = 1024, nt = 2^16, dms = range(0, 500, 512)),
]

println("Threads: ", Threads.nthreads())
for (; nf, nt, dms) in CASES
    It = rand(UInt8, nt, nf)
    plan = DDPlan(fₕ, Δf, nf, δt, dms)
    out = Matrix{Int32}(undef, nsamples(plan, nt), ndms(plan))
    t = @belapsed dd!($out, $(transpose(It)), $plan)
    rate = nf * nsamples(plan, nt) * ndms(plan) / t
    println(
        plan,
        ", nt = ",
        nt,
        ": ",
        round(1.0e3t; sigdigits = 3),
        " ms (",
        round(rate / 1.0e9; sigdigits = 3),
        " G channel-samples/s)",
    )
end
