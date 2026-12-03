using Test
using Random
using DirectDedispersion

const fₕ = 498.4375
const Δf = 200.0
const δt = 1.31072e-3

wide(x::Integer) = Int(x)
wide(x::Real) = Float64(x)

"""Reference: `out[t, d] = Σ_c It[t + delays[c, d], c]`, one sample at a time."""
naive(It, p) = [
    sum(wide(It[t+p.delays[c, d], c]) for c ∈ 1:p.nf)
    for t ∈ 1:nsamples(p, size(It, 1)), d ∈ 1:ndms(p)
]

# FRB 010724, the Lorimer burst: 2 s of Parkes data around the burst, at a DM
# of 375 pc cm⁻³. After its SIGPROC header come 2000 spectra of 96 channels of
# 3 MHz, highest first (centred at 1516.5 MHz), one every millisecond.
lorimer() = reshape(read(joinpath(@__DIR__, "data", "frb010724.fil"))[end-96*2000+1:end], 96, :)

@testset "DirectDedispersion.jl" begin
    rng = Xoshiro(42)

    @testset "DDPlan" begin
        dms = [30.0, 0.0, 12.5, 7.0]
        p = DDPlan(fₕ, Δf, 64, δt, dms)
        f = [fₕ - (c - 1) * Δf / 64 for c ∈ 1:64]
        @test p.delays == [round(Int, DirectDedispersion.𝓓 * dm * (f[c]^-2 - fₕ^-2) / δt) for c ∈ 1:64, dm ∈ dms]
        @test all(iszero, p.delays[1, :])
        @test issorted(p.dms[p.order])
        @test p.maxdelay == maximum(p.delays)
        @test all(0 .≤ p.offs .≤ p.spread ≤ DirectDedispersion.TIME_TILE)
        @test nsamples(p, 10_000) == 10_000 - p.maxdelay
        @test ndms(p) == 4

        @test_throws ArgumentError DDPlan(fₕ, Δf, 64, δt, Float64[])
        @test_throws ArgumentError DDPlan(fₕ, Δf, 64, δt, [-1.0])
        @test_throws ArgumentError DDPlan(fₕ, Δf, 0, δt, [1.0])
        @test_throws ArgumentError DDPlan(fₕ, Δf, 64, 0.0, [1.0])
        @test_throws ArgumentError DDPlan(100.0, 200.0, 64, δt, [1.0])
    end

    @testset "matches reference: nf = $nf, ndm = $ndm" for nf ∈ (1, 5, 16, 37, 300), ndm ∈ (1, 7, 300)
        It = rand(rng, UInt8, 4097, nf)
        p = DDPlan(fₕ, Δf, nf, δt, 40 .* rand(rng, ndm))
        out = dd(transpose(It), p)
        @test eltype(out) == Int32
        @test out == naive(It, p)
    end

    @testset "eltype $T" for T ∈ (Bool, Int8, UInt16, Int16, Float32, Float64)
        It = rand(rng, T, 3001, 48)
        p = DDPlan(fₕ, Δf, 48, δt, collect(0.0:0.5:40.0))
        out = dd(transpose(It), p)
        @test eltype(out) == last(DirectDedispersion.lanetypes(T))
        @test out ≈ naive(It, p)
    end

    @testset "8-bit sums do not overflow" begin
        It = fill(0xff, 1000, 600)
        out = dd(transpose(It), DDPlan(500.0, 10.0, 600, 1e-3, [1.0, 2.0]))
        @test all(==(255 * 600), out)
    end

    @testset "blocked transpose: $T, $(m) × $(n)" for T ∈ (UInt8, Float64), (m, n) ∈ ((1, 1), (3, 1000), (65, 257), (130, 300), (64, 4096))
        A = rand(rng, T, m, n)
        @test DirectDedispersion.transpose_blocked(A) == permutedims(A)
        @test DirectDedispersion.transpose_blocked(view(A, :, 1:n÷2+1)) == permutedims(A[:, 1:n÷2+1])
    end

    @testset "layouts" begin
        I = rand(rng, UInt8, 64, 5000)
        It = permutedims(I)
        p = DDPlan(fₕ, Δf, 64, δt, range(0, 60, 31))
        ref = naive(It, p)
        @test dd(I, p) == ref
        @test dd(view(I, :, :), p) == ref
        @test dd(transpose(It), p) == ref
        @test dd(It', p) == ref
        @test dd(PermutedDimsArray(It, (2, 1)), p) == ref
        @test DirectDedispersion.timefirst(transpose(It)) === It
        @test DirectDedispersion.timefirst(PermutedDimsArray(It, (2, 1))) === It
    end

    @testset "in-place, and the plan-free methods" begin
        I = rand(rng, UInt8, 64, 5000)
        p = DDPlan(fₕ, Δf, 64, δt, range(0, 60, 31))
        ref = dd(I, p)
        @test dd(I, fₕ, Δf, δt, 0, 60, 31) == ref
        # One DM has a smaller largest delay, so a longer output.
        ts = dd(I, fₕ, Δf, δt, 30.0)
        @test length(ts) == nsamples(DDPlan(fₕ, Δf, 64, δt, [30.0]), 5000)
        @test ts[axes(ref, 1)] == ref[:, 16]

        DMT = zeros(Int32, size(ref))
        @test dd!(DMT, I, fₕ, Δf, δt, 0, 60) === DMT
        @test DMT == ref
        X = zeros(Float64, length(ts))
        @test dd!(X, I, fₕ, Δf, δt, 30.0) === X
        @test X == ts
    end

    @testset "errors" begin
        p = DDPlan(fₕ, Δf, 64, δt, [100.0])
        @test_throws ArgumentError dd(zeros(UInt8, 64, p.maxdelay), p)
        @test_throws DimensionMismatch dd(zeros(UInt8, 32, 10_000), p)
        @test_throws DimensionMismatch dd!(zeros(Int32, 10, 1), zeros(UInt8, 64, 10_000), p)
    end

    @testset "recovers a simulated burst" begin
        nf, nt, dm, t₀ = 128, 8192, 100.0, 3000
        I = rand(rng, UInt8(0):UInt8(20), nf, nt)
        p = DDPlan(fₕ, Δf, nf, δt, [dm])
        for c ∈ 1:nf
            I[c, t₀+p.delays[c, 1]] += 0x64
        end

        ts = dd(I, fₕ, Δf, δt, dm)
        @test length(ts) == nt - p.maxdelay
        @test argmax(ts) == t₀

        DMT = dd(I, fₕ, Δf, δt, 0.0, 200.0, 201)
        @test size(DMT) == (nt - DDPlan(fₕ, Δf, nf, δt, [200.0]).maxdelay, 201)
        @test Tuple(argmax(DMT)) == (t₀, 101)
    end

    @testset "FRB 010724, the Lorimer burst" begin
        I = lorimer()
        ts = dd(I, 1516.5, 288.0, 1e-3, 375.0)
        @test length(ts) == 1651
        @test argmax(ts) == 690
        p = DDPlan(1516.5, 288.0, 96, 1e-3, 0.0:5.0:750.0)
        t, d = Tuple(argmax(dd(I, p)))
        @test abs(dms(p)[d] - 375) ≤ 10
        @test abs(t - 690) ≤ 3
    end
end
