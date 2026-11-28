"""Per-task scratch buffers: staged windows, partial sums and accumulators."""
struct Scratch{W,A}
    win::Vector{W}      # (G + 1) windows of `wstride` lanes; the last stays zero
    part::Vector{W}     # tdm × TIME_TILE partial sums
    acc::Vector{A}      # tdm × TIME_TILE accumulators (empty when W === A)
    wstride::Int
end

function Scratch{W,A}(plan::DDPlan, G::Int) where {W,A}
    # Window rows an odd number of cache lines apart: rows read in step would
    # otherwise share L1 sets whenever the stride is a multiple of 4 KiB.
    line = max(1, 64 ÷ sizeof(W))
    wstride = (cld(TIME_TILE + plan.spread, line) | 1) * line
    n = plan.tdm * TIME_TILE
    Scratch{W,A}(zeros(W, (G + 1) * wstride), zeros(W, n), zeros(A, W === A ? 0 : n), wstride)
end

"""
    dedisp!(out, I, plan::DDPlan)

Dedisperses the `nf × nt` dynamic spectrum `I` at every DM in `plan` into
`out`, of size `nsamples(plan, nt) × ndms(plan)`:

    out[t, d] = Σ_c I[c, t + plan.delays[c, d]]

Only fully dedispersed samples are produced: every channel contributes to each.
Runs on `Threads.nthreads()` tasks.

The engine reads each channel's samples contiguously, so `I` is transposed
first, unless it is a lazy transpose (`transpose(It)`, `It'` or
`PermutedDimsArray(It, (2, 1))`) of time-first `nt × nf` data, which is used as
is, without a copy.
"""
dedisp!(out::AbstractMatrix, I::AbstractMatrix{<:Real}, plan::DDPlan) = _dedisp!(out, timefirst(I), plan)

"""
    dedisp(I, plan::DDPlan)

Allocating version of [`dedisp!`](@ref). Returns an
`nsamples(plan, nt) × ndms(plan)` matrix; its eltype is `Int32` for 8-bit
input, `Int64` for other integers and the input's own type for floats.
"""
function dedisp(I::AbstractMatrix{T}, plan::DDPlan) where {T<:Real}
    _, A = lanetypes(T)
    out = Matrix{A}(undef, max(0, nsamples(plan, size(I, 2))), ndms(plan))
    dedisp!(out, I, plan)
end

"""
    timefirst(I)

The `nt × nf` (time-first) layout of the `nf × nt` dynamic spectrum `I`: the
parent of a lazy transpose, or else a transposed copy.
"""
timefirst(I::AbstractMatrix) = permutedims(I)
timefirst(I::Union{Transpose{<:Real},Adjoint{<:Real}}) = parent(I)
timefirst(I::PermutedDimsArray{<:Real,2,(2, 1)}) = parent(I)

"""
    _dedisp!(out, It, plan)

[`dedisp!`](@ref) on time-first `nt × nf` data `It`.
"""
function _dedisp!(out::AbstractMatrix, It::AbstractMatrix{T}, plan::DDPlan) where {T<:Real}
    nt, nf = size(It)
    nf == plan.nf || throw(DimensionMismatch("input has $nf channels, plan has $(plan.nf)"))
    nout = nsamples(plan, nt)
    nout ≥ 1 || throw(ArgumentError(
        "$nt samples are too few to dedisperse fully: the largest delay is $(plan.maxdelay) samples"))
    size(out) == (nout, ndms(plan)) ||
        throw(DimensionMismatch("output has size $(size(out)), expected $((nout, ndms(plan)))"))
    W, A = lanetypes(T)
    run!(out, It, plan, W, A, Val(min(changroup(W), nf)))
end

function run!(out, It, plan, ::Type{W}, ::Type{A}, ::Val{G}) where {W,A,G}
    nout = nsamples(plan, size(It, 1))
    ntiles = cld(ndms(plan), plan.tdm)
    # The DM tile varies fastest, so units running at the same time read
    # overlapping input.
    nunits = cld(nout, TIME_TILE) * ntiles
    ntasks = min(Threads.nthreads(), nunits)
    next = Threads.Atomic{Int}(1)
    if ntasks == 1
        worker!(out, It, plan, W, A, Val(G), next, nunits, ntiles)
    else
        @sync for _ ∈ 1:ntasks
            Threads.@spawn worker!(out, It, plan, W, A, Val(G), next, nunits, ntiles)
        end
    end
    out
end

"""
Runs units of work, claimed dynamically from the shared counter `next`, with
scratch buffers owned by this task alone.
"""
function worker!(out, It, plan, ::Type{W}, ::Type{A}, ::Val{G}, next, nunits, ntiles) where {W,A,G}
    scratch = Scratch{W,A}(plan, G)
    while (u = Threads.atomic_add!(next, 1)) ≤ nunits
        unit!(out, It, plan, scratch, u, ntiles, Val(G))
    end
    out
end

"""
Dedisperses one unit of work: output samples `t0 + 1 : t0 + cnt` of every DM
in one DM tile.

For each group of `G` channels, each channel's window is staged once, and every
DM in the tile adds the group's delayed slices of it into its partial sums.
"""
function unit!(out, It::AbstractMatrix{T}, plan, s::Scratch{W,A}, u, ntiles, ::Val{G}) where {T,W,A,G}
    nf = plan.nf
    ndm = ndms(plan)
    tile = (u - 1) % ntiles + 1
    t0 = ((u - 1) ÷ ntiles) * TIME_TILE
    cnt = min(TIME_TILE, nsamples(plan, size(It, 1)) - t0)
    slots = tile_slots(tile, plan.tdm, ndm)
    nlanes = length(slots) * TIME_TILE
    maxchans = flushevery(T, W, A)
    zero_row = G * s.wstride

    fill!(view(s.part, 1:nlanes), zero(W))
    W === A || fill!(view(s.acc, 1:nlanes), zero(A))
    since_flush = 0
    @inbounds for k0 ∈ 1:G:nf
        ng = min(G, nf - k0 + 1)
        for j ∈ 1:ng
            c = k0 + j - 1
            g0 = t0 + plan.base[c, tile]
            w0 = (j - 1) * s.wstride
            for i ∈ 1:(cnt+plan.spreads[c, tile])
                s.win[w0+i] = W(It[g0+i, c])
            end
        end
        for (d, slot) ∈ enumerate(slots)
            # Lanes past the last channel read the zero row.
            idx = ntuple(j -> j ≤ ng ? (j - 1) * s.wstride + plan.offs[k0+j-1, slot] : zero_row, Val(G))
            sumk!(s.part, (d - 1) * TIME_TILE, s.win, idx, cnt)
        end
        if W !== A
            since_flush += G
            if k0 + G > nf || since_flush + G > maxchans
                flush!(s.acc, s.part, nlanes)
                since_flush = 0
            end
        end
    end

    sums = W === A ? s.part : s.acc
    @inbounds for (d, slot) ∈ enumerate(slots)
        col = plan.order[slot]
        o = (d - 1) * TIME_TILE
        for i ∈ 1:cnt
            out[t0+i, col] = sums[o+i]
        end
    end
    out
end
