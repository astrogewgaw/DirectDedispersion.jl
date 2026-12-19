"""Per-task scratch buffers: staged windows, partial sums and accumulators."""
struct Scratch{W, A}
    win::Vector{W}      # (G + 1) windows of `wstride` lanes; the last stays zero
    part::Vector{W}     # tdm × TIME_TILE partial sums
    acc::Vector{A}      # tdm × TIME_TILE accumulators (empty when W === A)
    wstride::Int
end

function Scratch{W, A}(plan::DDPlan, G::Int) where {W, A}
    # Window rows an odd number of cache lines apart: rows read in step would
    # otherwise share L1 sets whenever the stride is a multiple of 4 KiB.
    line = max(1, 64 ÷ sizeof(W))
    wstride = (cld(TIME_TILE + plan.spread, line) | 1) * line
    n = plan.tdm * TIME_TILE
    return Scratch{W, A}(
        zeros(W, (G + 1) * wstride), zeros(W, n), zeros(A, W === A ? 0 : n), wstride
    )
end

outeltype(::DDPlan, ::Type{T}) where {T} = lanetypes(T)[2]

"""
    dedisperse_kernel!(out, It, plan::DDPlan)

[`dd!`](@ref) on time-first `nt × nf` data `It`, with `out` already checked.
"""
function dedisperse_kernel!(
        out::AbstractMatrix, It::AbstractMatrix{T}, plan::DDPlan
    ) where {T <: Real}
    W, A = lanetypes(T)
    return run!(out, It, plan, W, A, Val(min(changroup(W), size(It, 2))))
end

function run!(out, It, plan, ::Type{W}, ::Type{A}, ::Val{G}) where {W, A, G}
    nout = nsamples(plan, size(It, 1))
    ntiles = cld(ndms(plan), plan.tdm)
    # The DM tile varies fastest, so units running at the same time read
    # overlapping input. Each task has scratch buffers of its own.
    nunits = cld(nout, TIME_TILE) * ntiles
    tforeach(nunits; scratch = _ -> Scratch{W, A}(plan, G)) do u, scratch
        return unit!(out, It, plan, scratch, u, ntiles, Val(G))
    end
    return out
end

"""
Dedisperses one unit of work: output samples `t0 + 1 : t0 + cnt` of every DM
in one DM tile.

For each group of `G` channels, each channel's window is staged once, and every
DM in the tile adds the group's delayed slices of it into its partial sums.
"""
function unit!(
        out, It::AbstractMatrix{T}, plan, s::Scratch{W, A}, u, ntiles, ::Val{G}
    ) where {T, W, A, G}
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
    @inbounds for k0 in 1:G:nf
        ng = min(G, nf - k0 + 1)
        for j in 1:ng
            c = k0 + j - 1
            g0 = t0 + plan.base[c, tile]
            w0 = (j - 1) * s.wstride
            for i in 1:(cnt + plan.spreads[c, tile])
                s.win[w0 + i] = W(It[g0 + i, c])
            end
        end
        for (d, slot) in enumerate(slots)
            # Lanes past the last channel read the zero row.
            idx = ntuple(
                j -> j ≤ ng ? (j - 1) * s.wstride + plan.offs[k0 + j - 1, slot] : zero_row,
                Val(G),
            )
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
    @inbounds for (d, slot) in enumerate(slots)
        col = plan.order[slot]
        o = (d - 1) * TIME_TILE
        for i in 1:cnt
            out[t0 + i, col] = sums[o + i]
        end
    end
    return out
end
