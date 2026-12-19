"""
    lanetypes(T) -> (W, A)

Lane type `W` that staged windows and partial sums of eltype-`T` input are
widened to, and accumulator/output type `A` they are flushed into.

8-bit samples sum in narrow `UInt16` lanes (twice as many per SIMD register as
`Int32`), flushed into `Int32` before they can overflow; other integers sum in
`Int64`, and floats in their own precision.
"""
lanetypes(::Type{UInt8}) = (UInt16, Int32)
lanetypes(::Type{Bool}) = (UInt16, Int32)
lanetypes(::Type{<:Integer}) = (Int64, Int64)
lanetypes(::Type{T}) where {T <: AbstractFloat} = (T, T)
lanetypes(::Type{<:Real}) = (Float64, Float64)

"""
    flushevery(T, W, A)

Most channels of eltype-`T` samples that can be summed in `W` lanes before the
partial sums must be flushed into `A`.
"""
function flushevery(::Type{T}, ::Type{W}, ::Type{A}) where {T, W, A}
    return W === A ? typemax(Int) : Int(typemax(W) ÷ typemax(T))
end

"""
    changroup(W)

Channels staged together and summed in registers per pass over the partial
sums; their windows (about 40 bytes of lanes per sample) stay in L1.
"""
changroup(::Type{W}) where {W} = sizeof(W) ≤ 2 ? 16 : 10

"""
    sumk!(dst, doff, win, idx::NTuple{K, Int}, n)

`dst[doff + s] += win[idx[1] + s] + … + win[idx[K] + s]` for `s ∈ 1:n`.

Summing `K` channels per pass reads and writes `dst` once instead of `K` times.
"""
@inline function sumk!(
        dst::Vector{W}, doff::Int, win::Vector{W}, idx::NTuple{K, Int}, n::Int
    ) where {W, K}
    @inbounds @simd ivdep for s in 1:n
        # `reduce(+)`, not `sum`: `sum` widens small integers, defeating the narrow lanes.
        dst[doff + s] += reduce(+, ntuple(k -> win[idx[k] + s], Val(K)))
    end
    return dst
end

"""
    flush!(acc, part, n)

Adds the partial sums `part[1:n]` into `acc` and zeroes them.
"""
@inline function flush!(acc::Vector{A}, part::Vector{W}, n::Int) where {A, W}
    @inbounds @simd for i in 1:n
        acc[i] += A(part[i])
        part[i] = zero(W)
    end
    return acc
end
