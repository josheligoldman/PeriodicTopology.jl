# Walk the finite quotient by unit steps. This takes |det S| visits even
# for a highly sheared cell with a huge axis-aligned bounding box.
function _cosets(S::SMatrix{D,D,Int}) where D
    exact = Rational{BigInt}.(S)
    iszero(det(exact)) && throw(ArgumentError("singular supercell matrix"))
    inverse = inv(exact)
    origin = zero(SVector{D,Rational{BigInt}})
    points = [origin]
    seen = Set(points)
    for p in points
        for step in eachcol(inverse)
            q = _fraction(p + SVector{D}(step))
            q in seen && continue
            push!(points, q)
            push!(seen, q)
        end
    end
    # Preserve the conventional x-fastest order for diagonal supercells.
    sort!(points; by=reverse)
    reps = [SVector{D,Int}(S * p) for p in points]
    index = Dict(p => i for (i, p) in enumerate(points))
    return (; reps, index, inverse)
end

function _expand_cells(c::PeriodicComplex{D}, cosets) where D
    k = length(cosets.reps)
    out = PeriodicComplex{D}(Dict{Int,Int}(r => n*k for (r, n) in c.rank_sizes))
    ranks = _identity_ranks(c)
    for (r, n) in c.rank_sizes
        _copy_features!(out, c, r, r, repeat(1:n, k))
    end
    index(r, i, j) = (j-1) * c.rank_sizes[r] + i
    for (j, base) in enumerate(cosets.reps)
        function target(r, i, x)
            p = cosets.inverse * (base + x.ofs)
            shift = floor.(Int, p)
            dest = cosets.index[p - shift]
            return index(x.rank, x.index, dest), shift
        end
        _copy_links!(out, c, ranks, (r, i) -> index(r, i, j), target)
    end
    return out
end

"""
    make_supercell(complex, S)

Expand each rank by `abs(det(S))`, with columns of S specifying the new lattice
vectors in the original frame. A tuple gives diagonal repetitions. Copies are
grouped by coset, with features in the same order as cells.
"""
function PeriodicGraphs.make_supercell(c::PeriodicComplex{D}, S::AbstractMatrix{<:Integer}) where D
    return _expand_cells(c, _cosets(SMatrix{D,D,Int}(S)))
end

function PeriodicGraphs.make_supercell(p::PeriodicComplexEmbedding{D,T},
                                       S::AbstractMatrix{<:Integer}) where {D,T}
    M = SMatrix{D,D,Int}(S)
    cosets = _cosets(M)
    c = _expand_cells(p.complex, cosets)
    inverse = SMatrix{D,D,T}(cosets.inverse)
    coords = empty(p.cell_coords)
    for (r, xs) in p.cell_coords
        coords[r] = [inverse * (x + offset) for offset in cosets.reps for x in xs]
    end
    return PeriodicComplexEmbedding(c, coords, p.unit_cell * M; wrap=true)
end

PeriodicGraphs.make_supercell(c::AbstractPeriodicComplex{D}, t::NTuple{D,<:Integer}) where D =
    make_supercell(c, Diagonal(SVector{D,Int}(t)))
