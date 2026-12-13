"""
    PeriodicGraphTransformation(offsets, permutation, basis)

An invertible change of representatives, numbering and lattice coordinates.
Offsets are indexed by **source** vertex. Output vertex `j` comes from
`permutation[j]`. The integer matrix maps source offsets into output coordinates.
Thus an edge `(i, j, t)` gets offset `basis * (t + offsets[i] - offsets[j])`.

Call `f(g)` to apply a transformation. Composition follows function order,
so `(f * h)(g) == f(h(g))`.
"""
struct PeriodicGraphTransformation{D,L}
    vertex_offsets::Vector{SVector{D,Int}}
    vertex_permutation::Vector{Int}
    basis_change::SMatrix{D,D,Int,L}

    function PeriodicGraphTransformation(
        offsets::AbstractVector{<:StaticVector{D,<:Integer}},
        permutation::AbstractVector{<:Integer},
        basis::SMatrix{D,D,<:Integer,L},
    ) where {D,L}
        length(offsets) == length(permutation) || throw(DimensionMismatch("one offset per vertex required"))
        isperm(permutation) || throw(ArgumentError("invalid vertex permutation"))
        _check_basis(basis)
        new{D,L}(offsets, permutation, basis)
    end
end

const PeriodicGraphTransformation2D = PeriodicGraphTransformation{2,4}
const PeriodicGraphTransformation3D = PeriodicGraphTransformation{3,9}

function _check_basis(M)
    abs(det(Rational{BigInt}.(M))) == 1 || throw(ArgumentError("basis must be unimodular"))
end

_inverse(M) = Int.(inv(Rational{BigInt}.(M)))

function (f::PeriodicGraphTransformation{D})(g::PeriodicGraph{D}) where D
    nv(g) == length(f.vertex_permutation) || throw(DimensionMismatch("wrong graph order"))
    index = invperm(f.vertex_permutation)
    shift = f.vertex_offsets
    result = PeriodicEdge{D}[]
    sizehint!(result, ne(g))
    for e in edges(g)
        i, j = e.src, e.dst.v
        t = f.basis_change * (e.dst.ofs + shift[i] - shift[j])
        push!(result, PeriodicEdge{D}(index[i], index[j], t))
    end
    return PeriodicGraph{D}(nv(g), result)
end

# GraphEmbeddings stores a three-dimensional cell even for lower-dimensional graphs.
function _cell_matrix(M::StaticMatrix{D,D}) where D
    A = Matrix{BigFloat}(I, 3, 3)
    A[1:D, 1:D] .= M
    return SMatrix{3,3}(A)
end

function (f::PeriodicGraphTransformation{D})(p::PeriodicGraphEmbedding{D}) where D
    g = f(p.g)
    coords = [f.basis_change * (p.pos[i] + f.vertex_offsets[i]) for i in f.vertex_permutation]
    # The same linear map acts on fractional and Cartesian vectors.
    M = _cell_matrix(f.basis_change)
    cell = Cell(M * p.cell.mat * _cell_matrix(_inverse(f.basis_change)))
    return PeriodicGraphEmbedding(g, stack(coords), cell)
end

function Base.inv(f::PeriodicGraphTransformation)
    shifts = [-f.basis_change * f.vertex_offsets[i] for i in f.vertex_permutation]
    return PeriodicGraphTransformation(shifts, invperm(f.vertex_permutation), _inverse(f.basis_change))
end

function Base.:*(f::PeriodicGraphTransformation{D}, h::PeriodicGraphTransformation{D}) where D
    length(f.vertex_offsets) == length(h.vertex_offsets) || throw(DimensionMismatch("different graph orders"))
    shifts = copy(h.vertex_offsets)
    pullback = _inverse(h.basis_change)
    for (j, i) in enumerate(h.vertex_permutation)
        shifts[i] += pullback * f.vertex_offsets[j]
    end
    return PeriodicGraphTransformation(shifts, h.vertex_permutation[f.vertex_permutation],
                                       f.basis_change * h.basis_change)
end
