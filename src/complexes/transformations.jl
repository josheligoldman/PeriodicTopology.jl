# Rebuild directed relations in storage order. Every operation uses the same
# rule for a destination and a through-cell, including when ranks coincide.
function _copy_links!(out, c, ranks, source, target)
    for (r, targets) in c.incidence, (s, cells) in targets
        haskey(ranks, r) && haskey(ranks, s) || continue
        for (i, links) in cells, link in links
            j, offset = target(r, i, link.dst)
            add_di_incidence!(out, ranks[r], source(r, i), ranks[s], j, offset)
        end
    end
    for (r, through) in c.adjacency, (t, cells) in through
        haskey(ranks, r) && haskey(ranks, t) || continue
        for (i, links) in cells, link in links
            k, via = target(r, i, link.through)
            j, offset = target(r, i, link.dst)
            add_di_adjacency!(out, ranks[r], source(r, i), ranks[t], k, via,
                              ranks[r], j, offset)
        end
    end
    return out
end

function _copy_features!(out, c, r, s, indices)
    for (key, values) in c.categorical_features[r]
        out.categorical_features[s][key] = values[indices]
    end
    for (key, values) in c.continuous_features[r]
        out.continuous_features[s][key] = values[indices, :]
    end
end

_ranks(c::PeriodicComplex) = keys(c.rank_sizes)
_identity_ranks(c) = Dict{Int,Int}(r => r for r in _ranks(c))

function _select(c::PeriodicComplex{D}, ranks) where D
    allunique(values(ranks)) || throw(ArgumentError("rank labels must be distinct"))
    out = PeriodicComplex{D}(Dict{Int,Int}(s => c.rank_sizes[r] for (r, s) in ranks))
    for (r, s) in ranks
        _copy_features!(out, c, r, s, :)
    end
    return _copy_links!(out, c, ranks, (r, i) -> i, (r, i, x) -> (x.index, x.ofs))
end

"""Relabel ranks, keeping unspecified labels and all features."""
reindex_ranks(c::AbstractPeriodicComplex, mapping) =
    _select(c, Dict{Int,Int}(r => get(mapping, r, r) for r in _ranks(c)))

shift_ranks(c::AbstractPeriodicComplex, amount::Integer) =
    _select(c, Dict{Int,Int}(r => r + amount for r in _ranks(c)))

"""Keep the specified ranks and precisely the relations internal to those ranks."""
subcomplex(c::AbstractPeriodicComplex, ranks) =
    _select(c, Dict{Int,Int}(r => r for r in _ranks(c) if r in ranks))

function _transformation(::AbstractPeriodicComplex{D};
                         permutations=Dict{Int,Vector{Int}}(),
                         offsets=Dict{Int,Vector{SVector{D,Int}}}(),
                         basis=SMatrix{D,D,Int}(I)) where D
    return PeriodicComplexTransformation{D,D*D}(permutations, offsets, basis)
end

"""Change a rank's home representatives by integer shifts, preserving all links."""
translate_cells(c::AbstractPeriodicComplex, rank, shifts) =
    _transformation(c; offsets=Dict(rank => shifts))(c)

"""Assign old cell `perm[i]` to new index `i` and reorder its features."""
permute_rank(c::AbstractPeriodicComplex, rank, perm) =
    _transformation(c; permutations=Dict(rank => perm))(c)

"""Apply a unimodular matrix to offsets across every rank."""
change_basis(c::AbstractPeriodicComplex, basis) = _transformation(c; basis)(c)

function (f::PeriodicGraphTransformation{D})(c::AbstractPeriodicComplex{D}; vertex_rank=1) where D
    return _transformation(c; offsets=Dict(vertex_rank => f.vertex_offsets),
                           permutations=Dict(vertex_rank => f.vertex_permutation),
                           basis=f.basis_change)(c)
end

function (f::PeriodicComplexTransformation{D})(c::PeriodicComplex{D}) where D
    _check_basis(f.basis_change)
    for (r, perm) in f.rank_permutations
        length(perm) == c.rank_sizes[r] && isperm(perm) ||
            throw(ArgumentError("invalid permutation for rank $r"))
    end
    for (r, shifts) in f.rank_offsets
        length(shifts) == get(c.rank_sizes, r, 0) || throw(DimensionMismatch("wrong shift count for rank $r"))
    end
    out = PeriodicComplex{D}(c.rank_sizes)
    for r in _ranks(c)
        _copy_features!(out, c, r, r, get(f.rank_permutations, r, :))
    end
    indices = Dict(r => invperm(p) for (r, p) in f.rank_permutations)
    index(r, i) = haskey(indices, r) ? indices[r][i] : i
    shift(r, i) = haskey(f.rank_offsets, r) ? f.rank_offsets[r][i] : zero(SVector{D,Int})
    function target(r, i, x)
        offset = x.ofs + shift(r, i) - shift(x.rank, x.index)
        return index(x.rank, x.index), f.basis_change * offset
    end
    return _copy_links!(out, c, _identity_ranks(c), index, target)
end
