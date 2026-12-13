"""Record a directed adjacency. Both offsets are relative to the source cell."""
function add_di_adjacency!(c::PeriodicComplex, r, i, t, k, via, s, j, offset)
    r == s || throw(ArgumentError("adjacent cells must have the same rank"))
    _require_cell(c, r, i)
    _require_cell(c, t, k)
    _require_cell(c, s, j)
    relation = PeriodicAdjacencyRelation(r, i, t, k, via, s, j, offset)
    return _insert!(c.adjacency, r, t, i, relation)
end

"""Connect two images specified relative to a common intervening cell."""
function add_adjacency!(c::PeriodicComplex, r, t, i, a, j, b, k)
    add_di_adjacency!(c, r, i, t, k, -a, r, j, b - a)
    add_di_adjacency!(c, r, j, t, k, -b, r, i, a - b)
end

"""
    add_adjacency!(complex, adj_rank, through_rank)

For every `through_rank` cell, add pairwise symmetric adjacency relations between all `adj_rank`
cells incident to it. Call this once after all incidence relations at `through_rank → adj_rank`
have been added.
"""
function add_adjacency!(complex::PeriodicComplex{N}, adj_rank::Int, through_rank::Int)::Nothing where {N}
    through_dict = get(complex.incidence, through_rank, nothing)
    through_dict === nothing && return nothing
    through_to_dst = get(through_dict, adj_rank, nothing)
    through_to_dst === nothing && return nothing

    for (through_idx, relations) in through_to_dst
        for i in eachindex(relations)
            A = relations[i].dst
            for j in (i + 1):length(relations)
                B = relations[j].dst
                add_adjacency!(complex, adj_rank, through_rank,
                    A.index, A.ofs, B.index, B.ofs, through_idx)
            end
        end
    end
    return nothing
end

function add_adjacency!(complex::PeriodicComplex{N})::Nothing where {N}
    for through_rank in keys(complex.incidence)
        for adj_rank in keys(complex.incidence[through_rank])
            add_adjacency!(complex, adj_rank, through_rank)
        end
    end
    return nothing
end
