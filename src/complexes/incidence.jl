"""Add one directed incidence from (r, i) to the specified image of (s, j)."""
function add_di_incidence!(c::PeriodicComplex{D}, r, i, s, j, offset::SVector{D,Int}) where D
    _require_cell(c, r, i)
    _require_cell(c, s, j)
    return _insert!(c.incidence, r, s, i, PeriodicIncidenceRelation(r, i, s, j, offset))
end

"""Record both directions of an incidence, negating the reverse offset."""
function add_incidence!(c::PeriodicComplex, r, i, s, j, offset)
    add_di_incidence!(c, r, i, s, j, offset)
    add_di_incidence!(c, s, j, r, i, -offset)
end

"""
    compose_incidence!(tc::PeriodicComplex{N}, child_rank::Int, parent_rank::Int, mid_rank::Int) -> Nothing

Connect each parent to the distinct images of its children reached via an
intermediate rank. Offsets along a path add. Repeated paths to the same
image contribute a single relation.
"""
function compose_incidence!(tc::PeriodicComplex{N}, child_rank::Int, parent_rank::Int, mid_rank::Int) where N
    allunique((child_rank, parent_rank, mid_rank)) ||
        throw(ArgumentError("incidence composition requires three distinct ranks"))
    haskey(tc.incidence, parent_rank) && haskey(tc.incidence[parent_rank], mid_rank) || return
    haskey(tc.incidence, mid_rank)    && haskey(tc.incidence[mid_rank],    child_rank) || return

    parent_to_mid = tc.incidence[parent_rank][mid_rank]
    mid_to_child  = tc.incidence[mid_rank][child_rank]

    for (parent_idx, mid_rels) in parent_to_mid
        seen = Set{Tuple{Int, SVector{N, Int}}}()
        existing = get(tc.incidence[parent_rank], child_rank, nothing)
        if !isnothing(existing) && haskey(existing, parent_idx)
            for link in existing[parent_idx]
                push!(seen, (link.dst.index, link.dst.ofs))
            end
        end
        for mid_rel in mid_rels
            mid_rep_idx = mid_rel.dst.index
            mid_ofs     = mid_rel.dst.ofs
            haskey(mid_to_child, mid_rep_idx) || continue
            for child_rel in mid_to_child[mid_rep_idx]
                composed_ofs = child_rel.dst.ofs + mid_ofs
                key = (child_rel.dst.index, composed_ofs)
                if key ∉ seen
                    push!(seen, key)
                    add_incidence!(tc, parent_rank, parent_idx, child_rank, child_rel.dst.index, composed_ofs)
                end
            end
        end
    end
end

"""Store incidence counts as a categorical feature of the source rank."""
function add_degree_features!(c::PeriodicComplex, r::Int, s::Int; dst_rank_name=nothing)
    haskey(c.rank_sizes, r) || throw(ArgumentError("unknown rank $r"))
    name = isnothing(dst_rank_name) ? "rank_$s" : dst_rank_name
    counts = zeros(Int, c.rank_sizes[r])
    if haskey(c.incidence, r) && haskey(c.incidence[r], s)
        for (i, links) in c.incidence[r][s]
            counts[i] = length(links)
        end
    end
    c.categorical_features[r]["$(name)_degree"] = counts
    return nothing
end

function add_degree_features!(c::PeriodicComplex; rank_names=Dict{Int,String}())
    for (r, targets) in c.incidence, s in keys(targets)
        add_degree_features!(c, r, s; dst_rank_name=get(rank_names, s, nothing))
    end
end
