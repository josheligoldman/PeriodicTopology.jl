function _centroids(c, r, children)
    sources = _relations(c, c.incidence, r, r-1)
    points = similar(children, c.rank_sizes[r])
    for i in eachindex(points)
        links = get(sources, i, nothing)
        (isnothing(links) || isempty(links)) && throw(ArgumentError("cell ($r, $i) has no children"))
        points[i] = sum(children[x.dst.index] + x.dst.ofs for x in links) / length(links)
    end
    return points
end

"""
    merge_complexes(lower, upper; max_expanded_cells=2_000_000)

Align the shared skeleton and attach upper ranks to an embedded lower complex.
Shared ranks use the upper topology and lower coordinates. Upper features take
precedence on name conflicts. New positions are centroids of incident children,
including each child's lattice offset.
"""
function merge_complexes(lower::PeriodicComplexEmbedding, upper::PeriodicComplex; kwargs...)
    base, result = align_complexes(lower, upper; kwargs...)
    c = base.complex
    edge = maximum(_ranks(c))
    for (r, n) in c.rank_sizes
        if r < edge-1
            add_rank!(result, r)
            add_cells!(result, r, n)
        end
        for field in (:categorical_features, :continuous_features)
            features = getfield(result, field)[r]
            for (key, data) in getfield(c, field)[r]
                get!(features, key, data)
            end
        end
    end
    # Keep precisely the links involving a lower-only rank. Shared-to-shared
    # links are already present with their correct representatives.
    for table in (:incidence, :adjacency)
        dst = getfield(result, table)
        for (r, targets) in getfield(c, table), (s, links) in targets
            min(r, s) < edge-1 || continue
            get!(valtype(dst), dst, r)[s] = links
        end
    end
    coords = copy(base.cell_coords)
    for r in edge+1:maximum(_ranks(result))
        coords[r] = _centroids(result, r, coords[r-1])
    end
    return PeriodicComplexEmbedding(result, coords, base.unit_cell; wrap=true)
end
