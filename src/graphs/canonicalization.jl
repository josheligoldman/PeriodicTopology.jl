# Coincident vertices share a position but remain distinct graph vertices.
# Choose frames on the graph of sites and expand tied labelings on the original
# graph. Only unresolved ties within a site require permutation search.
function _sites(g::PeriodicGraph{D}, pos, colors) where D
    locations = unique(pos)
    site = Dict(x => i for (i, x) in enumerate(locations))
    groups = [Int[] for _ in locations]
    for (i, x) in enumerate(pos)
        push!(groups[site[x]], i)
    end
    # Resolve different local environments before exploring permutations.
    # Only a tie within one such class can affect the final edge ordering.
    partitions = map(groups) do group
        length(group) == 1 && return [group]
        classes = Dict{Tuple{Vector{Int},Int},Vector{Int}}()
        for i in group
            key = (_coordination(g, i, 6), colors[i])
            push!(get!(Vector{Int}, classes, key), i)
        end
        return [classes[k] for k in sort!(collect(keys(classes)))]
    end
    links = PeriodicEdge{D}[]
    for e in edges(g)
        i, j = site[pos[e.src]], site[pos[e.dst.v]]
        i == j && iszero(e.dst.ofs) && continue
        push!(links, PeriodicEdge{D}(i, j, e.dst.ofs))
    end
    return PeriodicGraph{D}(length(groups), links), locations, partitions
end

function _permutations!(visit, order, blocks, k=1)
    k > length(blocks) && return visit(order)
    i, stop = blocks[k]
    for j in i:stop
        order[i], order[j] = order[j], order[i]
        _permutations!(visit, order, blocks, k+1)
        order[i], order[j] = order[j], order[i]
    end
end

# A swap of two vertices at the same site preserves all other vertices
# exactly when it maps one neighbor list to the other.
function _twins(g, i, j)
    i == j && return true
    degree(g, i) == degree(g, j) || return false
    swap(v) = v == i ? j : v == j ? i : v
    return all(x -> has_edge(g, PeriodicEdge(j, swap(x.v), x.ofs)), neighbors(g, i))
end

function _expand(g, groups, candidate, colors)
    order = Int[]
    shifts = similar(candidate.shifts, nv(g))
    blocks = Tuple{Int,Int}[]
    for site in candidate.order, group in groups[site]
        shifts[group] .= Ref(candidate.shifts[site])
        start = length(order) + 1
        append!(order, group)
        length(group) == 1 && continue
        all(v -> _twins(g, first(group), v), group) && continue
        for i in start:length(order)-1
            push!(blocks, (i, length(order)))
        end
    end
    inverse = inv(candidate.basis)
    best = nothing
    _permutations!(order, blocks) do perm
        index = invperm(perm)
        key = sort!([(index[u], index[x.v], inverse * (shifts[u] + x.ofs - shifts[x.v]))
                     for u in vertices(g) for x in neighbors(g, u)])
        if isnothing(best) || (key, colors[perm]) < (best.key, colors[best.order])
            best = (; key, order=copy(perm), shifts, basis=candidate.basis)
        end
    end
    return best
end

function _best_labeling(g, pos, colors)
    collision = !allunique(pos)
    sites, points, groups = collision ? _sites(g, pos, colors) : (g, pos, nothing)
    bound = nothing
    best = nothing
    for (origin, basis) in _candidate_frames(sites, points)
        label = _traverse(sites, points, origin, basis, bound)
        isnothing(label) && continue
        improved = isnothing(bound) || label.key < bound
        bound = label.key
        candidate = collision ? _expand(g, groups, label, colors) : label
        if improved || (candidate.key, colors[candidate.order]) < (best.key, colors[best.order])
            best = candidate
        end
    end
    return best
end

function _canonicalize(g::PeriodicGraph{D}, positions, colors) where D
    wrapped, points, wrap = _wrap_graph(g, positions)
    label = _best_labeling(wrapped, points, colors)
    offsets = [max(t, -t) for (_, _, t) in label.key if !iszero(t)]
    basis = _canonical_basis(sort!(unique!(offsets)))
    M = _inverse(Rational{BigInt}.(label.basis) * basis)
    f = PeriodicGraphTransformation(wrap + label.shifts, label.order, M)
    return (graph=f(g), transformation=f)
end

"""
    canonicalize(g) -> (graph, transformation)

Compute a canonical representative of a single connected periodic graph of
dimension 1, 2 or 3, keeping its cell multiplicity. The returned transformation
maps the original input directly to the representative. Use [`canonical_key`](@ref)
to compare graphs across different cell multiplicities.
"""
canonicalize(g::PeriodicGraph) = _canonical_form(g, zeros(Int, nv(g)))

function _canonical_form(g, colors, positions=_positions(g))
    try
        return _canonicalize(g, [Rational{Int}.(x) for x in positions], colors)
    catch err
        err isa Union{OverflowError,InexactError} || rethrow()
    end
    return _canonicalize(g, [Rational{BigInt}.(x) for x in positions], colors)
end

"""Canonical periodic graph string, reduced to a primitive cell by default."""
function canonical_key(g::PeriodicGraph; minimize::Bool=true)
    minimize || return string(canonicalize(g).graph)
    graph, _, positions = _reduce(g)
    return string(_canonical_form(graph, zeros(Int, nv(graph)), positions).graph)
end
