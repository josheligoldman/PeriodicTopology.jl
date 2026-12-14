function _connected(adj)
    isempty(adj) && return false
    queue = [first(keys(adj))]
    seen = Set(queue)
    for u in queue, v in adj[u]
        v in seen && continue
        push!(queue, v)
        push!(seen, v)
    end
    return length(seen) == length(adj)
end

_germ(faces, dart) = sign(dart) * abs(faces.occurrences[abs(dart)].edge)

# Test coverage with all available faces. Apply the planar bound to distinct
# neighbors only, never to the number of darts in the multigraph.
function _possible_links(faces; require_planar)
    all(ids -> length(ids) >= 2, faces.incident) || return false
    for (v, star) in enumerate(faces.net.out)
        adj = Dict(e => Set{Int}() for e in star)
        for (a, b) in faces.corners[v]
            u, w = _germ(faces, a), _germ(faces, b)
            push!(adj[u], w)
            push!(adj[w], u)
        end
        _connected(adj) || return false
        if require_planar && length(star) >= 3
            sum(length, values(adj)) <= 6*length(star) - 12 || return false
        end
    end
    return true
end

# Exchange the two darts of a corner, then turn around the outgoing
# germ. Signed occurrence IDs give a dense permutation on all link darts.
function _spherical_links(faces, succ, pred)
    turn(r) = r > 0 ? succ[r] : -pred[-r]
    offset = length(succ) + 1
    step = zeros(Int, 2 * length(succ)+1)
    links = Vector{Vector{Int}}[]
    for (v, corners) in enumerate(faces.corners)
        for (a, b) in corners
            step[offset+a] = turn(b)
            step[offset+b] = turn(a)
        end
        regions = Vector{Int}[]
        for pair in corners, start in pair
            iszero(step[offset+start]) && continue
            region = Int[]
            r = start
            while true
                push!(region, r)
                i = offset+r
                r, step[i] = step[i], 0
                r == start && break
            end
            push!(regions, region)
        end
        length(faces.net.out[v]) - length(corners) + length(regions) == 2 || return nothing
        push!(links, regions)
    end
    return links
end

# A net edge gives two distinct germs, including for a quotient loop.
_germ_id(e) = 2 * abs(e) - (e > 0)

function _link_projections!(s, faces, slot, monitor)
    index = zeros(Int, 2 * length(faces.incident))
    projections = Vector{_Projection}(undef, length(index))
    for (v, star) in enumerate(faces.net.out)
        _poll!(monitor)
        for (i, e) in enumerate(star)
            index[_germ_id(e)] = i
        end
        edges = Tuple{Int,Int}[]
        ports = [zeros(Int, length(faces.incident[abs(e)])) for e in star]
        for (i, (a, b)) in enumerate(faces.corners[v])
            u = index[_germ_id(_germ(faces, a))]
            w = index[_germ_id(_germ(faces, b))]
            ports[u][slot[abs(a)]] = ports[w][slot[abs(b)]] = i
            push!(edges, (u, w))
        end
        localtrees = _project!(s, edges, ports)
        isnothing(localtrees) && return nothing
        for (i, e) in enumerate(star)
            length(ports[i]) > 2 && (projections[_germ_id(e)] = localtrees[i])
        end
    end
    return projections
end

# Point operations commute with exchanging the two ends of an edge.
# A stabilizer of the undirected edge therefore acts at the positive
# germ with sign det(A) times the sign of its directed image.
function _germ_orbits!(s, faces, actions, slot, projections)
    orbits = _SyncOrbit[]
    seen = falses(length(faces.incident))
    for (e, ids) in enumerate(faces.incident)
        (length(ids) == 2 || seen[e]) && continue
        members = _Projection[]
        stabilizer = _SignedPermutation[]
        for a in actions
            j = abs(a.edges[e])
            seen[j] && j != e && continue
            perm = slot[a.occurrences[ids]]
            ε = a.orientation * sign(a.edges[e])
            j == e && push!(stabilizer, (perm, ε))
            seen[j] && continue
            seen[j] = true
            inverse = invperm(perm)
            for g in (j, -j)
                p = projections[_germ_id(g)]
                push!(members, _transport(p, inverse, sign(g)*ε))
            end
        end
        _schedule!(s, orbits, _SyncOrbit(members, stabilizer))
    end
    return orbits
end

# Only one compatible planar witness is needed for this fixed face set.
function _rotation(faces, actions, monitor=nothing)
    _count!(monitor, :rotation_states)
    slot = zeros(Int, length(faces.occurrences))
    for ids in faces.incident
        slot[ids] = eachindex(ids)
    end
    s = _EmbeddingChoices()
    projections = _link_projections!(s, faces, slot, monitor)
    isnothing(projections) && return nothing
    orbits = _germ_orbits!(s, faces, actions, slot, projections)
    solution = _synchronize!(s, orbits, monitor)
    isnothing(solution) && return nothing

    succ = similar(slot)
    for (e, ids) in enumerate(faces.incident)
        order = length(ids) == 2 ? (1, 2) :
                _read_order(projections[_germ_id(e)], solution.flips, solution.orders)
        for i in eachindex(order)
            succ[ids[order[i]]] = ids[order[mod1(i+1, length(order))]]
        end
    end
    _valid_rotations(faces, succ) || error("invalid reconstructed rotation")
    all(a -> _preserves_sectors(a, faces.occurrences, succ), actions) ||
        error("reconstructed rotation broke point symmetry")
    links = _spherical_links(faces, succ, invperm(succ))
    isnothing(links) && error("reconstructed rotation broke link planarity")
    _count!(monitor, :complete_rotations)
    return (; succ, links)
end
