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

# Exchange the darts of each corner, then turn around the outgoing germ.
# The reverse endpoint uses the opposite cyclic order.
function _link_regions(faces, v, succ, pred)
    turn(r) = r > 0 ? succ[r] : -pred[-r]
    step = Dict{Int,Int}()
    for (r, q) in faces.corners[v]
        step[r] = turn(q)
        step[q] = turn(r)
    end
    regions = Vector{Int}[]
    while !isempty(step)
        start = first(keys(step))
        region = Int[]
        r = start
        while true
            push!(region, r)
            r = pop!(step, r)
            r == start && break
        end
        push!(regions, region)
    end
    return regions
end

function _spherical_links(faces, succ, pred)
    links = Vector{Vector{Int}}[]
    for v in eachindex(faces.net.out)
        regions = _link_regions(faces, v, succ, pred)
        length(faces.net.out[v]) - length(faces.corners[v]) + length(regions) == 2 ||
            return nothing
        push!(links, regions)
    end
    return links
end

# A symmetry of the marked torus acts on the fundamental class by det(A).
# Reversing the directed edge reverses the local order once more. Thus one
# prescribed sector forces its entire orbit, including stabilizers.
function _force_sector!(succ, pred, trail, faces, actions, r, q)
    e = abs(faces.occurrences[r].edge)
    for a in actions
        x, y = a.occurrences[r], a.occurrences[q]
        if a.orientation * sign(a.edges[e]) < 0
            x, y = y, x
        end
        succ[x] == y && continue
        iszero(succ[x]) && iszero(pred[y]) || return false
        succ[x] = y
        pred[y] = x
        push!(trail, x)

        # A proper subcycle can never become a single circular edge link.
        k, j = 1, y
        while !iszero(j) && j != x
            j = succ[j]
            k += 1
        end
        j == x && k < length(faces.incident[e]) && return false
    end
    return true
end

# Enumerate circular orders directly as successor bijections. Returning true
# from visit stops only this face set's search.
function _rotations(visit, faces, actions, monitor=nothing)
    succ = zeros(Int, length(faces.occurrences))
    pred = copy(succ)
    trail = Int[]
    tiles = _TileConstraints(faces)
    function extend(i)
        _poll!(monitor)
        _count!(monitor, :rotation_states)
        r = findnext(iszero, succ, i)
        if isnothing(r)
            _count!(monitor, :complete_rotations)
            links = _spherical_links(faces, succ, pred)
            if isnothing(links)
                _count!(monitor, :nonspherical_rejections)
                return false
            end
            return visit(succ, links)
        end
        e = abs(faces.occurrences[r].edge)
        for q in faces.incident[e]
            (q == r || !iszero(pred[q])) && continue
            checkpoint = length(trail)
            snapshot = _snapshot(tiles)
            if !_force_sector!(succ, pred, trail, faces, actions, r, q)
                _count!(monitor, :sector_rejections)
            elseif _consistent_tiles!(tiles, faces, succ, trail, checkpoint, monitor) && extend(r+1)
                return true
            end
            _rollback!(tiles, snapshot)
            while length(trail) > checkpoint
                x = pop!(trail)
                pred[succ[x]] = 0
                succ[x] = 0
            end
        end
        return false
    end
    return extend(1)
end
