# A region dart enters the same signed side as in _corner. Keep sides
# distinct: every corner of ONE side has to pass the strict angle test.
@inline function _cap_side(faces, dart)
    r = faces.occurrences[abs(dart)]
    return -sign(dart) * sign(r.edge) * r.face
end

@inline _cap_index(f) = 2abs(f) - (f < 0)
@inline _is_capped(sides, f) = sides[_cap_index(f)]
@inline _rim_length(faces, dart) = length(faces.words[faces.occurrences[abs(dart)].face])

# One other polygon always passes. With two, the sum is below 180°
# precisely for (3,3), (3,4), (3,5). Three triangles already reach 180°.
@inline function _cap_corner(faces, region, i)
    length(region) == 2 && return true
    length(region) == 3 || return false
    a = _rim_length(faces, region[mod1(i+1, 3)])
    b = _rim_length(faces, region[mod1(i+2, 3)])
    return min(a, b) == 3 && max(a, b) <= 5
end

function _cap_sides(faces, links, monitor=nothing)
    sides = trues(2length(faces.words))
    darts = 0
    for regions in links, region in regions
        _poll!(monitor)
        length(region) >= 2 || error("degenerate tile corner")
        darts += length(region)
        length(region) == 2 && continue
        for (i, dart) in enumerate(region)
            _poll!(monitor)
            if !_cap_corner(faces, region, i)
                sides[_cap_index(_cap_side(faces, dart))] = false
            end
        end
    end
    darts == 2length(faces.occurrences) || error("incomplete tile corners")
    return sides
end

function _capped(faces, links, monitor=nothing)
    sides = _cap_sides(faces, links, monitor)
    return BitVector(_is_capped(sides, f) || _is_capped(sides, -f) for f in eachindex(faces.words))
end

# A chordless cycle with a nonempty connected complement bounds a
# region in every spherical rotation. Count parallel link edges too:
# even an extra parallel edge can split the proposed empty side.
function _forced_region(faces, v, region, monitor)
    cycle = Set(_germ(faces, dart) for dart in region)
    length(cycle) == length(region) || return false
    rest = Dict(germ => Int[] for germ in faces.net.out[v] if germ ∉ cycle)
    isempty(rest) && return false
    inside = 0
    for (a, b) in faces.corners[v]
        _poll!(monitor)
        u, w = _germ(faces, a), _germ(faces, b)
        if u in cycle && w in cycle
            inside += 1
        elseif u ∉ cycle && w ∉ cycle
            push!(rest[u], w)
            push!(rest[w], u)
        end
    end
    return inside == length(region) && _connected(rest)
end

# With at least three occurrences per edge, a forced pair specifies a
# unique sector. The forced corners must therefore join on a whole side.
# Failure here is inconclusive; the caller must keep enumerating orders.
function _forced_cap(faces, links, f::Int, monitor=nothing)
    vertices = Set{Int}()
    for i in faces.ranges[f]
        _poll!(monitor)
        edge = faces.occurrences[i].edge
        length(faces.incident[abs(edge)]) >= 3 || return false
        push!(vertices, first(_step(faces.net, edge)))
    end
    possible = trues(2)
    for v in vertices, region in links[v], (i, dart) in enumerate(region)
        _poll!(monitor)
        side = _cap_side(faces, dart)
        abs(side) == f || continue
        k = side > 0 ? 1 : 2
        possible[k] || continue
        possible[k] = _cap_corner(faces, region, i) && _forced_region(faces, v, region, monitor)
        any(possible) || return false
    end
    return true
end

# A finite search can certify paths connecting all outside neighbors of
# the lifted tetrahedron. Hitting the search budget certifies nothing.
function _connected_exterior(net, tetrahedron, monitor)
    outside = Set{_LiftedVertex}()
    for (u, p) in tetrahedron, edge in net.out[u]
        _poll!(monitor)
        _, v, t = _step(net, edge)
        (v, p+t) in tetrahedron || push!(outside, (v, p+t))
    end
    isempty(outside) && return false
    # Allow a few shells on a close packing even for a tiny quotient.
    budget = max(512, 8length(net.out), 8length(outside))
    queue = [pop!(outside)]
    seen = Set(queue)
    for (u, p) in queue, edge in net.out[u]
        _poll!(monitor)
        isempty(outside) && return true
        _, v, t = _step(net, edge)
        key = (v, p+t)
        (key in tetrahedron || key in seen) && continue
        length(queue) < budget || return false
        delete!(outside, key)
        push!(queue, key)
        push!(seen, key)
    end
    return isempty(outside)
end

# Only use below a verified parent whose removable families can all
# be deleted together. A K4 with all four triangles and a connected
# exterior bounds an empty tetrahedron in *every* realization. It must
# therefore already be among this witness's tiles. If only one family
# can break it, that omission is forced throughout this interval.
function _forced_omissions(cache::_Coarsening, removable::BitVector, monitor=nothing)
    forced = falses(length(removable))
    for (x, vertices) in enumerate(cache.vertices)
        _poll!(monitor)
        length(vertices) == 4 || continue
        incident = cache.incident[x]
        sum(length, values(incident)) == 4 || continue
        all(length(cache.rims[abs(a.side)]) == 3 for arcs in values(incident) for a in arcs) ||
            continue
        optional = [o for o in keys(incident) if removable[o]]
        length(optional) == 1 || continue
        o = only(optional)
        forced[o] || (forced[o] = _connected_exterior(cache.net, vertices, monitor))
    end
    return findall(forced)
end
