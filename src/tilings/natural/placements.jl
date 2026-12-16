# Translate rim and carrier together until the carrier is its chosen lift.
# The split is indexed by positions in that tile's signed side list. Store
# the side away from the first face so nesting is ordinary set containment.
struct _Placement
    rim::Int
    tile::Int
    shift::_Offset
    side::BitSet
end

_placement_key(p::_Placement) = (p.rim, p.tile, p.shift)

struct _CutOrbit
    family::Int
    placements::Vector{_Placement}
    length::Int
end

# Each old sector contributes one physical edge of the carrier sphere.
# The order of its two incident faces will also orient subdivisions.
function _carrier_edges(w, monitor)
    lift = w.geometry.lift
    edges = [Dict{Tuple{Int,_Offset},Tuple{Int,Int}}() for _ in lift.tiles]
    position = Dict(s => i for tile in lift.tiles for (i, s) in enumerate(tile))
    for (i, j) in enumerate(w.geometry.successor)
        _poll!(monitor)
        p, q = w.faces.occurrences[i], w.faces.occurrences[j]
        a, b = sign(p.edge)*p.face, -sign(q.edge)*q.face
        t, z = lift.location[a]
        edges[t][(abs(p.edge), z+p.anchor)] = (position[a], position[b])
    end
    return edges
end

# Erase dual adjacencies along the proposed rim, then flood the two patches.
function _split_side(edges, n, rim, monitor)
    adj = [Int[] for _ in 1:n]
    for (edge, (a, b)) in edges
        _poll!(monitor)
        edge in rim && continue
        push!(adj[a], b)
        push!(adj[b], a)
    end
    seen = falses(n)
    function patch(i)
        queue = [i]
        seen[i] = true
        for v in queue, u in adj[v]
            seen[u] && continue
            seen[u] = true
            push!(queue, u)
        end
        return queue
    end
    patch(1)
    other = findfirst(!, seen)
    isnothing(other) && error("boundary rim did not separate its carrier")
    side = patch(other)
    all(seen) || error("boundary rim split its carrier into more than two patches")
    return BitSet(side)
end

function _cut_orbits(cat, w, monitor)
    lift = w.geometry.lift
    surfaces = _carrier_edges(w, monitor)
    present = _mask(cat, w.ids)
    univ = cat.universe
    orbits = _CutOrbit[]
    for (family, ids) in enumerate(cat.orbits)
        present[family] && continue
        _poll!(monitor)
        # The first rim represents its whole orbit. Its stabilizer may
        # exchange carriers, so keep every distinct image of the placement.
        f = first(ids)
        r = univ.occurrences[first(univ.ranges[f])]
        seen = Set{Tuple{Int,Int,_Offset}}()
        for i in w.faces.incident[abs(r.edge)]
            _poll!(monitor)
            p = w.faces.occurrences[i]
            t, z = lift.location[sign(p.edge)*p.face]
            shift = z + p.anchor - r.anchor
            (f, t, shift) in seen && continue
            all(univ.ranges[f]) do j
                q = univ.occurrences[j]
                haskey(surfaces[t], (abs(q.edge), shift+q.anchor))
            end || continue
            copies = _Placement[]
            for (a, action) in enumerate(cat.actions)
                image = action.faces[f]
                tile, offset = w.geometry.tile_maps[a][t]
                origin = action.symmetry.basis*shift + image.shift - offset
                key = (image.face, tile, origin)
                key in seen && continue
                push!(seen, key)
                rim = Set((abs(q.edge), origin+q.anchor)
                          for q in view(univ.occurrences, univ.ranges[image.face]))
                side = _split_side(surfaces[tile], length(lift.tiles[tile]), rim, monitor)
                push!(copies, _Placement(key..., side))
            end
            sort!(copies; by=_placement_key)
            push!(orbits, _CutOrbit(family, copies, length(univ.words[f])))
        end
    end
    return orbits
end

# Face 1 is in the fourth intersection. Keep one face from each region
# as evidence, even when the winning competitor loses another comparison.
function _crosses(p, q)
    a, b = p.side, q.side
    return p.tile == q.tile && !isdisjoint(a, b) && !issubset(a, b) && !issubset(b, a)
end

function _cut_competition(eligible, monitor)
    carriers = Dict{Int,Vector{Tuple{Int,_Placement}}}()
    lost = falses(length(eligible))
    losses = NamedTuple[]
    function defeat(i, p, j, q)
        (lost[i] || eligible[i].length < eligible[j].length) && return
        lost[i] = true
        a, b = p.side, q.side
        intersections = (first(intersect(a, b)), first(setdiff(a, b)), first(setdiff(b, a)), 1)
        push!(losses, (; loser=p, rival=q, lengths=(eligible[i].length, eligible[j].length),
                        intersections))
    end
    for (i, orbit) in enumerate(eligible), p in orbit.placements
        peers = get!(Vector{Tuple{Int,_Placement}}, carriers, p.tile)
        for (j, q) in peers
            _poll!(monitor)
            i == j && continue
            _crosses(p, q) || continue
            defeat(i, p, j, q)
            defeat(j, q, i, p)
        end
        push!(peers, (i, p))
    end
    return (; eligible, survivors=eligible[.!lost], losses)
end

function _cut_choices(cat, w, monitor)
    eligible = filter(_cut_orbits(cat, w, monitor)) do orbit
        !isnothing(_subdivide(cat, w, (orbit,), monitor))
    end
    return _cut_competition(eligible, monitor)
end
