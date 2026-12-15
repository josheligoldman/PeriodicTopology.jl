# The occurrence anchor always refers to the positive edge. A reversed
# step starts at its other endpoint, even for a quotient loop.
@inline function _rim_vertex(net, r::_Occurrence, z=zero(_Offset))
    u, _, t = _step(net, r.edge)
    return (u, r.edge > 0 ? z + r.anchor : z + r.anchor - t)
end

const _LiftedVertex = Tuple{Int,_Offset}

# From tile X at a, cross signed side f at a+rim to tile Y at a+shift.
struct _DualArc
    side::Int
    tile::Int
    shift::_Offset
    rim::_Offset
end

struct _Coarsening
    net::_VoltageGraph
    vertices::Vector{Set{_LiftedVertex}}
    rims::Vector{Set{_LiftedVertex}}
    # All incidences count, including both ends of loops. Index families
    # by catalogue orbit, but faces by the witness's local numbering.
    incident::Vector{Dict{Int,Vector{_DualArc}}}
    representative::Dict{Int,Tuple{Int,Int}}
end

function _coarsening(witness, family, monitor=nothing)
    faces = witness.faces
    vertices = [Set{_LiftedVertex}(s.corners) for s in witness.spheres]
    rims = Set{_LiftedVertex}[]
    for ids in faces.ranges
        rim = Set{_LiftedVertex}()
        for i in ids
            _poll!(monitor)
            push!(rim, _rim_vertex(faces.net, faces.occurrences[i]))
        end
        push!(rims, rim)
    end
    return _dual(faces.net, vertices, rims, family[witness.ids], witness.lift.location, monitor)
end

function _dual(net, vertices, rims, families, location, monitor)
    incident = [Dict{Int,Vector{_DualArc}}() for _ in vertices]
    representative = Dict{Int,Tuple{Int,Int}}()
    for (f, family) in enumerate(families)
        _poll!(monitor)
        x, p = location[f]
        y, q = location[-f]
        push!(get!(Vector{_DualArc}, incident[x], family), _DualArc(f, y, p-q, p))
        push!(get!(Vector{_DualArc}, incident[y], family), _DualArc(-f, x, q-p, q))
        get!(representative, family, (x, y))
    end
    return _Coarsening(net, vertices, rims, incident, representative)
end

# The deleted quotient edges must form a forest, even if a cycle has
# nonzero voltage. At a vertex of a lifted tree, (#tiles - #deleted disks)
# counts the components that contain it. A single merged corner requires
# exactly one such component. Sum over all vertices to test this at once.
function _deletable(cache::_Coarsening, removed::BitVector, monitor=nothing)
    _count!(monitor, :forest_queries)
    seen = falses(length(cache.vertices))
    queue = Tuple{Int,Int,_Offset}[]
    # Tag corners by component rather than clearing a potentially large
    # hash table once for each of many small trees.
    component = Dict{_LiftedVertex,Int}()
    for root in eachindex(seen)
        _poll!(monitor)
        seen[root] && continue
        any(o -> removed[o], keys(cache.incident[root])) || continue
        empty!(queue)
        push!(queue, (root, 0, zero(_Offset)))
        seen[root] = true
        expected = distinct = 0
        for (x, incoming, a) in queue
            expected += length(cache.vertices[x])
            for (v, z) in cache.vertices[x]
                _poll!(monitor)
                corner = (v, z+a)
                if get(component, corner, 0) != root
                    component[corner] = root
                    distinct += 1
                end
            end
            for (o, arcs) in cache.incident[x]
                removed[o] || continue
                for arc in arcs
                    _poll!(monitor)
                    arc.side == incoming && continue
                    seen[arc.tile] && return false
                    seen[arc.tile] = true
                    push!(queue, (arc.tile, -arc.side, a+arc.shift))
                    expected -= length(cache.rims[abs(arc.side)])
                end
            end
        end
        distinct == expected || return false
    end
    return true
end

# A single family acts transitively on its dual edges. In a forest some
# edge has a leaf, hence every edge has a leaf. One representative star
# (possibly just a pair) suffices. For a pair scan the smaller leaf.
function _star_center(cache, family)
    x, y = cache.representative[family]
    xleaf = length(cache.incident[x][family]) == 1
    yleaf = length(cache.incident[y][family]) == 1
    xleaf || yleaf || return 0
    xleaf && (!yleaf || length(cache.vertices[x]) <= length(cache.vertices[y])) && return y
    return x
end

# A leaf vertex outside its attaching rim must be in neither the center
# nor another leaf. All rim vertices already belong to the center.
function _star_deletable(cache, family, center, stamps, monitor)
    _count!(monitor, :star_queries)
    for arc in cache.incident[center][family]
        rim = cache.rims[abs(arc.side)]
        for (v, p) in cache.vertices[arc.tile]
            _poll!(monitor)
            z = p + arc.shift
            (v, z-arc.rim) in rim && continue
            key = (v, z)
            key in cache.vertices[center] && return false
            get(stamps, key, 0) == family && return false
            stamps[key] = family
        end
    end
    return true
end

# Pair keys use the second tile's translation relative to the first.
# A star cannot have repeated quotient tiles: each leaf has degree one.
_contact(x, y, shift) = x < y ? (x, y, shift) : (y, x, -shift)

function _shared_rim(cache, a, b, monitor)
    A, B = cache.rims[abs(a.side)], cache.rims[abs(b.side)]
    length(A) > length(B) && return _shared_rim(cache, b, a, monitor)
    common = 0
    for (v, z) in A
        _poll!(monitor)
        common += (v, z+a.rim-b.rim) in B
    end
    return common
end

# Count only the tile intersections that the requested stars need. At
# (v,0) a tile containing corner (v,z) has translation -z.
function _batch_stars!(answer, cache, queries, monitor)
    contacts = Dict{Tuple{Int,Int,_Offset},Int}()
    for (o, x) in queries
        _poll!(monitor)
        arcs = cache.incident[x][o]
        for (i, a) in enumerate(arcs)
            contacts[_contact(x, a.tile, a.shift)] = 0
            for j in 1:i-1
                _poll!(monitor)
                b = arcs[j]
                contacts[_contact(a.tile, b.tile, b.shift-a.shift)] = 0
            end
        end
    end
    at = [Tuple{Int,_Offset}[] for _ in cache.net.out]
    for (x, vertices) in enumerate(cache.vertices), (v, p) in vertices
        _poll!(monitor)
        for (y, q) in at[v]
            _poll!(monitor)
            x == y && continue
            key = _contact(y, x, q-p)
            haskey(contacts, key) && (contacts[key] += 1)
        end
        push!(at[v], (x, p))
    end
    for (o, x) in queries
        _count!(monitor, :batch_queries)
        arcs = cache.incident[x][o]
        answer[o] = true
        for (i, a) in enumerate(arcs)
            _poll!(monitor)
            if contacts[_contact(x, a.tile, a.shift)] != length(cache.rims[abs(a.side)])
                answer[o] = false
                break
            end
            for j in 1:i-1
                b = arcs[j]
                key = _contact(a.tile, b.tile, b.shift-a.shift)
                if contacts[key] != _shared_rim(cache, a, b, monitor)
                    answer[o] = false
                    break
                end
            end
            answer[o] || break
        end
    end
    return answer
end

function _removable(cache::_Coarsening, mask::BitVector, monitor=nothing)
    answer = falses(length(mask))
    queries = Tuple{Int,Int}[]
    direct = pair_work = 0
    for o in findall(mask)
        _poll!(monitor)
        x = _star_center(cache, o)
        iszero(x) && continue
        push!(queries, (o, x))
        arcs = cache.incident[x][o]
        for a in arcs
            _poll!(monitor)
            direct += length(cache.vertices[a.tile])
            pair_work += length(arcs) * length(cache.rims[abs(a.side)])
        end
    end
    # Charge one setup pass plus the actual number of pairs at each
    # vertex before paying to build the batch table.
    total = sum(length, cache.vertices)
    if direct > pair_work + total
        degrees = zeros(Int, length(cache.net.out))
        for vertices in cache.vertices, (v, _) in vertices
            _poll!(monitor)
            pair_work += degrees[v] + 1
            degrees[v] += 1
        end
        direct > pair_work && return _batch_stars!(answer, cache, queries, monitor)
    end
    stamps = Dict{_LiftedVertex,Int}()
    for (o, x) in queries
        length(stamps) > total && empty!(stamps)
        answer[o] = _star_deletable(cache, o, x, stamps, monitor)
    end
    return answer
end
