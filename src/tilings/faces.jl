# Each boundary step has its own occurrence ID. The anchor is the offset
# of the positive edge's source, independent of the direction of traversal.
struct _Occurrence
    face::Int
    index::Int
    edge::Int
    anchor::_Offset
end

# The occurrence anchor always refers to the positive edge. A reversed
# step starts at its other endpoint, even for a quotient loop.
@inline function _rim_vertex(net, r::_Occurrence, z=zero(_Offset))
    u, _, t = _step(net, r.edge)
    return (u, r.edge > 0 ? z + r.anchor : z + r.anchor - t)
end

const _LiftedVertex = Tuple{Int,_Offset}

struct _FaceSet
    net::_VoltageGraph
    words::Vector{Vector{Int}}
    occurrences::Vector{_Occurrence}
    ranges::Vector{UnitRange{Int}}
    incident::Vector{Vector{Int}}
    corners::Vector{Vector{Tuple{Int,Int}}}
end

function _FaceSet(net, words)
    occ = _Occurrence[]
    ranges = UnitRange{Int}[]
    incident = [Int[] for _ in net.edges]
    corners = [Tuple{Int,Int}[] for _ in net.out]
    for (f, word) in enumerate(words)
        ids = length(occ) .+ (1:length(word))
        push!(ranges, ids)
        z = zero(_Offset)
        for (j, id) in enumerate(word)
            _, v, t = _step(net, id)
            k = mod1(j + 1, length(word))
            push!(occ, _Occurrence(f, j, id, id > 0 ? z : z + t))
            push!(incident[abs(id)], ids[j])
            # A dart's sign selects the outgoing germ at the corresponding
            # end of the positive edge. Each corner exchanges two such darts.
            push!(corners[v], (-sign(id)*ids[j], sign(word[k])*ids[k]))
            z += t
        end
        iszero(z) || error("face boundary has nonzero voltage")
    end
    return _FaceSet(net, words, occ, ranges, incident, corners)
end

function _edge_images(net, symmetry)
    lookup = Dict(_step(net, id) => id for star in net.out for id in star)
    p, b, A = symmetry.image, symmetry.shifts, symmetry.basis
    return [lookup[(p[e.src], p[e.dst.v], A*e.dst.ofs + b[e.dst.v] - b[e.src])]
            for e in net.edges]
end

struct _FaceImage
    face::Int
    orientation::Int
    shift::_Offset
end

struct _FaceAction
    symmetry::_NetSymmetry
    orientation::Int
    edges::Vector{Int}
    faces::Vector{_FaceImage}
    occurrences::Vector{Int}
end

# Recover the attaching map, including the exact cyclic starting position.
# A simple lifted polygon cannot have a proper cyclic period.
function _match_face!(images, faces, f, mapped, target, symmetry)
    word = faces.words[target]
    n = length(word)
    for d in (1, -1), start in eachindex(word)
        index(j) = mod1(start + d*(j-1), n)
        all(j -> mapped[j] == d*word[index(j)], 1:n) || continue
        for (j, r) in enumerate(faces.ranges[f])
            images[r] = faces.ranges[target][index(j)]
        end
        v = first(_step(faces.net, faces.words[f][1]))
        j = d == 1 ? start : mod1(start+1, n)
        r = faces.occurrences[faces.ranges[target][j]]
        z = r.anchor
        r.edge < 0 && (z += faces.net.edges[-r.edge].dst.ofs)
        return _FaceImage(target, d, symmetry.shifts[v] - z)
    end
    error("could not match an image of a simple polygon")
end

function _face_actions(faces, symmetries, monitor=nothing)
    lookup = Dict(w => i for (i, w) in enumerate(faces.words))
    actions = _FaceAction[]
    for symmetry in symmetries
        edge_map = _edge_images(faces.net, symmetry)
        images = zeros(Int, length(faces.occurrences))
        face_map = _FaceImage[]
        for (f, word) in enumerate(faces.words)
            _poll!(monitor)
            mapped = [sign(id)*edge_map[abs(id)] for id in word]
            target = lookup[_ring_key(mapped)]
            push!(face_map, _match_face!(images, faces, f, mapped, target, symmetry))
        end
        isperm(images) || error("symmetry did not permute face occurrences")
        orientation = Int(det(Rational{BigInt}.(symmetry.basis)))
        push!(actions, _FaceAction(symmetry, orientation, edge_map, face_map, images))
    end
    return actions
end

# The normalizer supplies every point operation, including identity.
function _face_orbits(words, actions)
    seen = falses(length(words))
    orbits = Vector{Int}[]
    for f in eachindex(words)
        seen[f] && continue
        orbit = sort!(unique([a.faces[f].face for a in actions]))
        seen[orbit] .= true
        push!(orbits, orbit)
    end
    return sort!(orbits; by=o -> (length(words[first(o)]), -length(o), first(o)))
end

# The selected faces form a union of whole orbits. Restrict the cached
# action in the numbering of this selection, including cyclic shifts and
# repeated occurrences of a translated edge in the same polygon.
function _restrict_actions(universe, actions, selected, ids, index)
    fill!(index, 0)
    index[ids] = eachindex(ids)
    result = _FaceAction[]
    for a in actions
        images = _FaceImage[]
        occurrences = similar(selected.occurrences, Int)
        for (i, f) in enumerate(ids)
            image = a.faces[f]
            j = index[image.face]
            iszero(j) && error("selected families are not symmetry closed")
            push!(images, _FaceImage(j, image.orientation, image.shift))
            shift = first(selected.ranges[j]) - first(universe.ranges[image.face])
            for (r, old) in zip(selected.ranges[i], universe.ranges[f])
                occurrences[r] = a.occurrences[old] + shift
            end
        end
        push!(result, _FaceAction(a.symmetry, a.orientation, a.edges, images, occurrences))
    end
    return result
end
