# The former production solver is retained as a differential oracle.
module RotationReference
using StaticArrays
using PeriodicTopology: _Offset, _spherical_links, _germ, _connected

# Test coverage with all available faces. Apply the planar bound to distinct
# neighbors only, never to the number of darts in the multigraph.
function possible_links(faces)
    all(ids -> length(ids) >= 2, faces.incident) || return false
    for (v, star) in enumerate(faces.net.out)
        adj = Dict(e => Set{Int}() for e in star)
        for (a, b) in faces.corners[v]
            u, w = _germ(faces, a), _germ(faces, b)
            push!(adj[u], w)
            push!(adj[w], u)
        end
        _connected(adj) || return false
        if length(star) >= 3
            sum(length, values(adj)) <= 6*length(star) - 12 || return false
        end
    end
    return true
end

# Partial version of the side graph in tiles.jl, local to one choice of faces.
# Each node is one signed face side. A forced edge sector joins two nodes in
# the same tile and fixes their relative lattice translation.
struct _TileConstraints
    target::Int
    parent::Vector{Int}
    size::Vector{Int}
    offset::Vector{_Offset}    # position relative to parent
    counts::MVector{3,Int}    # components of size 1, 2, and at least 3
    trail::Vector{Int}        # roots attached by successful unions
end

function _TileConstraints(nfaces::Int, target::Int)
    n = 2nfaces
    return _TileConstraints(target, collect(1:n), ones(Int, n), fill(zero(_Offset), n),
                            MVector(n, 0, 0), Int[])
end

function _TileConstraints(faces)
    n = length(faces.words)
    return _TileConstraints(n, length(faces.net.out) - length(faces.net.edges) + n)
end

# Every final tile needs at least three sides. At most c tiles contain a
# currently large component. Each other tile consumes at least two small
# components and at least three of the a + 2b sides in those components.
_tile_capacity(a, b, c) = c + min((a + b) ÷ 2, (a + 2b) ÷ 3)
_capacity(state) = _tile_capacity(state.counts...)

# Union by size keeps paths logarithmic. No path compression: only a merge
# changes a parent, so one trail entry suffices to undo it.
function _root_offset(state, i)
    z = zero(_Offset)
    while state.parent[i] != i
        z += state.offset[i]
        i = state.parent[i]
    end
    return i, z
end

# Enforce p(b) = p(a) + t. A mismatch within a component connects a face
# side to its own nonzero translate and would force an infinite tile.
function _constrain!(state, a, b, t)
    i, u = _root_offset(state, a)
    j, v = _root_offset(state, b)
    delta = u + t - v
    i == j && return iszero(delta)
    if state.size[i] < state.size[j]
        i, j = j, i
        delta = -delta
    end
    push!(state.trail, j)
    state.parent[j] = i
    state.offset[j] = delta
    state.counts[min(3, state.size[i])] -= 1
    state.counts[min(3, state.size[j])] -= 1
    state.size[i] += state.size[j]
    state.counts[min(3, state.size[i])] += 1
    return true
end

_snapshot(state) = (length(state.trail), Tuple(state.counts))

function _rollback!(state, snapshot)
    depth, counts = snapshot
    while length(state.trail) > depth
        j = pop!(state.trail)
        state.size[state.parent[j]] -= state.size[j]
        state.parent[j] = j
        state.offset[j] = zero(_Offset)
    end
    state.counts .= counts
    return nothing
end

_side_index(side) = 2abs(side) - (side > 0)

# The sector trail includes every symmetry image. Process each new assignment
# once, including distinct occurrences of the same face in translated cells.
function _consistent_tiles!(state, faces, succ, trail, depth)
    for k in depth+1:length(trail)
        x = trail[k]
        r, q = faces.occurrences[x], faces.occurrences[succ[x]]
        a = _side_index(sign(r.edge) * r.face)
        b = _side_index(-sign(q.edge) * q.face)
        if !_constrain!(state, a, b, r.anchor - q.anchor)
            return false
        end
        if _capacity(state) < state.target
            return false
        end
    end
    return true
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

# Enumerate with only the original symmetry and subcycle checks. Copying
# each branch also makes the reference independent of the undo logic.
function orders(visit, faces, actions)
    function extend(succ, pred)
        r = findfirst(iszero, succ)
        if isnothing(r)
            links = _spherical_links(faces, succ, pred)
            isnothing(links) || visit(succ, links)
            return
        end
        for q in faces.incident[abs(faces.occurrences[r].edge)]
            (r == q || !iszero(pred[q])) && continue
            s, p = copy(succ), copy(pred)
            _force_sector!(s, p, Int[], faces, actions, r, q) && extend(s, p)
        end
    end
    succ = zeros(Int, length(faces.occurrences))
    extend(succ, copy(succ))
end

# Enumerate circular orders directly as successor bijections. Returning true
# from visit stops only this face set's search.
function _rotations(visit, faces, actions)
    succ = zeros(Int, length(faces.occurrences))
    pred = copy(succ)
    trail = Int[]
    tiles = _TileConstraints(faces)
    function extend(i)
        r = findnext(iszero, succ, i)
        if isnothing(r)
            links = _spherical_links(faces, succ, pred)
            if isnothing(links)
                return false
            end
            return visit(succ, links)
        end
        e = abs(faces.occurrences[r].edge)
        for q in faces.incident[e]
            (q == r || !iszero(pred[q])) && continue
            checkpoint = length(trail)
            snapshot = _snapshot(tiles)
            if _force_sector!(succ, pred, trail, faces, actions, r, q) &&
               _consistent_tiles!(tiles, faces, succ, trail, checkpoint) && extend(r+1)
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

end
