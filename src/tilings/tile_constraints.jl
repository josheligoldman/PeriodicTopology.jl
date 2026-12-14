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
function _consistent_tiles!(state, faces, succ, trail, depth, monitor)
    for k in depth+1:length(trail)
        x = trail[k]
        r, q = faces.occurrences[x], faces.occurrences[succ[x]]
        a = _side_index(sign(r.edge) * r.face)
        b = _side_index(-sign(q.edge) * q.face)
        if !_constrain!(state, a, b, r.anchor - q.anchor)
            _count!(monitor, :translation_rejections)
            return false
        end
        if _capacity(state) < state.target
            _count!(monitor, :capacity_rejections)
            return false
        end
    end
    return true
end
