# Extract downward incidence once. Neither adjacency nor composed incidence
# needs to have been populated on an otherwise complete tiling.
function _tiling_incidence(c, rank)
    links = _relations(c, c.incidence, rank, rank-1)
    n = c.rank_sizes[rank]
    n > 0 || throw(ArgumentError("empty tiling rank $rank"))
    length(links) == n || throw(ArgumentError("incomplete incidence at rank $rank"))
    used = falses(c.rank_sizes[rank-1])
    boundaries = map(1:n) do i
        haskey(links, i) && !isempty(links[i]) ||
            throw(ArgumentError("missing boundary for rank $rank cell $i"))
        children = [link.dst for link in links[i]]
        rank == 2 && length(children) != 2 &&
            throw(ArgumentError("edge $i must have two endpoints"))
        allunique(children) || throw(ArgumentError("duplicate incidence at rank $rank cell $i"))
        for child in children
            child.rank == rank-1 && has_cell(c, rank-1, child.index) ||
                throw(ArgumentError("invalid boundary at rank $rank cell $i"))
            used[child.index] = true
        end
        children
    end
    all(used) || throw(ArgumentError("unused cell at rank $(rank-1)"))
    return boundaries
end

# A face may visit the same vertex orbit many times. Walk the cycle in the
# lift, where (vertex, translation) identifies a distinct corner.
const _FaceCorner = Tuple{Int,_Offset}

function _face_cycle(i, boundary, endpoints)
    adj = Dict{_FaceCorner,Vector{_FaceCorner}}()
    for edge in boundary
        a, b = endpoints[edge.index]
        u = (a.index, a.ofs + edge.ofs)
        v = (b.index, b.ofs + edge.ofs)
        push!(get!(Vector{_FaceCorner}, adj, u), v)
        push!(get!(Vector{_FaceCorner}, adj, v), u)
    end
    length(adj) >= 3 && all(ns -> length(ns) == 2, values(adj)) && _connected(adj) ||
        throw(ArgumentError("boundary of face $i must be a single cycle"))

    # Choose the same start and direction regardless of incidence order.
    start = minimum(keys(adj))
    cycle = [start, minimum(adj[start])]
    while length(cycle) < length(adj)
        a, b = adj[last(cycle)]
        push!(cycle, a == cycle[end-1] ? b : a)
    end
    return cycle
end

function _check_tiles(tiles, boundaries)
    sides = zeros(Int, length(boundaries))
    for (i, tile) in enumerate(tiles)
        counts = Dict{Tuple{Int,_Offset},Int}()
        for face in tile
            sides[face.index] += 1
            for edge in boundaries[face.index]
                image = (edge.index, edge.ofs + face.ofs)
                counts[image] = get(counts, image, 0) + 1
            end
        end
        all(==(2), values(counts)) ||
            throw(ArgumentError("each edge of tile $i must belong to two faces"))
    end
    all(==(2), sides) || throw(ArgumentError("each face must belong to two tile images"))
end

function _tiling_boundaries(c)
    endpoints = _tiling_incidence(c, 2)
    boundaries = _tiling_incidence(c, 3)
    tiles = _tiling_incidence(c, 4)
    polygons = [_face_cycle(i, boundary, endpoints) for (i, boundary) in enumerate(boundaries)]
    _check_tiles(tiles, boundaries)
    return (; endpoints, boundaries, tiles, polygons)
end
