# Extract downward incidence once. Neither adjacency nor composed incidence
# needs to have been populated on an otherwise complete tiling.
function _tiling_incidence(c, rank)
    links = _relations(c, c.incidence, rank, rank-1)
    n = c.rank_sizes[rank]
    n > 0 || throw(ArgumentError("empty tiling rank $rank"))
    return map(1:n) do i
        haskey(links, i) && !isempty(links[i]) ||
            throw(ArgumentError("missing boundary for rank $rank cell $i"))
        children = [link.dst for link in links[i]]
        rank == 2 && length(children) != 2 &&
            throw(ArgumentError("edge $i must have two endpoints"))
        allunique(children) || throw(ArgumentError("duplicate incidence at rank $rank cell $i"))
        children
    end
end

function _tiling_positions(c, endpoints, positions)
    n = c.rank_sizes[1]
    if isnothing(positions)
        # The edge representative can be in any cell. Its shift cancels.
        edges = [PeriodicEdge(u.index, v.index, v.ofs - u.ofs) for (u, v) in endpoints]
        positions = _positions(PeriodicGraph(n, edges))
    end
    length(positions) == n && all(p -> length(p) == 3, positions) ||
        throw(ArgumentError("expected one fractional coordinate triple per vertex"))
    points = [SVector{3,Float64}(p) for p in positions]
    all(p -> all(isfinite, p), points) || throw(ArgumentError("non-finite vertex position"))

    # WebGavrog identifies corners within 0.001 modulo the unit lattice.
    for i in 1:n, j in 1:i-1
        d = points[i] - points[j]
        sum(abs2, d - round.(d)) < 1e-6 &&
            throw(ArgumentError("WebGavrog would merge vertices $i and $j. Supply distinct positions."))
    end
    return points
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

"""
    write_3dt(destination, tiling::PeriodicComplex{3}; name="unnamed_1", positions=nothing)
    write_3dt(destination, tilings::AbstractDict)

Write explicit `TILING` blocks for WebGavrog to a CGD path or stream. Each
complex must have vertices, edges, faces and tiles at ranks 1 through 4.
Dictionary keys give the block names in sorted order.

By default use equilibrium coordinates in a unit cubic cell. For a single
tiling, `positions` can supply one fractional coordinate triple per vertex
in the complex's own indexing and choice of periodic representatives.
"""
write_3dt(path::AbstractString, data; kwargs...) = _write_file(write_3dt, path, data; kwargs...)
write_3dt(io::IO, tilings::AbstractDict) = _write_entries(write_3dt, io, tilings)

function write_3dt(io::IO, c::PeriodicComplex{3}; name="unnamed_1", positions=nothing)
    endpoints = _tiling_incidence(c, 2)
    boundaries = _tiling_incidence(c, 3)
    tiles = _tiling_incidence(c, 4)
    coords = _tiling_positions(c, endpoints, positions)
    polygons = [_face_cycle(i, boundary, endpoints) for (i, boundary) in enumerate(boundaries)]
    _check_tiles(tiles, boundaries)

    _write_header(io, "TILING", name)
    println(io, "  GROUP P1")
    println(io, "  CELL 1 1 1 90 90 90")
    for tile in tiles
        println(io, "  TILE ", length(tile))
        for face in tile
            corners = polygons[face.index]
            println(io, "    FACE ", length(corners))
            for (vertex, offset) in corners
                p = coords[vertex] + (offset + face.ofs)
                println(io, "      ", join(p, ' '))
            end
        end
    end
    println(io, "END")
    return nothing
end
