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
    (; endpoints, tiles, polygons) = _tiling_boundaries(c)
    coords = _tiling_positions(c, endpoints, positions)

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
