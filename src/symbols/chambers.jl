# A flag consists of a vertex on an edge on a face of a tile. Pair flags
# differing at exactly one rank. Consecutive blocks share the same lower
# incidence order on both sides of a fixed edge or face.
function _pair_chambers!(s, rank, a, b, count=1)
    for j in 0:count-1
        s[a+j, rank] = b+j
        s[b+j, rank] = a+j
    end
end

function _chamber_neighbors(tiling)
    (; endpoints, boundaries, tiles) = _tiling_boundaries(tiling)
    # Each face has two sides and each of its edges has two endpoints.
    s = zeros(Int, 4 * sum(length, boundaries), 4)
    first_side = zeros(Int, length(boundaries))
    first_edge = Dict{Tuple{Int,_Offset},Int}()
    first_corner = Dict{Tuple{Int,_Offset},Int}()
    d = 1
    for tile in tiles
        empty!(first_edge)
        for face in tile
            # Both copies use the same representative of the face. Crossing
            # to the adjacent tile preserves the entire block of edge flags.
            boundary = boundaries[face.index]
            side = first_side[face.index]
            if iszero(side)
                first_side[face.index] = d
            else
                _pair_chambers!(s, 4, d, side, 2 * length(boundary))
            end
            empty!(first_corner)
            for edge in boundary
                # Identify the edge in the tile's frame and each corner in
                # the face's frame. Indices alone lose periodic self-gluings.
                image = (edge.index, edge.ofs + face.ofs)
                other = get!(first_edge, image, d)
                other == d || _pair_chambers!(s, 3, d, other, 2)
                _pair_chambers!(s, 1, d, d+1)
                for vertex in endpoints[edge.index]
                    corner = (vertex.index, vertex.ofs + edge.ofs)
                    partner = get!(first_corner, corner, d)
                    partner == d || _pair_chambers!(s, 2, d, partner)
                    d += 1
                end
            end
        end
    end
    return s
end
