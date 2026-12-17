# Signed face IDs distinguish the two sides of each polygon. A sector
# determines both a side adjacency and a gluing of two boundary occurrences.
function _side_graph(faces, succ)
    arcs = Dict(s*f => Tuple{Int,_Offset}[] for f in eachindex(faces.words) for s in (-1,1))
    for (i, j) in enumerate(succ)
        r, q = faces.occurrences[i], faces.occurrences[j]
        abs(r.edge) == abs(q.edge) || error("sector connects different edges")
        a = sign(r.edge) * r.face
        b = -sign(q.edge) * q.face
        t = r.anchor - q.anchor
        push!(arcs[a], (b, t))
        push!(arcs[b], (a, -t))
    end
    return arcs
end

# A nonzero residual at any arc, including a loop, generates infinitely many
# translates in one component. No radius or supercell cutoff is involved.
function _lift_sides(arcs)
    location = Dict{Int,Tuple{Int,_Offset}}()
    tiles = Vector{Int}[]
    for root in sort!(collect(keys(arcs)))
        haskey(location, root) && continue
        sides = [root]
        push!(tiles, sides)
        location[root] = (length(tiles), zero(_Offset))
        for a in sides
            tile, p = location[a]
            for (b, t) in arcs[a]
                if haskey(location, b)
                    location[b] == (tile, p+t) || return nothing
                else
                    location[b] = (tile, p+t)
                    push!(sides, b)
                end
            end
        end
    end
    return (; tiles, location)
end

# A dart in a region enters the sector before that occurrence in the local
# order. Recover the tile corner from either end of each incident edge.
function _corner(faces, location, dart)
    r = faces.occurrences[abs(dart)]
    side = -sign(dart)*sign(r.edge)*r.face
    tile, p = location[side]
    edge = faces.net.edges[abs(r.edge)]
    z = p + r.anchor
    return dart > 0 ? (tile, edge.src, z) : (tile, edge.dst.v, z + edge.dst.ofs)
end

# The link-region cycles are exactly the abstract shell vertices. A dart
# selects a signed polygon corner. Exchanging the two darts of that corner
# and turning across its edge gap follows the next glued corner. Thus each
# cycle already gives one circular vertex link before looking at its image.
function _shell_vertices(faces, lift, links)
    vertices = [Tuple{Int,_Offset}[] for _ in lift.tiles]
    seen = Set{Tuple{Int,Int,_Offset}}()
    for (v, regions) in enumerate(links), region in regions
        corner = _corner(faces, lift.location, first(region))
        tile, u, z = corner
        u == v && all(r -> _corner(faces, lift.location, r) == corner, region) ||
            error("glued polygon corners disagree on their image")
        # Two distinct abstract vertices touching at one lifted vertex pinch
        # the shell. The same vertex label at a different shift is fine.
        corner in seen && return nothing
        push!(seen, corner)
        push!(vertices[tile], (v, z))
    end
    return vertices
end

# The side traversal gives connected, oriented shells. Each directed gap
# pairs one positive traversal with one negative traversal of the same
# lifted edge, so enumerate each abstract edge once via its positive use.
function _sphere(faces, sides, location, corners)
    edges = Set{Tuple{Int,_Offset}}()
    for side in sides
        # The two sides of a disk may belong to translates of one tile.
        location[side] == location[-side] && return nothing
        _, z = location[side]
        for i in faces.ranges[abs(side)]
            r = faces.occurrences[i]
            sign(r.edge) == sign(side) || continue
            edge = (abs(r.edge), z + r.anchor)
            edge in edges && return nothing
            push!(edges, edge)
        end
    end
    V, E, F = length(corners), length(edges), length(sides)
    V - E + F == 2 || return nothing
    return (; V, E, F, corners)
end

function _manifold(faces, lift, links)
    net = faces.net
    expected = length(net.out) - length(net.edges) + length(faces.words)
    expected == length(lift.tiles) > 0 || return nothing
    vertices = _shell_vertices(faces, lift, links)
    isnothing(vertices) && return nothing
    spheres = [_sphere(faces, sides, lift.location, corners)
               for (sides, corners) in zip(lift.tiles, vertices)]
    any(isnothing, spheres) && return nothing
    return spheres
end

# Each mapped face side specifies its unique incident tile. All sides of
# one tile must specify the same image, down to its lattice translation.
function _tile_images(action, lift)
    images = Tuple{Int,_Offset}[]
    for sides in lift.tiles
        image = nothing
        for side in sides
            f = action.faces[abs(side)]
            mapped = sign(side)*action.orientation*f.orientation*f.face
            j, offset = lift.location[mapped]
            p = last(lift.location[side])
            candidate = (j, action.symmetry.basis*p + f.shift - offset)
            isnothing(image) || image == candidate ||
                error("point symmetry split a lifted tile")
            image = candidate
        end
        push!(images, image)
    end
    isperm(first.(images)) || error("point symmetry did not permute tiles")
    return images
end

function _reconstruct(faces, actions, succ, links)
    lift = _lift_sides(_side_graph(faces, succ))
    isnothing(lift) && return nothing
    spheres = _manifold(faces, lift, links)
    isnothing(spheres) && return nothing
    tile_maps = [_tile_images(action, lift) for action in actions]
    return (; lift, spheres, tile_maps, links, successor=copy(succ))
end
