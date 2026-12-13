# Signed face IDs distinguish the two sides of each polygon. A sector
# determines both a side adjacency and a gluing of two boundary occurrences.
function _side_graph(faces, succ)
    arcs = Dict(s*f => Tuple{Int,_Offset}[] for f in eachindex(faces.words) for s in (-1,1))
    for (i, j) in enumerate(succ)
        r, q = faces.occurrences[i], faces.occurrences[j]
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

# Count the edge and vertex images of the abstract polygon gluing. Because
# every occurrence already has a specified mate, exactly two preimages per
# edge and one circular link per lifted vertex certify injectivity there.
function _sphere(faces, sides, location)
    disks = Set{Tuple{Int,_Offset}}()
    edges = Dict{Tuple{Int,_Offset},Vector{Int}}()
    links = Dict{Tuple{Int,_Offset},Dict{Int,Vector{Int}}}()
    for side in sides
        f = abs(side)
        _, z = location[side]
        (f, z) in disks && return nothing
        push!(disks, (f, z))
        previous = last(faces.words[f])
        for id in faces.ranges[f]
            r = faces.occurrences[id]
            edge = (abs(r.edge), z + r.anchor)
            push!(get!(Vector{Int}, edges, edge), sign(side)*sign(r.edge))

            u, _, t = _step(faces.net, r.edge)
            corner = (u, r.edge > 0 ? edge[2] : edge[2] - t)
            link = get!(Dict{Int,Vector{Int}}, links, corner)
            push!(get!(Vector{Int}, link, -previous), r.edge)
            push!(get!(Vector{Int}, link, r.edge), -previous)
            previous = r.edge
        end
    end
    all(ds -> length(ds) == 2 && sum(ds) == 0, values(edges)) || return nothing
    for link in values(links)
        all(ns -> length(ns) == 2, values(link)) && _connected(link) || return nothing
    end
    V, E, F = length(links), length(edges), length(disks)
    V - E + F == 2 || return nothing
    return (; V, E, F, corners=collect(keys(links)))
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

function _manifold(faces, lift, links)
    net = faces.net
    length(net.out) - length(net.edges) + length(faces.words) == length(lift.tiles) ||
        return nothing
    spheres = [_sphere(faces, sides, lift.location) for sides in lift.tiles]
    any(isnothing, spheres) && return nothing
    unseen = Set((i, v, z) for (i, s) in enumerate(spheres) for (v, z) in s.corners)
    for regions in links, region in regions
        corner = _corner(faces, lift.location, first(region))
        corner in unseen || return nothing
        all(r -> _corner(faces, lift.location, r) == corner, region) || return nothing
        delete!(unseen, corner)
    end
    isempty(unseen) || return nothing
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
            isnothing(image) || image == candidate || return nothing
            image = candidate
        end
        push!(images, image)
    end
    isperm(first.(images)) || return nothing
    return images
end

function _reconstruct(faces, actions, succ, links)
    lift = _lift_sides(_side_graph(faces, succ))
    isnothing(lift) && return nothing
    spheres = _manifold(faces, lift, links)
    isnothing(spheres) && return nothing
    tile_maps = [_tile_images(action, lift) for action in actions]
    any(isnothing, tile_maps) && return nothing
    return (; lift, spheres, tile_maps, links, successor=copy(succ))
end
