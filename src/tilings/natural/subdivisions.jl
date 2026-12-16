struct _CutTree
    owner::Vector{Int}
    parent::Vector{Int}
    cuts::Vector{_Placement}
end

# Process larger sides first. A new side must lie in a single chamber,
# which becomes its parent. Node 1 is the chamber at the anchor face;
# each subsequent node is separated from its parent by exactly one disk.
function _chambers(perimeter, lengths, cuts, monitor)
    sort!(cuts; by=p -> -length(p.side))
    owner = ones(Int, length(lengths))
    parent = [0]
    lists = [Int[] for _ in 1:length(cuts)+1]
    for (i, p) in enumerate(cuts)
        _poll!(monitor)
        j = owner[first(p.side)]
        all(k -> owner[k] == j, p.side) || return nothing
        j > 1 && p.side == cuts[j-1].side && return nothing
        push!(parent, j)
        for k in p.side
            owner[k] = i+1
        end
        n = perimeter(p)
        push!(lists[j], n)
        push!(lists[i+1], n)
    end
    for (i, n) in enumerate(lengths)
        push!(lists[owner[i]], n)
    end
    all(_local_strength, lists) || return nothing
    return _CutTree(owner, parent, cuts)
end

# In each old sector, walk the tree path between the two inherited
# boundary faces. Splice one occurrence per interface into that sector.
# Parent indices are smaller, so ascending the larger index at each step
# meets at the common ancestor, even for disks sharing an entire rim arc.
function _splice_cuts!(succ, w, t, tree, faces, ids, renumber, monitor)
    lift = w.geometry.lift
    owner = Dict(s => i for (s, i) in zip(lift.tiles[t], tree.owner))
    rims = map(tree.cuts) do cut
        f = searchsortedfirst(ids, cut.rim)
        Dict((abs(faces.occurrences[i].edge), cut.shift + faces.occurrences[i].anchor) => i
             for i in faces.ranges[f])
    end
    for side in lift.tiles[t]
        _poll!(monitor)
        z = last(lift.location[side])
        for i in w.faces.ranges[abs(side)]
            p = w.faces.occurrences[i]
            sign(p.edge) == sign(side) || continue
            j = w.geometry.successor[i]
            q = w.faces.occurrences[j]
            a, b = owner[side], owner[-sign(q.edge)*q.face]
            edge = (abs(p.edge), z+p.anchor)
            left, right = renumber[i], renumber[j]
            while a != b
                if a > b
                    r = rims[a-1][edge]
                    succ[left] = r
                    left, a = r, tree.parent[a]
                else
                    r = rims[b-1][edge]
                    succ[r] = right
                    right, b = r, tree.parent[b]
                end
            end
            succ[left] = right
        end
    end
end

function _subdivide(cat, w, orbits, monitor)
    isempty(orbits) && return w
    ids = copy(w.ids)
    seen = BitSet(ids)
    carriers = Dict{Int,Vector{_Placement}}()
    for orbit in orbits, p in orbit.placements
        _poll!(monitor)
        # Distinct carriers of one physical rim are exclusive, even
        # within an orbit permuted by the stabilizer of that rim.
        p.rim in seen && return nothing
        push!(seen, p.rim)
        push!(ids, p.rim)
        cuts = get!(Vector{_Placement}, carriers, p.tile)
        push!(cuts, p)
    end
    sort!(ids)
    trees = Dict{Int,_CutTree}()
    for (t, cuts) in carriers
        lengths = [length(w.faces.words[abs(s)]) for s in w.geometry.lift.tiles[t]]
        tree = _chambers(p -> length(cat.universe.words[p.rim]), lengths, cuts, monitor)
        isnothing(tree) && return nothing
        trees[t] = tree
    end

    faces, actions = _restriction(cat, ids)
    renumber = zeros(Int, length(w.geometry.successor))
    for (i, f) in enumerate(w.ids)
        renumber[w.faces.ranges[i]] .= faces.ranges[searchsortedfirst(ids, f)]
    end
    succ = zeros(Int, length(faces.occurrences))
    succ[renumber] = renumber[w.geometry.successor]
    for (t, tree) in trees
        _splice_cuts!(succ, w, t, tree, faces, ids, renumber, monitor)
    end
    # The parent proof still applies after adding disks. Reconstruct and
    # verify the marked incidence system without searching for new orders.
    rotation = _checked_rotation(faces, actions, succ, monitor)
    geometry = _reconstruct(faces, actions, succ, rotation.links)
    isnothing(geometry) && error("subdivision lost its marked cell structure")
    _locally_strong(faces, geometry.lift) || error("reconstructed chambers failed local strength")
    return merge(w, (; faces, ids, actions, geometry))
end
