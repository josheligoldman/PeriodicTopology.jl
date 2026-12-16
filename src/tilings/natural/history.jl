# Restrict the actual candidate, including its orientation. The first basic
# order used to prove that this root exists can have different carriers.
function _natural_parent(cat, w, ids, monitor)
    ids == w.ids && return w
    faces, actions = _restriction(cat, ids)
    succ = _restrict_order(_flat(w), faces, ids, monitor)
    rotation = _checked_rotation(faces, actions, succ, monitor)
    geometry = _cells(faces, actions, succ, rotation.links, monitor)
    isnothing(geometry) && error("restriction to a basic support failed")
    _locally_strong(faces, geometry.lift) || error("local strength lost on coarsening")
    return (; faces, actions, ids, geometry)
end

# Locate an inserted disk in the original parent's frame. A retained signed
# side fixes the parent and offset of its chamber. Flood across deleted sides
# to also reach chambers with no original boundary faces.
function _inserted_placements(w, parent, monitor)
    fine, coarse = w.geometry.lift, parent.geometry.lift
    positions = Dict{Int,Tuple{Int,_Offset}}()
    queue = Int[]
    function locate(t, carrier, shift)
        if haskey(positions, t)
            positions[t] == (carrier, shift) || error("inconsistent parent translation")
        else
            positions[t] = (carrier, shift)
            push!(queue, t)
        end
    end
    retained = falses(length(w.ids))
    for (i, rim) in enumerate(parent.ids)
        j = searchsortedfirst(w.ids, rim)
        retained[j] = true
        for s in (-1, 1)
            tile, z = fine.location[s*j]
            carrier, p = coarse.location[s*i]
            locate(tile, carrier, p-z)
        end
    end
    for tile in queue
        _poll!(monitor)
        carrier, shift = positions[tile]
        for side in fine.tiles[tile]
            retained[abs(side)] && continue
            other, z = fine.location[-side]
            locate(other, carrier, shift + last(fine.location[side]) - z)
        end
    end
    length(positions) == length(fine.tiles) || error("chamber without a parent")
    inserted = Tuple{Int,Int,_Offset}[]
    for i in findall(!, retained)
        tile, z = fine.location[i]
        carrier, shift = positions[tile]
        push!(inserted, (w.ids[i], carrier, shift+z))
    end
    return inserted
end

# Recompute placements against the full catalogue, including cuts outside
# the final support. An exclusive alternative carrier alone is not a rival.
function _parent_comparison(cat, w, ids, monitor)
    parent = _natural_parent(cat, w, ids, monitor)
    inserted = _inserted_placements(w, parent, monitor)
    cuts = _cut_choices(cat, parent, monitor)
    surviving = Set(_placement_key(p) for o in cuts.survivors for p in o.placements)
    for key in inserted
        key in surviving && continue
        # One copy can disqualify the entire orbit.
        orbit = only(o for o in cuts.eligible if any(p -> _placement_key(p) == key, o.placements))
        loss = first(l for l in cuts.losses if any(p -> _placement_key(l.loser) ==
                                                   _placement_key(p), orbit.placements))
        return (; ids, inserted, loss)
    end
    return (; ids, inserted, loss=nothing)
end

function _history(cat, w, supports, monitor)
    evidence = NamedTuple[]
    for ids in supports
        _poll!(monitor)
        issubset(ids, w.ids) || continue
        comparison = _parent_comparison(cat, w, ids, monitor)
        push!(evidence, comparison)
        isnothing(comparison.loss) || break
    end
    isempty(evidence) && error("no root contained in candidate")
    return evidence
end
