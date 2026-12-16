# Synchronizing opposite edge ends still requires the identity action.
# In the primitive faithful action it is the only operation with A = I.
_ordinary_actions(actions) = [only(a for a in actions if a.symmetry.basis == I)]

function _local_strength(lengths)
    largest = copies = 0
    for n in lengths
        if n > largest
            largest, copies = n, 1
        elseif n == largest
            copies += 1
        end
    end
    return copies >= 2
end

function _locally_strong(faces, lift)
    return all(tile -> _local_strength(length(faces.words[abs(s)]) for s in tile), lift.tiles)
end

# Shared boundary keys and replay use the flattened incidence data.
_flat(w) = (; w.faces, w.ids, w.actions, w.geometry...)
_marked_key(w, monitor) = _boundary_key(_flat(w), monitor)

# The ordinary witness establishes the group once per support. Its rotations
# need not be proper, nor need they extend to those of any other support.
function _proper_orders(visit, root, monitor)
    state = _rotation_state(root.faces, root.actions, monitor)
    isnothing(state) && return (; proper=0, strong=0)
    seen = Set{Vector{Vector{Tuple{Int,_Offset}}}}()
    strong = 0
    _each_rotation(state, monitor) do succ, links
        geometry = _cells(root.faces, root.actions, succ, links, monitor)
        isnothing(geometry) && error("basic support lost validity under a proper order")
        w = merge(root, (; geometry))
        key = _marked_key(w, monitor)
        key in seen && return false
        push!(seen, key)
        if _locally_strong(w.faces, geometry.lift)
            strong += 1
            visit(w)
        end
        return false
    end
    return (; proper=length(seen), strong)
end
