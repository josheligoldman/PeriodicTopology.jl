# A projected embedding tree keeps the independent choices in the SPQR
# decomposition. At a C node the signed reference is a rigid flip. At a
# P node it is a bond order, read in opposite directions at its two poles.
# In either case the labels are positions in tree.adj[node].
struct _Projection
    tree::_PCTree
    refs::Vector{Int}
end

# A replaced bond retains its definition for replay in reverse ID order.
struct _EmbeddingChoices
    flips::Vector{Vector{Int}}
    degrees::Vector{Int}
    replacements::Vector{Union{Nothing,_Projection}}
    waiting::Vector{Vector{Int}}
    queue::Vector{Int}
    queued::BitVector
end

_EmbeddingChoices() = _EmbeddingChoices(Vector{Int}[], Int[], Union{Nothing,_Projection}[],
                                        Vector{Int}[], Int[], BitVector())

function _new_flip!(s)
    push!(s.flips, Int[])
    return length(s.flips)
end

function _new_bond!(s, degree)
    push!(s.degrees, degree)
    push!(s.replacements, nothing)
    push!(s.waiting, Int[])
    return length(s.degrees)
end

function _align!(s, a, b)
    a == -b && return false
    if a != b
        push!(s.flips[abs(a)], sign(a)*b)
        push!(s.flips[abs(b)], sign(b)*a)
    end
    return true
end

# The signs are relative to the first flip in each connected component.
# Taking all roots positive gives a first witness; changing one root changes
# precisely the signs in its component.
function _flip_components(s, monitor)
    value = zeros(Int, length(s.flips))
    components = Vector{Int}[]
    for root in eachindex(value)
        iszero(value[root]) || continue
        value[root] = 1
        queue = [root]
        push!(components, queue)
        for v in queue, w in s.flips[v]
            _poll!(monitor)
            expected = value[v]*sign(w)
            if iszero(value[abs(w)])
                value[abs(w)] = expected
                push!(queue, abs(w))
            elseif value[abs(w)] != expected
                return nothing
            end
        end
    end
    return value, components
end

# ports[v] lists the real edge IDs in dart-label order. Empty lists skip
# auxiliary vertices. Virtual edge IDs pair up independently at each pole.
function _project!(s, edges, ports)
    n = length(ports)
    parts = _spqr(n, edges)
    adj = [[[e] for e in ids] for ids in ports]
    refs = [zeros(Int, length(ids)) for ids in ports]
    fixed = [falses(length(ids)) for ids in ports]
    function allocate(v, ids, var, isfixed)
        length(ports[v]) >= 3 || return
        push!(adj[v], ids)
        push!(refs[v], var)
        push!(fixed[v], isfixed)
    end

    index = zeros(Int, n)
    for part in parts
        if part.kind == :R
            rigid = _rigid_embedding(part, index)
            isnothing(rigid.orders) && return nothing
            flip = _new_flip!(s)
            for (v, order) in zip(rigid.vertices, rigid.orders)
                allocate(v, [part.edges[i][3] for i in order], flip, true)
            end
        elseif part.kind == :P
            u, v, _ = first(part.edges)
            ids = last.(part.edges)
            ternary = length(ids) == 3
            var = ternary ? _new_flip!(s) : _new_bond!(s, length(ids))
            allocate(u, ids, var, ternary)
            allocate(v, copy(ids), -var, ternary)
        else
            # An S allocation is a degree-two continuation.
            for (u, v, e) in part.edges, x in (u, v)
                length(ports[x]) >= 3 || continue
                if index[x] == 0
                    allocate(x, [e], 0, false)
                    index[x] = e
                else
                    push!(last(adj[x]), e)
                    index[x] = 0
                end
            end
        end
    end

    owner = fill((0, 0), length(edges)+length(parts))
    trees = Vector{_Projection}(undef, n)
    for v in eachindex(ports)
        d = length(ports[v])
        d >= 3 || continue
        keep = findall(ids -> length(ids) != 2, adj[v])
        tree = _pc_join!(adj[v], fixed[v], d, owner, keep)
        trees[v] = _Projection(tree, refs[v][keep])
    end
    return trees
end

# Walk the tree in the chosen local orders, starting at leaf 1.
function _read_order(projection, flips, orders)
    t = projection.tree
    leaves = [1]
    stack = [(1, only(t.adj[1]))]
    while !isempty(stack)
        parent, u = pop!(stack)
        if u <= t.d
            push!(leaves, u)
            continue
        end
        branch = t.adj[u]
        var = projection.refs[u]
        direction = sign(var)
        if t.fixed[u]
            direction *= flips[abs(var)]
            indices = eachindex(branch)
        else
            indices = orders[abs(var)]
        end
        i = findfirst(j -> branch[j] == parent, indices)
        for step in length(branch)-1:-1:1
            k = indices[mod1(i + direction*step, length(branch))]
            push!(stack, (u, branch[k]))
        end
    end
    return leaves
end
