# Dynamic SPQR projections. A bond is the only embedding choice of
# unbounded degree, and has just two poles. When we expand one pole, keep
# the new projection as a substitution at the other. Rigid orientations
# need only a parity equation, regardless of the size of the rigid.
_isstar(t) = length(t.adj) == t.d + 1
_free_star(t) = _isstar(t) && !last(t.fixed)
_internal(t) = t.d+1:length(t.adj)

function _watch!(s, v, p)
    s.queued[v] && return
    if _free_star(p.tree)
        push!(s.waiting[abs(last(p.refs))], v)
    else
        s.queued[v] = true
        push!(s.queue, v)
    end
end

function _substitute!(s, var, p)
    i = abs(var)
    @assert isnothing(s.replacements[i])
    s.replacements[i] = var > 0 ? p : _Projection(p.tree, -p.refs)
    for v in s.waiting[i]
        _watch!(s, v, p)
    end
    empty!(s.waiting[i])
end

# Splice any pending substitutions into a projection at the time it is
# consumed. Label internal edges afresh and pair their two ports once.
# Each deferred definition reaches at most one remaining pole.
function _expose(s, projection)
    t = projection.tree
    all(u -> t.fixed[u] || isnothing(s.replacements[abs(projection.refs[u])]),
        _internal(t)) && return projection
    d = t.d
    adj, fixed, refs = [[i] for i in 1:d], falses(d), zeros(Int, d)
    next = d
    stack = [(projection, collect(1:d), 1)]
    while !isempty(stack)
        p, leaves, direction = pop!(stack)
        tree = p.tree
        parent, traversal = _pc_root(tree, 1)
        incoming = zeros(Int, length(tree.adj))
        for u in traversal
            u <= tree.d && continue
            ids = Int[]
            for w in tree.adj[u]
                if w <= tree.d
                    push!(ids, leaves[w])
                elseif w == parent[u]
                    push!(ids, incoming[u])
                else
                    next += 1
                    incoming[w] = next
                    push!(ids, next)
                end
            end
            var = direction*p.refs[u]
            child = tree.fixed[u] ? nothing : s.replacements[abs(var)]
            if isnothing(child)
                push!(adj, ids)
                push!(refs, var)
                push!(fixed, tree.fixed[u])
            else
                push!(stack, (child, ids, sign(var)))
            end
        end
    end
    return _Projection(_pc_join!(adj, fixed, d), refs)
end

function _direction(a, b)
    p = eachindex(a)
    _transports_order(a, b, p, 1) && return 1
    _transports_order(a, b, p, -1) && return -1
    return 0
end

# A wheel hub always has a single C allocation. Express its orientation
# relative to the spoke order, up to the sign of the underlying rigid.
function _hub(p)
    @assert _isstar(p.tree) && last(p.tree.fixed)
    dir = _direction(last(p.tree.adj), 1:p.tree.d)
    @assert dir != 0
    return dir * last(p.refs)
end

# Reusing a projection simply exposes its internal choices. A free
# pole can also take a new tree directly, with fresh independent choices.
function _branch_star(t, u, ref)
    k = length(t.adj[u])
    adj = [[k+1] for _ in 1:k]
    push!(adj, collect(1:k))
    fixed = falses(k+1)
    fixed[end] = t.fixed[u]
    return _Projection(_PCTree(adj, fixed, k), [zeros(Int, k); ref])
end

# Attach a new embedding tree to a projected vertex by gluing its leaves
# to the current leaves. The two disk boundaries meet in opposite orders.
# All flips and bond orders on the old side remain shared with the outside.
function _expand!(s, old, tree)
    a = old.tree
    if a === tree
        return [_branch_star(tree, u, old.refs[u]) for u in _internal(tree)]
    elseif _free_star(a)
        refs = zeros(Int, length(tree.adj))
        for u in _internal(tree)
            refs[u] = tree.fixed[u] ? _new_flip!(s) : _new_bond!(s, length(tree.adj[u]))
        end
        replacement = _transport(_Projection(tree, refs), invperm(last(a.adj)), 1)
        _substitute!(s, last(old.refs), replacement)
        return [_branch_star(tree, u, refs[u]) for u in _internal(tree)]
    end
    graph = _display_graph(a, tree)
    ports = [Int[] for _ in 1:graph.n]
    for u in _internal(a)
        ports[graph.firstnodes[u]] = graph.firstports[u]
    end
    for u in _internal(tree)
        ports[graph.secondnodes[u]] = graph.secondports[u]
    end
    projections = _project!(s, graph.edges, ports)
    isnothing(projections) && return nothing
    for u in _internal(a)
        p = projections[graph.firstnodes[u]]
        if a.fixed[u]
            _align!(s, old.refs[u], _hub(p)) || return nothing
        else
            _substitute!(s, old.refs[u], p)
        end
    end
    return [_Projection(p.tree, -p.refs)
            for p in view(projections, graph.secondnodes[_internal(tree)])]
end

# Use root labels and orientation throughout each orbit. The member
# projections must then all agree, and only the root stabilizer remains.
struct _SyncOrbit
    members::Vector{_Projection}
    stabilizer::Vector{_SignedPermutation}
end

function _transport(p, image, direction)
    t = p.tree
    labels = collect(eachindex(t.adj))
    labels[1:t.d] = image
    adj = similar(t.adj)
    for u in eachindex(labels)
        adj[labels[u]] = labels[t.adj[u]]
    end
    return _Projection(_PCTree(adj, t.fixed, t.d), direction .* p.refs)
end

function _schedule!(s, orbits, orbit)
    push!(orbits, orbit)
    push!(s.queued, false)
    for p in orbit.members
        _watch!(s, length(orbits), p)
    end
end

# Every internal node of an invariant tree inherits the same finite group
# action. Its new labels are the positions of the incident branches.
function _induce!(s, orbits, tree, children, stabilizer)
    actions = [(_tree_action(tree, perm), ε) for (perm, ε) in stabilizer]
    seen = falses(length(tree.adj))
    index = zeros(Int, length(tree.adj))
    for u in _internal(tree)
        seen[u] && continue
        members = _Projection[]
        localgroup = _SignedPermutation[]
        for (action, ε) in actions
            isnothing(action) && error("invariant tree lost a stabilizer")
            v = action[u]
            seen[v] && v != u && continue
            for (i, w) in enumerate(tree.adj[v])
                index[w] = i
            end
            perm = index[action[tree.adj[u]]]
            v == u && push!(localgroup, (perm, ε))
            seen[v] && continue
            seen[v] = true
            inverse = invperm(perm)
            for branch in children
                push!(members, _transport(_expose(s, branch[v-tree.d]), inverse, ε))
            end
        end
        _schedule!(s, orbits, _SyncOrbit(members, localgroup))
    end
end

function _fixed_orbit!(s, members, stabilizer)
    root = first(members)
    order = last(root.tree.adj)
    for (perm, ε) in stabilizer
        _transports_order(order, order, perm, ε) || return false
    end
    for p in Iterators.drop(members, 1)
        dir = _direction(order, last(p.tree.adj))
        dir != 0 && _align!(s, last(root.refs), dir*last(p.refs)) || return false
    end
    return true
end

function _reduce!(s, orbits, orbit)
    members = [_expose(s, p) for p in orbit.members]
    if all(p -> _isstar(p.tree) && last(p.tree.fixed), members)
        return _fixed_orbit!(s, members, orbit.stabilizer)
    end
    i = findfirst(p -> !_free_star(p.tree), members)
    @assert !isnothing(i)
    tree = _invariant_tree(members[i].tree, first.(orbit.stabilizer))
    isnothing(tree) && return false
    @assert !_free_star(tree)
    children = Vector{_Projection}[]
    for member in members
        # An earlier member may have been the opposite pole of a bond.
        branch = _expand!(s, _expose(s, member), tree)
        isnothing(branch) && return false
        push!(children, branch)
    end
    _induce!(s, orbits, tree, children, orbit.stabilizer)
    return true
end

# The remaining projections are free stars. Their arbitrary branch
# variables can now be identified across the entire graph in one pass.
function _finish_orders(s, orbits, monitor=nothing)
    orientations = _flip_components(s, monitor)
    isnothing(orientations) && return nothing
    flips, groups = orientations
    live = findall(isnothing, s.replacements)
    index = zeros(Int, length(s.degrees))
    index[live] = eachindex(live)
    relations = _OrderRelation[]
    for (i, orbit) in enumerate(orbits)
        _poll!(monitor)
        s.queued[i] && continue
        root = _expose(s, first(orbit.members))
        @assert _free_star(root.tree)
        labels, var = last(root.tree.adj), last(root.refs)
        src = index[abs(var)]
        for p in Iterators.drop(orbit.members, 1)
            target = _expose(s, p)
            @assert _free_star(target.tree)
            v = last(target.refs)
            perm = invperm(last(target.tree.adj))[labels]
            push!(relations, _OrderRelation(src, index[abs(v)], perm, sign(var)*sign(v)))
        end
        inverse = invperm(labels)
        for (perm, ε) in orbit.stabilizer
            push!(relations, _OrderRelation(src, src, inverse[perm[labels]], ε))
        end
    end
    solved = _bond_components(s.degrees[live], relations, monitor)
    isnothing(solved) && return nothing
    first_orders, bonds = solved
    orders = Vector{Vector{Int}}(undef, length(s.degrees))
    orders[live] = first_orders
    for i in reverse(eachindex(orders))
        _poll!(monitor)
        p = s.replacements[i]
        isnothing(p) || (orders[i] = _read_order(p, flips, orders))
    end
    return (; flips, orders, groups, bonds, live, replacements=s.replacements)
end

function _synchronize!(s, orbits, monitor=nothing)
    for i in s.queue
        _poll!(monitor)
        _count!(monitor, :rotation_states)
        _reduce!(s, orbits, orbits[i]) || return nothing
    end
    return _finish_orders(s, orbits, monitor)
end
