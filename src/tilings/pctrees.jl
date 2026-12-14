# Leaves are the dart labels 1:d. A C node has a cyclic reference order
# (either direction is legal). P nodes permit arbitrary branch permutations.
# Degree-three nodes are always recorded as C nodes.
struct _PCTree
    adj::Vector{Vector{Int}}
    fixed::BitVector
    d::Int
end

function _pc_root(tree, root)
    parent = zeros(Int, length(tree.adj))
    order = [root]
    for u in order, v in tree.adj[u]
        v == parent[u] && continue
        parent[v] = u
        push!(order, v)
    end
    return parent, order
end

function _pc_preserves_cycle(image, source, target)
    k = length(source)
    j = findfirst(==(image[source[1]]), target)
    isnothing(j) && return false
    step = target[mod1(j+1, k)] == image[source[2]] ? 1 : -1
    return all(i -> image[source[i]] == target[mod1(j + step*(i-1), k)], 1:k)
end

# Root both copies at corresponding leaves. Every vertex forces its parent's
# image, so one bottom-up pass suffices, including on trees with two centers.
function _tree_action(tree::_PCTree, perm::Vector{Int})
    d = tree.d
    length(perm) == d && isperm(perm) || return nothing
    parent, order = _pc_root(tree, 1)
    target, _ = _pc_root(tree, perm[1])
    image = zeros(Int, length(tree.adj))
    image[1:d] = perm
    for u in Iterators.reverse(order)
        u == 1 && break
        a, b = parent[u], target[image[u]]
        b != 0 && image[a] in (0, b) || return nothing
        image[a] = b
    end
    isperm(image) || return nothing
    for u in d+1:length(image)
        v = image[u]
        tree.fixed[u] == tree.fixed[v] || return nothing
        tree.fixed[u] || continue
        _pc_preserves_cycle(image, tree.adj[u], tree.adj[v]) || return nothing
    end
    return image
end

# Replace C nodes by wheels. Deleting a wheel leaves all its external branches
# connected through the other tree. They must attach to the same face, forcing
# the reference order up to reversal. Keep port IDs for later expansions.
function _display_side!(edges, tree, n, firstside)
    nodes = zeros(Int, length(tree.adj))
    ports = [Int[] for _ in tree.adj]
    incoming = fill((0, 0), length(nodes))  # parent, edge awaiting its other end
    queue = [tree.d + 1]
    for u in queue
        nodes[u] = n += 1
        fixed = tree.fixed[u]
        k = length(tree.adj[u])
        rim = n
        if fixed
            for i in 1:k
                push!(edges, (rim+i, rim+mod1(i+1, k)))
            end
            n += k
        end
        for (i, v) in enumerate(tree.adj[u])
            x = fixed ? rim+i : nodes[u]
            if v <= tree.d
                e = v
                edges[e] = firstside ? (x, 0) : (first(edges[e]), x)
            elseif v == first(incoming[u])
                e = last(incoming[u])
                edges[e] = (first(edges[e]), x)
            else
                push!(edges, (x, 0))
                e = length(edges)
                incoming[v] = (u, e)
                push!(queue, v)
            end
            if fixed
                push!(edges, (nodes[u], x))
                e = length(edges)
            end
            push!(ports[u], e)
        end
    end
    return n, nodes, ports
end

function _display_graph(a::_PCTree, b::_PCTree)
    @assert a.d == b.d >= 3
    edges = fill((0, 0), a.d)
    boundary, firstnodes, firstports = _display_side!(edges, a, 0, true)
    n, secondnodes, secondports = _display_side!(edges, b, boundary, false)
    return (; n, edges, firstnodes, secondnodes, firstports, secondports, boundary)
end

# Reuse one lookup array across skeletons. A large vertex label should not
# require an equally large workspace for each local embedding.
function _rigid_embedding(skeleton, index)
    vertices = Int[]
    edges = Tuple{Int,Int}[]
    for (u, v, _) in skeleton.edges
        for x in (u, v)
            if index[x] == 0
                push!(vertices, x)
                index[x] = length(vertices)
            end
        end
        push!(edges, (index[u], index[v]))
    end
    index[vertices] .= 0
    orders = _rigid_orders(length(vertices), edges)
    return (; vertices, edges, orders)
end

# A mixed rigid has a unique order of its cut edges up to reversal. Trace the
# boundary of its first side, turning immediately at each crossing. The two
# sides are connected, so all cut edges lie on this one boundary.
function _rigid_cut(skeleton, boundary, index)
    (; vertices, edges, orders) = _rigid_embedding(skeleton, index)
    isnothing(orders) && return nothing
    start = findfirst(e -> (e[1] <= boundary) != (e[2] <= boundary), skeleton.edges)
    isnothing(start) && return Int[]

    turn = Matrix{Int}(undef, 2, length(edges))
    for (v, order) in enumerate(orders), (i, e) in enumerate(order)
        turn[edges[e][1] == v ? 1 : 2, e] = order[mod1(i+1, length(order))]
    end
    e = start
    a, b = edges[e]
    u = vertices[a] <= boundary ? a : b
    cut = [last(skeleton.edges[e])]
    while true
        e = turn[edges[e][1] == u ? 1 : 2, e]
        e == start && return cut
        a, b = edges[e]
        v = a == u ? b : a
        if vertices[v] <= boundary
            u = v
        else
            push!(cut, last(skeleton.edges[e]))
        end
    end
end

# Pair the two ports of each real/virtual cut edge, then suppress S nodes.
# Each chain is walked once from either end, independent of its length.
function _pc_join!(adj, fixed, d, owner=fill((0, 0), maximum(maximum, adj)),
                   keep=findall(ids -> length(ids) != 2, adj))
    for (u, ids) in enumerate(adj), (j, e) in enumerate(ids)
        v, k = owner[e]
        if v == 0
            owner[e] = (u, j)
        else
            ids[j], adj[v][k] = v, u
            owner[e] = (0, 0)
        end
    end
    index = zeros(Int, length(adj))
    index[keep] = eachindex(keep)
    for u in keep, (i, v) in enumerate(adj[u])
        prev = u
        while index[v] == 0
            a, b = adj[v]
            prev, v = v, a == prev ? b : a
        end
        adj[u][i] = index[v]
    end
    return _PCTree(adj[keep], fixed[keep], d)
end

# Glue equal leaves to form a bond. Every embedding induces opposite leaf
# orders on the two sides, and any common order lets us glue two disks.
# Mixed skeletons form a subtree: a separation pair entirely on one side
# cannot split the connected opposite side. Thus each mixed virtual edge
# substitutes a contiguous block of the bond order. Independent SPQR choices
# give exactly the P permutations and C reversals of the intersection tree.
function _pc_intersection(a::_PCTree, b::_PCTree)
    graph = _display_graph(a, b)
    adj = [[i] for i in 1:a.d]
    fixed = falses(a.d)
    index = zeros(Int, graph.n)
    for s in _spqr(graph.n, graph.edges)
        if s.kind == :R
            ids = _rigid_cut(s, graph.boundary, index)
            isnothing(ids) && return nothing
        else
            ids = [e for (u, v, e) in s.edges if (u <= graph.boundary) != (v <= graph.boundary)]
        end
        isempty(ids) && continue
        push!(adj, ids)
        push!(fixed, s.kind == :R || length(ids) == 3)
    end
    return _pc_join!(adj, fixed, a.d)
end

function _invariant_tree(tree::_PCTree, perms::Vector{Vector{Int}})
    result = tree
    for p in perms
        length(p) == tree.d && isperm(p) || return nothing
        all(i -> p[i] == i, eachindex(p)) && continue
        isnothing(_tree_action(tree, p)) || continue
        image = collect(eachindex(tree.adj))
        image[1:tree.d] = p
        adj = similar(tree.adj)
        for u in eachindex(image)
            adj[image[u]] = image[tree.adj[u]]
        end
        result = _pc_intersection(result, _PCTree(adj, tree.fixed, tree.d))
        isnothing(result) && return nothing
    end
    return result
end
