# Left-right embedding, after U. Brandes, "The Left-Right Planarity Test",
# §6. Edges retain their input indices throughout. Zero denotes a missing
# edge. Explicit DFS stacks also handle long, thin skeletons.
function _lr_orientation(n, edges)
    m = length(edges)
    incident = [Int[] for _ in 1:n]
    for (e, (u, v)) in enumerate(edges)
        push!(incident[u], e)
        push!(incident[v], e)
    end
    src, dst = zeros(Int, m), zeros(Int, m)
    height, parent = zeros(Int, n), zeros(Int, n)
    height[1] = 1
    pending = [(1, e) for e in Iterators.reverse(incident[1])]
    preorder = Int[]
    while !isempty(pending)
        v, e = pop!(pending)
        iszero(src[e]) || continue
        a, b = edges[e]
        w = v == a ? b : a
        src[e], dst[e] = v, w
        push!(preorder, e)
        iszero(height[w]) || continue
        parent[w], height[w] = e, height[v] + 1
        for f in Iterators.reverse(incident[w])
            push!(pending, (w, f))
        end
    end
    all(>(0), height) || throw(ArgumentError("disconnected planar skeleton"))

    # The two lowest distinct reachable ancestors determine nesting.
    # A second return point breaks ties with the same lowest ancestor.
    second = height[src]
    low = min.(second, height[dst])
    nesting = similar(low)
    for e in Iterators.reverse(preorder)
        v = src[e]
        nesting[e] = 2low[e] + (second[e] < height[v])
        p = parent[v]
        iszero(p) && continue
        if low[e] < low[p]
            second[p] = min(low[p], second[e])
            low[p] = low[e]
        elseif low[e] > low[p]
            second[p] = min(second[p], low[e])
        else
            second[p] = min(second[p], second[e])
        end
    end
    return (; src, dst, parent, height, low, nesting)
end

# Stable bucket ordering by integer nesting depth. Keep the edge-entry
# and tree-edge-exit events of the resulting traversal in a single list.
function _lr_traversal(tree, depth)
    n = length(tree.parent)
    heads, links = zeros(Int, 4n + 1), similar(depth)
    for e in reverse(eachindex(depth))
        bucket = depth[e] + 2n + 1
        links[e], heads[bucket] = heads[bucket], e
    end
    out = [Int[] for _ in 1:n]
    for head in heads
        e = head
        while !iszero(e)
            push!(out[tree.src[e]], e)
            e = links[e]
        end
    end
    events = Int[]
    pending = reverse(out[1])
    while !isempty(pending)
        e = pop!(pending)
        push!(events, e)
        e < 0 && continue
        w = tree.dst[e]
        if tree.parent[w] == e
            push!(pending, -e)
            append!(pending, Iterators.reverse(out[w]))
        end
    end
    return out, events
end

# Back edges forced to the same side form a chain from high to low via
# ref. A stack entry pairs two chains which must lie on opposite sides.
struct _LRInterval
    low::Int
    high::Int
end
const _LR_EMPTY = _LRInterval(0, 0)

function _lr_join!(ref, top, bottom)
    iszero(top.low) && return bottom
    iszero(bottom.low) && return top
    ref[top.low] = bottom.high
    return _LRInterval(bottom.low, top.high)
end

function _lr_merge!(stack, ref, low, bottom, e, parent, anchor)
    left = right = _LR_EMPTY
    # All new return edges above the parent's lowpoint must agree.
    # At the lowpoint itself we can align them with its first return.
    while length(stack) > bottom
        a, b = pop!(stack)
        iszero(a.low) || iszero(b.low) || return false
        chain = iszero(a.low) ? b : a
        if low[chain.low] > low[parent]
            right = _lr_join!(ref, right, chain)
        else
            ref[chain.low] = anchor
        end
    end
    # Older return edges reaching above this edge's lowpoint must be
    # opposite. A split across both chains witnesses a contradiction.
    conflicts(c) = !iszero(c.high) && low[c.high] > low[e]
    while !isempty(stack)
        a, b = last(stack)
        if conflicts(b)
            a, b = b, a
        end
        conflicts(a) || break
        conflicts(b) && return false
        pop!(stack)
        left = _lr_join!(ref, left, a)
        right = _lr_join!(ref, right, b)
    end
    if !iszero(left.low) || !iszero(right.low)
        push!(stack, (left, right))
    end
    return true
end

function _lr_trim!(tree, stack, ref, side, e)
    u = tree.src[e]
    low, height = tree.low, tree.height[u]
    lowest(c) = iszero(c.low) ? typemax(Int) : low[c.low]
    # Returns ending at u are finished. At most one pair straddles u.
    while !isempty(stack)
        left, right = last(stack)
        min(lowest(left), lowest(right)) == height || break
        pop!(stack)
        iszero(left.low) || (side[left.low] = -1)
    end
    isempty(stack) && return
    function trim(c, other)
        high = c.high
        while !iszero(high) && tree.dst[high] == u
            high = ref[high]
        end
        !iszero(high) && return _LRInterval(c.low, high)
        if !iszero(c.low)
            ref[c.low], side[c.low] = other.low, -1
        end
        return _LR_EMPTY
    end
    a, b = last(stack)
    left, right = trim(a, b), trim(b, a)
    stack[end] = (left, right)
    if low[e] < height
        # A tree edge inherits the side of its highest remaining return.
        l, r = left.high, right.high
        ref[e] = iszero(r) || (!iszero(l) && low[l] > low[r]) ? l : r
    end
end

function _lr_sides(tree)
    out, events = _lr_traversal(tree, tree.nesting)
    stack = Tuple{_LRInterval,_LRInterval}[]
    m = length(tree.src)
    side, ref = ones(Int, m), zeros(Int, m)
    anchor, bottom = zeros(Int, m), zeros(Int, m)
    for event in events
        e = abs(event)
        if event > 0
            bottom[e] = length(stack)
            tree.parent[tree.dst[e]] == e && continue
            anchor[e] = e
            push!(stack, (_LR_EMPTY, _LRInterval(e, e)))
        else
            _lr_trim!(tree, stack, ref, side, e)
        end
        v = tree.src[e]
        tree.low[e] < tree.height[v] || continue
        p = tree.parent[v]
        if e == first(out[v])
            anchor[p] = anchor[e]
        else
            _lr_merge!(stack, ref, tree.low, bottom[e], e, p, anchor[p]) || return nothing
        end
    end
    # Resolve relative sides, clearing each reference exactly once.
    path = Int[]
    for e in 1:m
        f = e
        while !iszero(ref[f])
            push!(path, f)
            f = ref[f]
        end
        while !isempty(path)
            i = pop!(path)
            side[i] *= side[ref[i]]
            ref[i] = 0
        end
    end
    return side
end

# Consistently oriented clockwise edge lists for a connected simple graph.
# On an R skeleton these orders are unique up to simultaneous reversal.
function _rigid_orders(n::Int, edges::Vector{Tuple{Int,Int}})
    m = length(edges)
    n > 2 && m > 3n - 6 && return nothing
    tree = _lr_orientation(n, edges)
    side = _lr_sides(tree)
    isnothing(side) && return nothing
    out, events = _lr_traversal(tree, side .* tree.nesting)

    # Incoming returns flank the current subtree edge in reverse encounter
    # order. Prepend to linked lists to avoid shifting any adjacency list.
    child = zeros(Int, n)
    before, after, links = zeros(Int, m), zeros(Int, m), zeros(Int, m)
    for e in events
        e < 0 && continue
        w = tree.dst[e]
        if tree.parent[w] == e
            child[tree.src[e]] = e
        else
            head = side[e] == 1 ? after : before
            f = child[w]
            links[e], head[f] = head[f], e
        end
    end
    orders = [Int[] for _ in 1:n]
    for v in 1:n
        order = orders[v]
        v == 1 || push!(order, tree.parent[v])
        for e in out[v]
            for head in (before[e], e, after[e])
                f = head
                while !iszero(f)
                    push!(order, f)
                    f == e && break
                    f = links[f]
                end
            end
        end
    end
    return orders
end
