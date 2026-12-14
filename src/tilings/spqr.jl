# Static, Q-free SPQR trees. The path search below follows the corrected
# Hopcroft–Tarjan algorithm of Gutwenger & Mutzel, GD 2000, §§4–5.
# A real edge occurs once. A virtual edge occurs in exactly two skeletons,
# with the same ID and poles in each.
struct _Skeleton
    kind::Symbol
    edges::Vector{NTuple{3,Int}}
end

const _SplitPart = Tuple{Symbol,Vector{Int}}

# Bundle parallel edges before DFS. Group by one endpoint, then bucket by
# the other, touching only the buckets in use at each step.
function _bundle_bonds!(parts, ends, n)
    rows = [Int[] for _ in 1:n]
    buckets = [Int[] for _ in 1:n]
    for (e, (a, b)) in pairs(ends)
        push!(rows[min(a, b)], e)
    end
    adj = [Int[] for _ in 1:n]
    for (a, row) in pairs(rows)
        for e in row
            push!(buckets[max(ends[e]...)], e)
        end
        for e in row
            b = max(ends[e]...)
            group = buckets[b]
            isempty(group) && continue
            if length(group) > 1
                push!(ends, (a, b))
                e = length(ends)
                push!(parts, (:P, push!(group, e)))
                buckets[b] = Int[]
            else
                empty!(group)
            end
            push!(adj[a], e)
            push!(adj[b], e)
        end
    end
    return adj
end

# The two smallest distinct ancestor numbers reachable by descending any
# number of tree edges and taking one back edge. Missing values default to
# the vertex's own number.
function _low_pair((a, b), x)
    return x < a ? (x, a) : a < x < b ? (a, x) : (a, b)
end

function _palm_order(ends, adj)
    n = length(adj)
    rank = zeros(Int, n)
    parent = zeros(Int, n)
    size = ones(Int, n)
    low = fill((0, 0), n)
    cursor = ones(Int, n)
    stack = [1]
    rank[1] = next = 1
    low[1] = (1, 1)
    while !isempty(stack)
        v = last(stack)
        if cursor[v] > length(adj[v])
            pop!(stack)
            u = parent[v]
            if u != 0
                size[u] += size[v]
                low[u] = _low_pair(_low_pair(low[u], low[v][1]), low[v][2])
            end
            continue
        end
        e = adj[v][cursor[v]]
        cursor[v] += 1
        a, b = ends[e]
        w = v == a ? b : a
        if rank[w] == 0
            parent[w] = v
            rank[w] = next += 1
            low[w] = (next, next)
            push!(stack, w)
        elseif w != parent[v]
            low[v] = _low_pair(low[v], rank[w])
        end
    end
    next == n || throw(ArgumentError("disconnected SPQR input"))

    # Sort tree arcs by first lowpoint, with back edges to that lowpoint
    # between the two classes distinguished by the second lowpoint.
    buckets = [Int[] for _ in 1:3n+2]
    for v in 1:n, e in adj[v]
        a, b = ends[e]
        w = v == a ? b : a
        if parent[w] == v
            x, y = low[w]
            key = 3x + (y < rank[v] ? 0 : 2)
        elseif w != parent[v] && rank[w] < rank[v]
            key = 3rank[w] + 1
        else
            continue
        end
        ends[e] = (v, w)
        push!(buckets[key], e)
    end
    foreach(empty!, adj)
    for bucket in buckets, e in bucket
        push!(adj[ends[e][1]], e)
    end

    # Give the first child the highest interval. Every subtree is still
    # contiguous and its root is the lowest-numbered vertex in it.
    order = invperm(rank)
    num = zeros(Int, n)
    num[1] = 1
    for v in order
        upper = num[v] + size[v]
        for e in adj[v]
            _, w = ends[e]
            if parent[w] == v
                upper -= size[w]
                num[w] = upper
            end
        end
    end
    labels = invperm(num)
    for row in adj, e in row
        v, w = ends[e]
        ends[e] = (num[v], num[w])
    end
    lows = [(num[order[low[v][1]]], num[order[low[v][2]]]) for v in labels]
    return (; labels, adj=adj[labels], low=lows, size=size[labels])
end

# The reduced palm tree changes under splitting. Keep its degree and
# incoming tree edge at each vertex. The edge stack holds active arcs of
# completed subtrees. A triple (h,a,b) records a candidate separator a,b
# whose split component is contained in the DFS interval a:h.
struct _SplitSearch
    ends::Vector{Tuple{Int,Int}}
    parts::Vector{_SplitPart}
    degree::Vector{Int}
    tree::Vector{Int}
    stack::Vector{Int}
    triples::Vector{NTuple{3,Int}}
    high::Vector{Vector{Int}}
    slot::Vector{Int}
    live::BitVector
end

function _SplitSearch(ends, parts, palm)
    n = length(palm.adj)
    degree = zeros(Int, n)
    tree = zeros(Int, n)
    high = [Int[] for _ in 1:n]
    for (v, row) in pairs(palm.adj), e in row
        _, w = ends[e]
        degree[v] += 1
        degree[w] += 1
        if v < w
            tree[w] = e
            # Reserve a place for the virtual back edge v → low₁(w)
            # that may replace this subtree. While it is pending, a real
            # back edge from the subtree reaches at least as high.
            a, b = palm.low[w]
            a < v <= b && push!(high[a], e)
        else
            push!(high[w], e)
        end
    end
    return _SplitSearch(ends, parts, degree, tree, Int[], [(0, 0, 0)],
                        high, collect(eachindex(ends)), trues(length(ends)))
end

# Back edges to v are in increasing order of their source vertex. Each
# deleted edge or unused reservation is discarded at most once.
function _highpoint(s, v)
    list = s.high[v]
    while !isempty(list) && !s.live[last(list)]
        pop!(list)
    end
    return isempty(list) ? 0 : s.ends[last(list)][1]
end

function _split_off!(s, kind, part, a, b)
    for e in part
        x, y = s.ends[e]
        s.degree[x] -= 1
        s.degree[y] -= 1
        x > y && s.slot[e] != 0 && (s.live[s.slot[e]] = false)
    end
    s.degree[a] += 1
    s.degree[b] += 1
    push!(s.ends, (a, b))
    push!(s.slot, 0)
    id = length(s.ends)
    push!(s.parts, (kind, push!(part, id)))
    return id
end

function _starts_path!(s, h, a, b)
    while last(s.triples)[2] > a
        upper, _, b = pop!(s.triples)
        h = max(h, upper)
    end
    push!(s.triples, (h, a, b))
end

function _parallel_top(s, a, b)
    return !isempty(s.stack) && s.ends[last(s.stack)] == (a, b)
end

# Split a type-2 pair whose lower pole is v. Replacing the interval by
# one tree edge can expose another such pair at the very same vertex.
function _split_descendants!(s, v, w)
    while v != 1
        h, a, b = last(s.triples)
        if a == v && s.ends[s.tree[b]][1] == v
            pop!(s.triples)
            continue
        end
        parallel = 0
        if s.degree[w] == 2 && s.ends[s.stack[end-1]][2] > w
            b = s.ends[s.stack[end-1]][2]
            part = [pop!(s.stack), pop!(s.stack)]
            _parallel_top(s, b, v) && (parallel = pop!(s.stack))
        elseif a == v
            pop!(s.triples)
            part = Int[]
            while !isempty(s.stack)
                x, y = s.ends[last(s.stack)]
                v <= x <= h && v <= y <= h || break
                e = pop!(s.stack)
                if (x, y) == (b, v)
                    parallel = e
                else
                    push!(part, e)
                end
            end
        else
            break
        end
        e = _split_off!(s, length(part) == 2 ? :S : :R, part, v, b)
        if parallel != 0
            e = _split_off!(s, :P, [e, parallel], v, b)
        end
        push!(s.stack, e)
        s.tree[b] = e
        w = b
    end
end

# A type-1 pair consists of v and the sole proper ancestor reachable
# from w's subtree by a back edge. Collapse it into a new back edge, or
# into a replacement of the entering tree arc if that ancestor is parent(v).
function _split_ancestor!(s, palm, v, w, original, more)
    a, b = palm.low[w]
    s.live[original] = false
    a < v <= b || return
    parent = s.ends[s.tree[v]][1]
    parent != 1 || more || return
    part = Int[]
    stop = w + palm.size[w]
    while !isempty(s.stack)
        x, y = s.ends[last(s.stack)]
        w <= x < stop || w <= y < stop || break
        push!(part, pop!(s.stack))
    end
    e = _split_off!(s, length(part) == 2 ? :S : :R, part, v, a)
    if _parallel_top(s, v, a)
        e = _split_off!(s, :P, [e, pop!(s.stack)], v, a)
    end
    if a == parent
        s.tree[v] = _split_off!(s, :P, [e, s.tree[v]], a, v)
    else
        push!(s.stack, e)
        s.slot[e] = original
        s.live[original] = true
    end
end

function _split_paths!(s, palm)
    cursor = ones(Int, length(palm.adj))
    path = [1]
    while !isempty(path)
        v = last(path)
        row = palm.adj[v]
        if cursor[v] <= length(row)
            e = row[cursor[v]]
            _, w = s.ends[e]
            start = cursor[v] > 1 || v == 1
            cursor[v] += 1
            if v < w
                if start
                    _starts_path!(s, w + palm.size[w] - 1, palm.low[w][1], v)
                    push!(s.triples, (0, 0, 0))
                end
                push!(path, w)
            else
                start && _starts_path!(s, v, w, v)
                push!(s.stack, e)
            end
            continue
        end

        w = pop!(path)
        isempty(path) && break
        v = last(path)
        i = cursor[v] - 1
        push!(s.stack, s.tree[w])
        _split_descendants!(s, v, w)
        _split_ancestor!(s, palm, v, w, palm.adj[v][i], i < length(palm.adj[v]))
        if i > 1 || v == 1
            while pop!(s.triples)[1] != 0 end
        end
        high = _highpoint(s, v)
        while true
            h, a, b = last(s.triples)
            h == 0 || a == v || b == v || high <= h || (pop!(s.triples); continue)
            break
        end
    end
    push!(s.parts, (length(s.stack) == 3 ? :S : :R, s.stack))
end

# Coalesce adjacent polygons and adjacent bonds. The split parts are
# emitted in child-before-parent order, so one backwards pass suffices.
function _merge_skeletons(parts, ends, m)
    owner = zeros(Int, length(ends))
    keep = trues(length(ends))
    dest = zeros(Int, length(parts))
    result = _Skeleton[]
    for i in reverse(eachindex(parts))
        kind, ids = parts[i]
        parent = owner[last(ids)]
        if kind != :R && parent != 0 && parts[parent][1] == kind
            dest[i] = dest[parent]
            keep[last(ids)] = false
        else
            push!(result, _Skeleton(kind, NTuple{3,Int}[]))
            dest[i] = length(result)
        end
        for e in ids
            owner[e] = i
        end
    end
    id = m
    for e in m+1:length(ends)
        if keep[e]
            id += 1
            owner[e] = id
        end
    end
    for (i, (_, ids)) in pairs(parts)
        for e in ids
            keep[e] || continue
            push!(result[dest[i]].edges, (ends[e]..., e <= m ? e : owner[e]))
        end
    end
    return result
end

"""Normalized SPQR skeletons of a loopless biconnected multigraph on 1:n."""
function _spqr(n::Int, edges::Vector{Tuple{Int,Int}})
    m = length(edges)
    if n == 2
        return [_Skeleton(m == 2 ? :S : :P, [(u, v, e) for (e, (u, v)) in pairs(edges)])]
    end
    parts = _SplitPart[]
    ends = copy(edges)
    adj = _bundle_bonds!(parts, ends, n)
    palm = _palm_order(ends, adj)
    _split_paths!(_SplitSearch(ends, parts, palm), palm)
    copyto!(ends, edges)
    for e in m+1:length(ends)
        x, y = ends[e]
        ends[e] = (palm.labels[x], palm.labels[y])
    end
    return _merge_skeletons(parts, ends, m)
end
