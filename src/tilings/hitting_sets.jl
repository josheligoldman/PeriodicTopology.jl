# An append-only list of incompatibilities. A selection hits a conflict
# when at least one of its members is unavailable. Every frame owns a
# prefix of this shared list, even while its descendants append new edges.
mutable struct _Requirements
    n::Int
    edges::Vector{Vector{Int}}
    raw_sizes::Vector{Int}
    participation::Vector{Float64}
    frontier::Vector{Int}
    nodes::Int
    private_rejections::Int
end
_Requirements(n) = _Requirements(n, Vector{Int}[], Int[], zeros(n), Int[], 0, 0)

function _size_histogram(sizes)
    counts = Dict{Int,Int}()
    for i in sizes
        counts[i] = get(counts, i, 0) + 1
    end
    return counts
end

function _requirement_stats(r)
    sizes = length.(r.edges)
    k = length(BitSet(x for edge in r.edges for x in edge))
    return (; r.n, k, h=maximum(sizes; init=0), m=length(sizes), r.nodes,
            r.private_rejections, raw=_size_histogram(r.raw_sizes), learned=_size_histogram(sizes))
end

# Return the sole omission, or zero if the edge is shared or unhit.
function _private_member(edge, available)
    member = 0
    for x in edge
        available[x] && continue
        iszero(member) || return 0
        member = x
    end
    return member
end

# The latest omission owns edge j. Each of the depth older omissions
# must still own some earlier edge. Later witnesses do not count.
function _minimal_child!(seen, edges, available, j, depth, monitor)
    iszero(depth) && return true
    fill!(seen, false)
    for i in 1:j-1
        _poll!(monitor)
        x = _private_member(edges[i], available)
        if !iszero(x) && !seen[x]
            seen[x] = true
            depth -= 1
            iszero(depth) && return true
        end
    end
    return false
end

# Split on the earliest missed conflict. For the upper bound, every
# pairwise disjoint unhit conflict costs at least its lightest member.
function _unhit!(used, edges, sel, weights, i, monitor)
    fill!(used, false)
    j = 0
    upper = sel.weight
    for k in i+1:length(edges)
        _poll!(monitor)
        edge = edges[k]
        all(x -> sel.available[x], edge) || continue
        iszero(j) && (j = k)
        if !any(x -> used[x], edge)
            used[edge] .= true
            upper -= weights[first(edge)]  # sorted at insertion
        end
    end
    return j, upper
end

# classify borrows the mask and returns nothing for a settled or pending
# node, or (original size, minimal conflict) to partition further. The
# threshold includes ties. The frontier holds one upper bound per frame
# for the branches still to visit, including the active node on timeout.
function _traverse!(classify, r::_Requirements, cat, sel, capacity, threshold, monitor=nothing)
    scratch = falses(r.n)
    weights = cat.weights
    function visit(i, depth)
        _poll!(monitor)
        r.nodes += 1
        _count!(monitor, :nodes)
        if any(<(2), sel.coverage)
            _count!(monitor, :coverage_rejections)
            return
        end
        j, bound = _unhit!(scratch, r.edges, sel, weights, i, monitor)
        upper = min(bound, last(r.frontier))
        if upper < threshold()
            _count!(monitor, :bound_prunes)
            return
        end
        r.frontier[end] = upper
        if iszero(j)
            learned = classify(sel.available)
            isnothing(learned) && return
            raw, edge = learned
            !isempty(edge) && allunique(edge) && all(x -> sel.available[x], edge) ||
                error("invalid compatibility conflict")
            for x in edge
                r.participation[x] += 1 / length(edge)
            end
            sort!(edge; by=x -> (weights[x], -r.participation[x], x))
            push!(r.raw_sizes, raw)
            push!(r.edges, edge)
            j = length(r.edges)
        end
        # Freeze j. Later siblings will rescan all entries added after it.
        split = r.edges[j]
        for (t, x) in enumerate(split)
            child = min(upper, sel.weight - weights[x])
            child < threshold() && break  # nondecreasing omission cost
            r.frontier[end] = t == length(split) ? 0 : min(upper, sel.weight - weights[split[t+1]])
            push!(r.frontier, child)
            _omit!(sel, cat, x, true)
            if _minimal_child!(scratch, r.edges, sel.available, j, depth, monitor)
                visit(j, depth+1)
            else
                r.private_rejections += 1
            end
            _omit!(sel, cat, x, false)
            pop!(r.frontier)
        end
    end
    push!(r.frontier, min(capacity, sel.weight))
    visit(0, 0)
    pop!(r.frontier)
    return r
end
