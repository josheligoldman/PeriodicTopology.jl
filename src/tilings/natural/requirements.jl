# One list for a net (required face families), or one for a marked parent
# (required omissions). Only append. Each stack frame owns its prefix.
mutable struct _Requirements
    n::Int
    edges::Vector{Vector{Int}}
    raw_sizes::Vector{Int}
    nodes::Int
    private_rejections::Int
end
_Requirements(n) = _Requirements(n, Vector{Int}[], Int[], 0, 0)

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

# Return the sole hitter, or zero if the edge is shared or unhit.
function _private_member(edge, selected)
    member = 0
    for x in edge
        selected[x] || continue
        iszero(member) || return 0
        member = x
    end
    return member
end

# At prefix j the newly selected member already owns edge j. Every old
# member must still own some earlier edge. Later siblings may have appended
# edges, but those cannot justify this child.
function _minimal_child!(seen, edges, selected, j, depth, monitor)
    iszero(depth) && return true
    fill!(seen, false)
    for i in 1:j-1
        _poll!(monitor)
        x = _private_member(edges[i], selected)
        if !iszero(x) && !seen[x]
            seen[x] = true
            depth -= 1
            iszero(depth) && return true
        end
    end
    return false
end

# classify borrows the current mask. Return nothing to finish this node or
# (original size, shrunk requirement) to continue. An empty edge stops all
# siblings. The earliest missed index j remains fixed for this entire split.
function _traverse!(classify, r::_Requirements, monitor=nothing; close=Returns(false))
    selected = falses(r.n)
    seen = similar(selected)
    function visit(i, depth)
        _poll!(monitor)
        r.nodes += 1
        close(selected) && return false
        j = i+1
        while j <= length(r.edges) && any(x -> selected[x], r.edges[j])
            _poll!(monitor)
            j += 1
        end
        if j > length(r.edges)
            learned = classify(selected)
            isnothing(learned) && return false
            raw, edge = learned
            allunique(edge) && !any(x -> selected[x], edge) || error("invalid requirement")
            push!(r.raw_sizes, raw)
            push!(r.edges, edge)
        end
        isempty(r.edges[j]) && return true
        for x in r.edges[j]
            selected[x] = true
            if _minimal_child!(seen, r.edges, selected, j, depth, monitor)
                visit(j, depth+1) && return true
            else
                r.private_rejections += 1
            end
            selected[x] = false
        end
        return false
    end
    visit(0, 0)
    return r
end
