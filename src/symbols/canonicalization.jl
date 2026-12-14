# WebGavrog prioritizes low colors, using stacks for the first two
# (walk around the face) and queues for the last two.
function _next_chamber_edge!(pending, heads, seen)
    for i in 1:4
        queue = pending[i]
        while heads[i] <= length(queue)
            if i <= 2
                d = pop!(queue)
            else
                d = queue[heads[i]]
                heads[i] += 1
            end
            seen[d, i] || return d, i
        end
    end
    return 0, 0
end

# Take the lexicographically least rooted traversal. Each record contains
# the color, source and destination numbers, followed on first discovery by
# the branching orders v = m/r. Padding revisits with zeros preserves the
# ordering because equal traversal prefixes discover identical numbers.
function _canonical_chamber_labels(s, v)
    n = size(s, 1)
    labels = zeros(Int, n)
    best_labels = similar(labels)
    best = NTuple{6,Int}[]
    seen = falses(size(s))
    pending = ntuple(_ -> Int[], 4)
    heads = ones(Int, 4)

    for root in 1:n
        fill!(labels, 0)
        fill!(seen, false)
        foreach(empty!, pending)
        fill!(heads, 1)
        d, i = root, 0  # A synthetic first step discovers the root.
        k = discovered = 0
        while d != 0
            e = i == 0 ? root : s[d, i]
            if i != 0
                seen[d, i] = seen[e, i] = true
            end
            if iszero(labels[e])
                discovered += 1
                labels[e] = discovered
                branching = (v[e, 1], v[e, 2], v[e, 3])
            else
                branching = (0, 0, 0)
            end

            # A larger prefix loses immediately. For a smaller prefix
            # retain the common part and replace the rest as we go.
            step = (i, labels[d], labels[e], branching...)
            k += 1
            if k <= length(best)
                step > best[k] && break
                step < best[k] && resize!(best, k-1)
            end
            k > length(best) && push!(best, step)
            for queue in pending
                push!(queue, e)
            end
            d, i = _next_chamber_edge!(pending, heads, seen)
        end
        iszero(d) && copyto!(best_labels, labels)
    end
    return best_labels
end

function _canonical_symbol(ds::DressSymbol)
    length(ds) == 1 && return ds
    (; s, m) = ds
    labels = _canonical_chamber_labels(s, m .÷ _chamber_periods(s))
    order = invperm(labels)
    return DressSymbol(labels[s[order, :]], m[order, :])
end
