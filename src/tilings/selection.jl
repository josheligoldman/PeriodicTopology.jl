# Ordinary validity is a property of the support. Keep a verified witness
# for every support with maximum face count. Ranking all of their marked
# realizations, including further orders of the same faces, comes later.
mutable struct _PrimarySearch
    cat::_Catalogue
    limit::Union{Nothing,Integer}
    monitor::Union{Nothing,TilingMonitor}
    requirements::_Requirements
    compatible::Dict{BitVector,Bool}
    states::Dict{BitVector,Any}
    best::Int
    pending::Int
    winners::Vector{NamedTuple}
end

function _PrimarySearch(cat, limit, monitor)
    return _PrimarySearch(cat, limit, monitor, _Requirements(length(cat.orbits)),
                          Dict(), Dict(), 0, 0, NamedTuple[])
end

# Only failures of guarded signed compatibility can be learned. In
# particular coverage and rank can close subtrees but cannot shrink an edge.
function _local_conflict!(ctx::_PrimarySearch, support)
    members = _during(ctx.monitor, :conflicts) do
        _shrink(mask -> !_compatible(ctx, mask), support, ctx.monitor)
    end
    _count!(ctx.monitor, :local_conflicts)
    original = count(support)
    _trace!(ctx.monitor, (; event=:learn, kind=:local, original, members))
    return original, members
end

function _select!(ctx::_PrimarySearch)
    cat = ctx.cat
    net = cat.universe.net
    q = length(net.edges) - length(net.out) + 1
    sel = _Selection(cat)
    threshold() = max(q, ctx.best)
    try
        _traverse!(ctx.requirements, cat, sel, 3(q - 1), threshold, ctx.monitor) do available
            w = _direct(ctx, available)
            w === :invalid && return nothing
            if w === :unknown
                ctx.pending = max(ctx.pending, sel.weight)
                return nothing
            end
            w isa NamedTuple || return w  # new incompatibility
            if sel.weight > ctx.best
                empty!(ctx.winners)
                ctx.best = sel.weight
            end
            push!(ctx.winners, w)
            return nothing
        end
    finally
        # On interruption this includes unexplored siblings. A completed
        # traversal has an empty frontier, leaving only open torus proofs.
        ctx.pending = max(ctx.pending, maximum(ctx.requirements.frontier; init=0))
    end
    return ctx
end
