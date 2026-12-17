# A primary support fixes T, but two orders of the same faces can have
# different neighbors at a window. Rank distinct marked boundaries globally.
const _BoundaryKey = Vector{Vector{Tuple{Int,_Offset}}}
const _Exact = Rational{BigInt}

mutable struct _Ranking
    n_primary::Int
    μ::Union{Nothing,_Exact}
    finalists::Vector{NamedTuple}
    ν::Union{Nothing,_Exact}
    winners::Vector{NamedTuple}
end
_Ranking() = _Ranking(0, nothing, NamedTuple[], nothing, NamedTuple[])

function _keep_minimum!(entries, best, value, w)
    if isnothing(best) || value < best
        empty!(entries)
        best = value
    end
    value == best && push!(entries, w)
    return best
end

function _each_realization(visit, ctx, w)
    cat, m = ctx.cat, ctx.monitor
    state = _state(ctx, _mask(cat, w.ids), w.faces, w.actions)
    isnothing(state) && error("lost the rotation witness of a verified support")
    # Different supports necessarily have different global face IDs.
    seen = Set{_BoundaryKey}()
    _each_rotation(state, m) do succ, links
        if succ == w.successor
            order = w
        else
            cells = _cells(w.faces, w.actions, succ, links, m)
            # Validity is independent of the order on this support. A
            # discrepancy would invalidate the traversal, not just one key.
            isnothing(cells) && error("structural failure on a verified support")
            order = merge(w, cells)
        end
        key = _boundary_key(order, m)
        if key ∉ seen
            push!(seen, key)
            visit(order, key)
        end
        return false
    end
    isempty(seen) && error("no realizations on a verified support")
end

function _rank!(ranking, ctx)
    m = ctx.monitor
    tiling_stage!(m, :factorization)
    model = _resistance_model(ctx.cat.universe.net, m)
    tiling_stage!(m, :realizations)
    for support in ctx.winners
        _each_realization(ctx, support) do w, key
            μ = _during(m, :mean) do
                _mean_resistance(model, w, m)
            end
            ranking.n_primary += 1
            ranking.μ = _keep_minimum!(ranking.finalists, ranking.μ, μ, w)
            _trace!(m, (; event=:mean, key, μ))
        end
    end
    # Even a sole finalist gets its variance for the reported exact tuple.
    tiling_stage!(m, :variance)
    for w in ranking.finalists
        (; μ, ν) = _resistance_scores(model, w, m)
        μ == ranking.μ || error("inconsistent interface mean")
        if !isnothing(m) && !isnothing(m.trace)
            _trace!(m, (; event=:variance, key=_boundary_key(w, m), ν))
        end
        ranking.ν = _keep_minimum!(ranking.winners, ranking.ν, ν, w)
    end
    # This order only chooses the first representative. All exact ties survive.
    if length(ranking.winners) > 1
        keys = [_boundary_key(w, m) for w in ranking.winners]
        ranking.winners = ranking.winners[sortperm(keys)]
    end
    return ranking
end
