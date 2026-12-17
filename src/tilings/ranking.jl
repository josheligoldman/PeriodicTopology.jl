# A primary support fixes T, but two orders of the same faces can have
# different neighbors at a window. Rank distinct marked boundaries globally.
const _BoundaryKey = Vector{Vector{Tuple{Int,_Offset}}}
const _Exact = Rational{BigInt}

Base.@kwdef mutable struct _Ranking
    n_primary::Int = 0
    μ::Union{Nothing,_Exact} = nothing
    finalists::Vector{NamedTuple} = NamedTuple[]
    ν::Union{Nothing,_Exact} = nothing
    winners::Vector{NamedTuple} = NamedTuple[]
    n_variance::Union{Nothing,Int} = nothing
    moment_order::Union{Nothing,Int} = nothing
    moment_coefficients::Union{Nothing,Vector{_Exact}} = nothing
end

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
        (; μ, ν, A) = _resistance_scores(model, w, m)
        μ == ranking.μ || error("inconsistent interface mean")
        if !isnothing(m) && !isnothing(m.trace)
            _trace!(m, (; event=:variance, key=_boundary_key(w, m), ν))
        end
        ranking.ν = _keep_minimum!(ranking.winners, ranking.ν, ν, (; w, A))
    end
    ranking.n_variance = length(ranking.winners)
    isone(ranking.n_variance) && return ranking

    # Each matrix already sums over every physical face of the primitive cell.
    tiling_stage!(m, :moments)
    coefficients = map(ranking.winners) do candidate
        c = _moment_coefficients!(candidate.A, m)
        if !isnothing(m) && !isnothing(m.trace)
            _trace!(m, (; event=:moments, key=_boundary_key(candidate.w, m), coefficients=c))
        end
        return c
    end
    (; indices, order) = _moment_winners(coefficients, m)
    ranking.winners = ranking.winners[indices]
    ranking.moment_order = order
    ranking.moment_coefficients = coefficients[first(indices)]
    # This order only chooses the first representative. All exact ties survive.
    if length(ranking.winners) > 1
        keys = [_boundary_key(candidate.w, m) for candidate in ranking.winners]
        ranking.winners = ranking.winners[sortperm(keys)]
    end
    return ranking
end
