const _StrongScore = @NamedTuple{T::Int, μ::_Exact, ν::_Exact}

"""
A complete search returns all optimal marked boundaries in `solutions`.
Only a complete feasible result has a `score`. On interruption, `incumbent`
can contain a verified structural witness with some scores still missing.
`upper_bound` bounds the global primitive tile count, even on a ring cutoff.
"""
struct TilingResult{E}
    status::Symbol
    reason::Symbol
    scope::Symbol
    complete::Bool
    score::Union{Nothing,_StrongScore}
    solutions::Vector{_TilingSolution}
    incumbent::Union{Nothing,NamedTuple}
    upper_bound::Union{Nothing,Int}
    statistics::NamedTuple
    graph::Union{Nothing,PeriodicGraph{3}}
    supercell::Union{Nothing,SMatrix{3,3,Int,9}}
    symmetries::Vector{_NetSymmetry}
    enumeration::E
    orbits::Vector{Vector{Int}}
end

function Base.show(io::IO, r::TilingResult)
    print(io, "TilingResult(", r.status)
    isnothing(r.score) || print(io, ", score=", r.score, ", solutions=", length(r.solutions))
    r.complete || print(io, ", reason=", r.reason, ", tile bound=", r.upper_bound)
    print(io, ")")
end

function _incumbent(ctx, ranking)
    (isnothing(ctx) || isempty(ctx.winners)) && return nothing
    w = if !isempty(ranking.winners)
        first(ranking.winners).w
    elseif !isempty(ranking.finalists)
        first(ranking.finalists)
    else
        first(ctx.winners)
    end
    return (; T=length(w.lift.tiles), ranking.μ, ranking.ν, certificate=w)
end

# A pending primary bound equal to the best weight certifies the count,
# but an unseen support could still improve the error distribution.
function _primary_reason(ctx)
    ctx.pending > 0 && ctx.pending >= ctx.best && return :pending_group
    return iszero(ctx.best) ? :infeasible : :ready
end

function _tile_bound(data, ctx, enumeration)
    isnothing(data.graph) && return nothing
    d = ne(data.graph) - nv(data.graph)
    (isnothing(ctx) || !enumeration.complete) && return 2d
    return max(0, max(ctx.best, ctx.pending) - d)
end

function _search_domain_error(err)
    err isa DimensionMismatch && err.msg == "graph does not span its lattice" && return :rank
    err isa ArgumentError || return nothing
    err.msg == "a nontrivial finite symmetry commutes with translations" && return :symmetry_kernel
    err.msg == "empty net" && return :empty
    err.msg == "expected one connected periodic graph" && return :disconnected
    return nothing
end

"""
    tiling_search(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)

Return every inequivalent fully symmetric strong-ring tiling optimal in
lexicographic order: maximize primitive tile count T, then minimize mean μ
and variance ν of the common scalar interface error. Break remaining ties
by minimizing successive moments through order n+2 for n primitive vertices.
All comparisons are exact.

A complete result has status `:unique`, `:multiple` or `:infeasible`.
A deadline, an incomplete catalogue or a competitive open marking proof
returns `:unresolved`. A net outside the input hypotheses is `:unsupported`.
Solutions are ordered by their marked boundary keys. See [`natural_tiling`](@ref)
to retrieve the first optimal complex directly.
"""
function tiling_search(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing,
                       monitor=nothing)
    _validate_limits(max_length, torus_limit)
    m = isnothing(monitor) ? TilingMonitor() : monitor
    data = (; graph=nothing, supercell=nothing, symmetries=_NetSymmetry[])
    enumeration = nothing
    orbits = Vector{Vector{Int}}()
    ctx = nothing
    ranking = _Ranking()
    solutions = _TilingSolution[]
    timeout_stage = nothing
    reason = :incomplete
    status = :unresolved
    try
        tiling_stage!(m, :symmetry)
        data = _tiling_symmetry(g, m)
        net = _VoltageGraph(data.graph)
        tiling_stage!(m, :rings)
        enumeration = _strong_rings(net, max_length, m)
        tiling_stage!(m, :orbits)
        faces = _FaceSet(net, enumeration.rings)
        actions = _face_actions(faces, data.symmetries, m)
        orbits = _face_orbits(faces.words, actions)
        cat = _Catalogue(faces, actions, orbits, m)
        tiling_stage!(m, :selection)
        ctx = _PrimarySearch(cat, torus_limit, m)
        _select!(ctx)
        reason = enumeration.complete ? _primary_reason(ctx) : :ring_limit
        if reason == :ready
            _rank!(ranking, ctx)
            tiling_stage!(m, :complex)
            for candidate in ranking.winners
                _poll!(m)
                w = candidate.w
                push!(solutions, _TilingSolution(_tiling_complex(w.faces, w.lift), w))
            end
            reason = :complete
        end
        tiling_stage!(m, :idle)
        if reason == :complete
            status = isone(length(solutions)) ? :unique : :multiple
        elseif reason == :infeasible
            status = :infeasible
        end
    catch err
        if err isa TilingTimeout
            reason = :timeout
            timeout_stage = err.stage
            empty!(solutions)
        elseif m.stage === :symmetry && !isnothing(_search_domain_error(err))
            reason = _search_domain_error(err)
            status = :unsupported
            _record_stage!(m, time_ns())
            m.stage = :idle
        else
            rethrow()
        end
    end
    complete = status in (:unique, :multiple, :infeasible)
    scope = !isnothing(enumeration) && !enumeration.complete ? :bounded : :global
    incumbent = _incumbent(ctx, ranking)
    score = isempty(solutions) ? nothing : (; incumbent.T, incumbent.μ, incumbent.ν)
    bound = _tile_bound(data, ctx, enumeration)
    selection = isnothing(ctx) ? nothing : _requirement_stats(ctx.requirements)
    stats = (; selection, timeout_stage, group_calls=m.counts.group_calls,
             n_supports=isnothing(ctx) ? 0 : length(ctx.winners),
             ranking.n_primary, n_mean=length(ranking.finalists),
             n_variance=status == :infeasible ? 0 : ranking.n_variance,
             moment_order=complete ? ranking.moment_order : nothing,
             moment_coefficients=complete ? ranking.moment_coefficients : nothing,
             n_found=complete ? length(solutions) : nothing)
    return TilingResult(status, reason, scope, complete, score, solutions,
                        incumbent, bound, stats, data.graph, data.supercell,
                        data.symmetries, enumeration, orbits)
end

"""
    natural_tiling(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)

Return an optimal strong-ring tiling as a primitive `PeriodicComplex{3}`.
For exact ties, choose the first marked boundary in [`tiling_search`](@ref)
order. Use that search for all solutions, certificates or incomplete results.
"""
function natural_tiling(g::PeriodicGraph{3}; kwargs...)
    result = tiling_search(g; kwargs...)
    if result.status == :infeasible
        throw(ArgumentError("no admissible strong-ring tiling"))
    elseif result.status == :unsupported
        throw(ArgumentError("unsupported periodic graph ($(result.reason))"))
    elseif result.status == :unresolved
        error("tiling search unresolved ($(result.reason)), use tiling_search to inspect bounds")
    end
    return first(result.solutions).complex
end
