"""All marked natural tilings relative to the primitive graph and catalogue.
Only a globally complete result certifies absence, uniqueness or multiplicity.
A bounded run can return provisional solutions. See `completeness` and `reason`."""
struct NaturalTilingResult
    status::Symbol
    scope::Symbol
    complete::Bool
    completeness::NamedTuple
    reason::Symbol
    solutions::Vector{_TilingSolution}
    graph::Union{Nothing,PeriodicGraph{3}}
    supercell::Union{Nothing,SMatrix{3,3,Int,9}}
    symmetries::Vector{_NetSymmetry}
    enumeration::Union{Nothing,NamedTuple}
    orbits::Vector{Vector{Int}}
    statistics::NamedTuple
    disagreements::Vector{NamedTuple}
end

function Base.show(io::IO, r::NaturalTilingResult)
    print(io, "NaturalTilingResult(", r.status, ", ", r.scope, ", ",
          length(r.solutions), " solutions, ", r.reason, ")")
end

function _natural_catalogue(graph, symmetries, enumeration, monitor)
    faces = _FaceSet(_VoltageGraph(graph), enumeration.rings)
    actions = _face_actions(faces, symmetries, monitor)
    return _Catalogue(faces, actions, _face_orbits(faces.words, actions), monitor)
end

function _basic_roots(cat, limit, monitor)
    roots = NamedTuple[]
    pending = Vector{Int}[]
    prohibitions = Vector{Int}[]
    decisions = Dict{Symbol,Int}()
    requirements = _Requirements(length(cat.orbits))
    close(s) = any(p -> all(x -> s[x], p), prohibitions)
    _traverse!(requirements, monitor; close) do s
        answer = _classify_support(cat, s, limit, monitor)
        (; decision, reason) = answer
        decisions[reason] = get(decisions, reason, 0) + 1
        _trace!(monitor, (; event=:support, selected=findall(s), decision, reason))
        if decision === :require
            edge = _during(monitor, :shrinking) do
                _shrink_requirement(cat, answer.members, monitor)
            end
            return length(answer.members), edge
        elseif decision === :accept
            push!(roots, answer.witness)
        elseif decision === :close
            # This cache is optional. Keep the scan polynomial in the
            # catalogue size even when exponentially many nodes close.
            length(prohibitions) < requirements.n && push!(prohibitions, findall(s))
        elseif decision === :pending
            push!(pending, findall(s))
        else
            error("unknown support decision")
        end
        return nothing
    end
    stats = (; _requirement_stats(requirements)..., decisions, pending, roots=length(roots))
    return roots, stats
end

# Run the same traversal locally, this time selecting omissions. The empty
# omission set is tested first, so jointly legal survivors need no branching.
function _maximal_subdivisions(visit, cat, parent, monitor)
    cuts = _during(monitor, :placements) do
        _cut_choices(cat, parent, monitor)
    end
    survivors = cuts.survivors
    r = _Requirements(length(survivors))
    legal = 0
    _traverse!(r, monitor) do omitted
        kept = .!omitted
        candidate = _subdivide(cat, parent, survivors[kept], monitor)
        if !isnothing(candidate)
            legal += 1
            visit(candidate)
            return nothing
        end
        edge = _shrink(kept, monitor) do probe
            isnothing(_subdivide(cat, parent, survivors[probe], monitor))
        end
        return count(kept), edge
    end
    return (; _requirement_stats(r)..., eligible=length(cuts.eligible), cuts.losses, legal)
end

function _natural_candidates(cat, roots, monitor)
    realizations = NamedTuple[]
    subdivisions = NamedTuple[]
    seen = Set{Vector{Vector{Tuple{Int,_Offset}}}}()
    terminal = NamedTuple[]
    for (index, root) in enumerate(roots)
        counts = _proper_orders(root, monitor) do parent
            _during(monitor, :subdivisions) do
                stats = _maximal_subdivisions(cat, parent, monitor) do w
                    key = _marked_key(w, monitor)
                    key in seen && return
                    push!(seen, key)
                    # A formerly opposed placement may have become viable.
                    trial = _during(monitor, :terminal) do
                        _cut_choices(cat, w, monitor)
                    end
                    if isempty(trial.survivors)
                        push!(terminal, (; w, proof_ids=root.ids, losses=trial.losses))
                    else
                        _trace!(monitor, (; event=:nonterminal, key, trial.survivors))
                    end
                end
                push!(subdivisions, (; root=index, stats...))
            end
        end
        push!(realizations, (; root=root.ids, counts...))
    end
    return terminal, (; realizations, subdivisions, candidates=length(seen), terminal=length(terminal))
end

function _natural_answers(cat, roots, terminal, monitor)
    supports = [root.ids for root in roots]
    solutions = _TilingSolution[]
    disagreements = NamedTuple[]
    for candidate in terminal
        w = candidate.w
        history = _history(cat, w, supports, monitor)
        if !isnothing(last(history).loss)
            push!(disagreements, (; key=_marked_key(w, monitor), last(history)...))
            continue
        end
        complex = _during(monitor, :complex) do
            _tiling_complex(w.faces, w.geometry.lift)
        end
        certificate = (; w..., candidate.proof_ids, candidate.losses, history)
        push!(solutions, _TilingSolution(complex, certificate))
    end
    return solutions, disagreements
end

function _natural_reason(roots, stages, solutions)
    !isempty(solutions) && return :accepted
    isempty(roots) && return :no_basic_support
    all(r -> iszero(r.proper), stages.realizations) && return :no_proper_order
    all(r -> iszero(r.strong), stages.realizations) && return :local_strength
    return :naturalness
end

"""
    natural_tilings(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)

Find all ordinary Blatov natural tilings under the graph-only simultaneous
crossing and all-coarsenings convention. Each member of `result.solutions`
has a `complex` and a `certificate`. Distinctness uses marked lifted tile
boundaries on the same primitive net, without an additional isomorphism quotient.

Passing a ring limit scopes the result to that catalogue. Unfinished group
proofs or a cooperative deadline give `:unresolved`. No score breaks ties.
See also [`natural_tiling`](@ref) for the separate cap objective.
"""
function natural_tilings(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing,
                         monitor=nothing)
    if !isnothing(max_length)
        max_length isa Int && max_length >= 3 || throw(ArgumentError("invalid ring limit"))
    end
    if !isnothing(torus_limit)
        torus_limit isa Integer && torus_limit >= 0 || throw(ArgumentError("invalid torus limit"))
    end
    m = isnothing(monitor) ? TilingMonitor() : monitor
    flags = (; translation=false, symmetry=false, catalogue=false, supports=false,
             groups=false, realizations=false, subdivisions=false, comparisons=false)
    data = (; graph=nothing, supercell=nothing, symmetries=_NetSymmetry[])
    enumeration = nothing
    orbits = Vector{Int}[]
    stats = (;)
    solutions = _TilingSolution[]
    disagreements = NamedTuple[]
    reason = :incomplete
    try
        tiling_stage!(m, :symmetry)
        data = _tiling_symmetry(g, m)
        flags = merge(flags, (; translation=true, symmetry=true))
        tiling_stage!(m, :rings)
        enumeration = _natural_rings(_VoltageGraph(data.graph), max_length, m)
        flags = merge(flags, (; catalogue=enumeration.complete))
        tiling_stage!(m, :orbits)
        cat = _natural_catalogue(data.graph, data.symmetries, enumeration, m)
        orbits = cat.orbits
        tiling_stage!(m, :supports)
        roots, selection = _basic_roots(cat, torus_limit, m)
        stats = (; selection)
        flags = merge(flags, (; supports=true, groups=isempty(selection.pending)))
        if flags.groups
            tiling_stage!(m, :realizations)
            terminal, stages = _natural_candidates(cat, roots, m)
            stats = merge(stats, stages)
            flags = merge(flags, (; realizations=true, subdivisions=true))
            tiling_stage!(m, :history)
            solutions, disagreements = _natural_answers(cat, roots, terminal, m)
            flags = merge(flags, (; comparisons=true))
            reason = enumeration.complete ? _natural_reason(roots, stages, solutions) : :ring_limit
        else
            reason = :pending_group
        end
        tiling_stage!(m, :idle)
    catch err
        err isa TilingTimeout || rethrow()
        reason = :timeout
        stats = merge(stats, (; timeout_stage=err.stage))
    end
    complete = all(flags) && reason != :timeout
    status = !complete ? :unresolved : isempty(solutions) ? :none :
             length(solutions) == 1 ? :unique : :multiple
    scope = isnothing(max_length) ? :global : :bounded
    stats = merge(stats, (; orders=m.counts.rotation_states, groups=m.counts.group_calls,
                           outputs=length(solutions)))
    return NaturalTilingResult(status, scope, complete, flags, reason, solutions, data.graph,
                               data.supercell, data.symmetries, enumeration, orbits, stats, disagreements)
end
