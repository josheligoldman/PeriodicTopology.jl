function _tiling_complex(faces, lift)
    net = faces.net
    c = PeriodicComplex{3}(Dict(1 => length(net.out), 2 => length(net.edges),
                                3 => length(faces.words), 4 => length(lift.tiles)))
    for (i, e) in enumerate(net.edges)
        add_incidence!(c, 2, i, 1, e.src, zero(_Offset))
        add_incidence!(c, 2, i, 1, e.dst.v, e.dst.ofs)
    end
    for r in faces.occurrences
        add_incidence!(c, 3, r.face, 2, abs(r.edge), r.anchor)
    end
    for (i, sides) in enumerate(lift.tiles), side in sides
        add_incidence!(c, 4, i, 3, abs(side), last(lift.location[side]))
    end
    compose_incidence!(c, 1, 3, 2)
    compose_incidence!(c, 2, 4, 3)
    compose_incidence!(c, 1, 4, 3)
    for r in 1:3
        add_adjacency!(c, r, r+1)
        add_adjacency!(c, r+1, r)
    end
    add_degree_features!(c; rank_names=Dict(1=>"vertex", 2=>"edge", 3=>"face", 4=>"tile"))
    return c
end

# Ordinary validity is a property of a mask; eligibility is a property of
# an order. Retain compact decisions independently of the larger order states.
mutable struct _CapSearch
    cat::_Catalogue
    limit::Union{Nothing,Integer}
    monitor::Union{Nothing,TilingMonitor}
    all_optima::Bool
    conflicts::Vector{_Conflict}
    participation::Vector{Float64}
    compatible::Dict{BitVector,Bool}
    eligible::Dict{BitVector,Bool}
    removable::Dict{BitVector,BitVector}
    states::Dict{BitVector,Any}
    best::Int
    pending::Int
    winners::Vector{NamedTuple}
    deferred::Vector{Tuple{Int,_Selection,Union{Nothing,NamedTuple}}}
    finishing::Bool
end

function _CapSearch(cat, limit, monitor, all_optima)
    return _CapSearch(cat, limit, monitor, all_optima, _Conflict[],
                      zeros(length(cat.orbits)), Dict(), Dict(), Dict(), Dict(),
                      0, 0, NamedTuple[], [], false)
end

function _state(ctx, mask, faces, actions)
    if haskey(ctx.states, mask)
        _count!(ctx.monitor, :cache_hits)
        return ctx.states[mask]
    end
    state = _during(ctx.monitor, :rotations) do
        _rotation_state(faces, actions, ctx.monitor)
    end
    # Limit the number of retained synchronization histories.
    length(ctx.states) >= 16 && delete!(ctx.states, first(keys(ctx.states)))
    ctx.states[copy(mask)] = state
    return state
end

# P = L and (not B or R). Do not apply a coverage, Euler or rank rejection
# here: none of these is an incompatibility that persists under additions.
function _compatible(ctx, mask)
    if haskey(ctx.compatible, mask)
        _count!(ctx.monitor, :cache_hits)
        return ctx.compatible[mask]
    end
    cat = ctx.cat
    ids = _face_ids(cat, mask)
    faces = _FaceSet(cat.universe.net, cat.universe.words[ids])
    test = _link_predicates(faces, ctx.monitor)
    ok = test.planar
    if ok && test.covered
        actions = _restrict_actions(cat.universe, cat.actions, faces, ids, cat.index)
        ok = !isnothing(_state(ctx, mask, faces, actions))
    end
    ctx.compatible[copy(mask)] = ok
    return ok
end

function _local_conflict!(ctx, support)
    members = _during(ctx.monitor, :conflicts) do
        _shrink(mask -> !_compatible(ctx, mask), support, ctx.monitor)
    end
    _learn!(ctx, :local, members, count(support))
    return :conflict
end

function _cells(faces, actions, succ, links, monitor)
    return _during(monitor, :reconstruction) do
        _reconstruct(faces, actions, succ, links)
    end
end

# A conclusive ordinary failure excludes subsets by the insertion lemma.
# An exhausted proof budget never creates a conflict or an exclusion.
function _direct(ctx, mask)
    cat, m = ctx.cat, ctx.monitor
    ids = _face_ids(cat, mask)
    faces, actions = _restriction(cat, ids)
    if !_full_rank(cat, ids, m)
        _count!(m, :rank_rejections)
        return :invalid
    end
    test = _link_predicates(faces, m)
    if !test.planar
        # Families contributing to this nonplanar link already suffice.
        support = falses(length(mask))
        for (dart, _) in faces.corners[test.obstruction]
            support[cat.family[ids[faces.occurrences[abs(dart)].face]]] = true
        end
        return _local_conflict!(ctx, support)
    end
    test.covered || return :invalid
    state = _state(ctx, mask, faces, actions)
    if isnothing(state)
        _count!(m, :rotation_rejections)
        return _local_conflict!(ctx, mask)
    end
    cells = _cells(faces, actions, state.first.succ, state.first.links, m)
    if isnothing(cells)
        _count!(m, :reconstruction_rejections)
        return :invalid
    end
    _count!(m, :group_calls)
    proof = _during(m, :torus) do
        _torus_test(faces.net, faces.words; limit=ctx.limit, monitor=m)
    end
    proof.status == :unknown && return :unknown
    proof.status == :no && return :invalid
    return (; cells..., actions, faces, ids, torus=proof.certificate,
            ancestor=nothing, removed=falses(length(mask)))
end

# Filter each cyclic successor list once, translating retained occurrences
# through (global face ID, word position). A quotient edge may occur repeatedly.
function _restrict_order(parent, faces, ids, monitor)
    renumber = zeros(Int, length(parent.successor))
    i = 1
    for (j, f) in enumerate(parent.ids)
        _poll!(monitor)
        i > length(ids) && break
        ids[i] == f || continue
        renumber[parent.faces.ranges[j]] .= faces.ranges[i]
        i += 1
    end
    i == length(ids)+1 || error("inherited selection is not a subset")
    succ = zeros(Int, length(faces.occurrences))
    for cycle in parent.faces.incident
        _poll!(monitor)
        first_id = last_id = 0
        r = first(cycle)
        for _ in cycle
            q = renumber[r]
            if !iszero(q)
                if iszero(first_id)
                    first_id = q
                else
                    succ[last_id] = q
                end
                last_id = q
            end
            r = parent.successor[r]
        end
        iszero(last_id) && error("deletion lost an edge")
        succ[last_id] = first_id
    end
    return succ
end

# Always flatten the proof against the directly certified ancestor. The
# child may subsequently choose a different eligible order on the same words.
function _inherit(ctx, parent, cache, mask)
    cat, m = ctx.cat, ctx.monitor
    return _during(m, :coarsening) do
        removed = _mask(cat, parent.ids) .& .!mask
        _deletable(cache, removed, m) || return nothing
        _count!(m, :inherited_deletions)
        ids = _face_ids(cat, mask)
        faces, actions = _restriction(cat, ids)
        succ = _restrict_order(parent, faces, ids, m)
        links = _spherical_links(faces, succ, invperm(succ))
        isnothing(links) && error("deletion lost spherical links")
        cells = _cells(faces, actions, succ, links, m)
        isnothing(cells) && error("certified deletion failed to reconstruct")
        length(cells.lift.tiles) == length(parent.lift.tiles) - sum(cat.weights[removed]) ||
            error("incorrect tile count after deletion")
        ancestor = isnothing(parent.ancestor) ? parent : parent.ancestor
        return (; cells..., actions, faces, ids, torus=nothing, ancestor,
                removed=parent.removed .| removed)
    end
end

function _valid_data(ctx, w, mask)
    return _during(ctx.monitor, :coarsening) do
        cache = _coarsening(w, ctx.cat.family, ctx.monitor)
        if haskey(ctx.removable, mask)
            _count!(ctx.monitor, :cache_hits)
            return cache, ctx.removable[mask]
        end
        removable = _removable(cache, mask, ctx.monitor)
        ctx.removable[copy(mask)] = removable
        return cache, removable
    end
end

# A closed corner region persists if each of its incoming sectors does.
# Remember only the sectors around one offending signed side. The clauses
# are local to a single traversal, never reused under face deletion.
const _CapClause = Vector{Tuple{Int,Int}}
function _cap_clause(faces, links, succ, side, monitor)
    pred = invperm(succ)
    clause = _CapClause()
    for regions in links, region in regions
        _poll!(monitor)
        touches = any(dart -> _cap_side(faces, dart) == side, region)
        touches || continue
        for dart in region
            push!(clause, dart > 0 ? (pred[dart], dart) : (-dart, succ[-dart]))
        end
    end
    isempty(clause) && error("cap side without a region")
    return unique!(clause)
end

function _scan_order(ctx, w, removable, succ, links, clauses)
    faces = w.faces
    sides = _cap_sides(faces, links, ctx.monitor)
    capped = falses(length(w.ids))
    for (i, id) in enumerate(w.ids)
        _poll!(ctx.monitor)
        capped[i] = _is_capped(sides, i) || _is_capped(sides, -i)
        if capped[i] && removable[ctx.cat.family[id]]
            _count!(ctx.monitor, :cap_rejections)
            if _forced_cap(faces, links, i, ctx.monitor)
                return :forced
            end
            if length(clauses) < 64
                side = _is_capped(sides, i) ? i : -i
                push!(clauses, _cap_clause(faces, links, succ, side, ctx.monitor))
            end
            return :reject
        end
    end
    return capped
end

# Visit the inherited/constructive witness first. A rejected order is not
# evidence against the whole mask unless the corner regions are forced.
function _eligible_orders(visit, ctx, mask, w, removable; exhaust=false)
    m = ctx.monitor
    clauses = _CapClause[]
    function inspect(succ, links)
        _poll!(m)
        verdict = _during(m, :caps) do
            _scan_order(ctx, w, removable, succ, links, clauses)
        end
        verdict === :forced && return true
        verdict === :reject && return false
        cells = if succ === w.successor
            w
        else
            data = _cells(w.faces, w.actions, succ, links, m)
            isnothing(data) && error("alternative order lost ordinary validity")
            merge(w, data)
        end
        visit(merge(cells, (; capped=verdict)))
        return !exhaust
    end
    inspect(w.successor, w.links) && return
    state = _state(ctx, mask, w.faces, w.actions)
    isnothing(state) && error("verified mask lost its compatible rotation")
    inverse = invperm(w.successor)
    prune(succ) = any(c -> all(pair -> succ[pair[1]] == pair[2], c), clauses)
    # Decide the original sectors supporting a known violation first.
    priority = falses(length(w.faces.incident))
    for clause in clauses, (r, _) in clause
        priority[abs(w.faces.occurrences[r].edge)] = true
    end
    edge_order = [findall(priority); findall(!, priority)]
    _during(m, :rotations) do
        _each_rotation(state, m; prune, edge_order) do succ, links
            (succ == w.successor || succ == inverse) && return false
            return inspect(succ, links)
        end
    end
    return nothing
end

function _first_eligible(ctx, mask, w, removable)
    found = Ref{Union{Nothing,NamedTuple}}(nothing)
    _eligible_orders(ctx, mask, w, removable) do candidate
        found[] = candidate
    end
    ctx.eligible[copy(mask)] = !isnothing(found[])
    return found[]
end

function _cap_conflict!(ctx, w, cache, mask)
    m = ctx.monitor
    members = _during(m, :conflicts) do
        _shrink(mask, m) do subset
            if haskey(ctx.eligible, subset)
                _count!(m, :cache_hits)
                return !ctx.eligible[subset]
            end
            child = _inherit(ctx, w, cache, subset)
            isnothing(child) && return false
            _, removable = _valid_data(ctx, child, subset)
            return isnothing(_first_eligible(ctx, subset, child, removable))
        end
    end
    _learn!(ctx, :cap, members, count(mask))
end

function _record!(ctx, w)
    score = length(w.ids)
    score < ctx.best && return
    if score > ctx.best
        ctx.best = score
        empty!(ctx.winners)
        empty!(ctx.deferred)
    end
    any(old -> old.ids == w.ids, ctx.winners) || push!(ctx.winners, w)
    return nothing
end

# Obtain one lower bound, even if the chain leaves the current interval.
# Deleting a removable offending family strictly reduces F, never invalidates
# the ordinary tiling, and makes no claim about optimality.
function _incumbent!(ctx, parent, cache, removable)
    m = ctx.monitor
    while true
        _poll!(m)
        capped = _capped(parent.faces, parent.links, m)
        bad = findfirst(f -> capped[f] && removable[ctx.cat.family[parent.ids[f]]],
                        eachindex(capped))
        if isnothing(bad)
            _record!(ctx, merge(parent, (; capped)))
            return
        end
        child = _mask(ctx.cat, parent.ids)
        child[ctx.cat.family[parent.ids[bad]]] = false
        parent = _inherit(ctx, parent, cache, child)
        isnothing(parent) && error("removable family failed the forest test")
        cache, removable = _valid_data(ctx, parent, child)
    end
end

# Each child owns exactly the solutions whose FIRST omitted optional member
# is its pivot. A depth-first stack keeps only the required bits and a trail
# of omissions per frame. Learned exclusions remain available to siblings.
function _split!(ctx, sel, h, parent)
    cat = ctx.cat
    sort!(h; by=i -> (cat.weights[i], -ctx.participation[i], i))
    _trace!(ctx.monitor, (; event=:split, optional=h))
    for o in h
        _omit!(sel, cat, o, true)
        _visit!(ctx, sel, parent)
        _omit!(sel, cat, o, false)
        sel.required[o] = true
    end
end

function _visit!(ctx, sel, parent)
    saved = copy(sel.required)
    omitted = Int[]
    _count!(ctx.monitor, :nodes)
    _explore!(ctx, sel, parent, omitted)
    sel.required .= saved
    for o in omitted
        _omit!(sel, ctx.cat, o, false)
    end
end

function _explore!(ctx, sel, parent, omitted)
    cat, m = ctx.cat, ctx.monitor
    net = cat.universe.net
    d = length(net.edges) - length(net.out)
    function force(o, reason)
        _count!(m, :forced)
        _trace!(m, (; event=:force, family=o, reason))
        _omit!(sel, cat, o, true)
        push!(omitted, o)
    end
    while true
        _poll!(m)
        if any(<(2), sel.coverage)
            _count!(m, :coverage_rejections)
            return
        end
        upper, h = _bounds(sel, ctx.conflicts, cat.weights, 3d, m)
        if upper <= d || upper < ctx.best || sum(cat.weights[sel.required]) > upper
            _count!(m, :bound_prunes)
            _trace!(m, (; event=:bound, upper))
            return
        end
        # Defer equal bounds so learning during tie discovery cannot change
        # the representative chosen during the common score search.
        if upper == ctx.best && !ctx.finishing
            if ctx.all_optima
                pending = _Selection(copy(sel.required), copy(sel.available),
                                     copy(sel.coverage), sel.weight)
                push!(ctx.deferred, (upper, pending, parent))
            end
            return
        end
        if !isnothing(h)
            if length(h) == 1
                force(only(h), :conflict)
                continue
            end
            return _split!(ctx, sel, h, parent)
        end
        mask = sel.available
        if isnothing(parent)
            w = _direct(ctx, mask)
            w === :conflict && continue
            w === :invalid && return
            if w === :unknown
                ctx.pending = max(ctx.pending, upper)
                return
            end
        else
            w = _inherit(ctx, parent.witness, parent.cache, mask)
            isnothing(w) && return
        end

        cache, removable = _valid_data(ctx, w, mask)
        parent = (; witness=w, cache)
        for o in eachindex(mask)
            if mask[o] && !removable[o] && !sel.required[o]
                _count!(m, :pinned)
                sel.required[o] = true
            end
        end
        if any(removable)
            forced = _during(m, :coarsening) do
                _deletable(cache, removable, m) ? _forced_omissions(cache, removable, m) : Int[]
            end
            if !isempty(forced)
                any(o -> sel.required[o], forced) && return
                for o in forced
                    force(o, :tetrahedron)
                end
                continue
            end
        end
        eligible = _first_eligible(ctx, mask, w, removable)
        if !isnothing(eligible)
            _record!(ctx, eligible)
            return
        end
        iszero(ctx.best) && _incumbent!(ctx, w, cache, removable)
        _cap_conflict!(ctx, w, cache, mask)
    end
end

# Normalize whole translated boundaries, retaining repeated occurrences.
# Face numbers refer to the full catalogue, not a selection's local indices.
function _boundary_key(w, monitor=nothing)
    key = Vector{Tuple{Int,_Offset}}[]
    for tile in w.lift.tiles
        _poll!(monitor)
        entries = [(w.ids[abs(side)], last(w.lift.location[side])) for side in tile]
        sort!(entries)
        anchor = last(first(entries))
        push!(key, [(id, z-anchor) for (id, z) in entries])
    end
    return sort!(key)
end

struct _TilingSolution
    complex::PeriodicComplex{3}
    certificate::NamedTuple
end

function _solutions(ctx)
    m = ctx.monitor
    solutions = _TilingSolution[]
    seen = Set{Vector{Vector{Tuple{Int,_Offset}}}}()
    function emit(w)
        _poll!(m)
        key = _boundary_key(w, m)
        key in seen && return
        push!(seen, key)
        complex = _during(m, :complex) do
            _tiling_complex(w.faces, w.lift)
        end
        push!(solutions, _TilingSolution(complex, w))
        _count!(m, :winners)
    end
    for w in ctx.winners
        emit(w)
        ctx.all_optima || break
        mask = _mask(ctx.cat, w.ids)
        _eligible_orders(emit, ctx, mask, w, ctx.removable[mask]; exhaust=true)
    end
    return solutions
end

const _TilingScore = @NamedTuple{F::Int, C::Int}
_score(net, F) = iszero(F) ? nothing : (; F, C=length(net.out)-length(net.edges)+F)

"""Search outcome. The first solution is the deterministic representative.
An optimal score does not imply that every tie has been enumerated."""
struct TilingResult{E}
    status::Symbol
    scope::Symbol
    score::Union{Nothing,_TilingScore}
    upper_bound::Union{Nothing,_TilingScore}
    solutions::Vector{_TilingSolution}
    ties_complete::Bool
    graph::PeriodicGraph{3}
    supercell::SMatrix{3,3,Int,9}
    symmetries::Vector{_NetSymmetry}
    enumeration::E
    orbits::Vector{Vector{Int}}
end

function Base.getproperty(r::TilingResult, name::Symbol)
    if name === :complex || name === :certificate
        return isempty(r.solutions) ? nothing : getfield(first(r.solutions), name)
    end
    return getfield(r, name)
end
Base.propertynames(r::TilingResult, private::Bool=false) =
    (fieldnames(typeof(r))..., :complex, :certificate)

function Base.show(io::IO, r::TilingResult)
    print(io, "TilingResult(", r.status, ", ", r.scope)
    isnothing(r.score) || print(io, ", score=", r.score)
    r.upper_bound == r.score || print(io, ", upper_bound=", r.upper_bound)
    print(io, ")")
end

function _outcome(best, pending, complete, all_optima)
    if iszero(best)
        return iszero(pending) ? (:infeasible, all_optima) : (:unresolved, false)
    end
    pending > best && return :feasible_incumbent, false
    return (complete ? :global_optimum : :bounded_optimum), all_optima && pending < best
end

"""
    tiling_search(g::PeriodicGraph{3}; all_optima=true, max_length=nothing,
                  torus_limit=nothing, monitor=nothing)

Maximize the primitive tile count among fully symmetric strong-ring tilings
in which no removable family has a capped side. Return a [`TilingResult`](@ref).
Scores and upper bounds are named pairs `(F, C)` of face and tile counts.

By default enumerate inequivalent optimal boundaries. Pass `all_optima=false`
for one representative. An optimal status certifies the score within `scope`;
check `ties_complete` separately. The first solution is also available through
`result.complex` and `result.certificate`, both `nothing` if none was found.

`max_length` bounds the ring catalogue unless generation proves completeness.
Exhausting `torus_limit` proof rounds leaves an open bound. A deadline on
a fresh [`TilingMonitor`](@ref) throws [`TilingTimeout`](@ref).
"""
function tiling_search(g::PeriodicGraph{3}; all_optima::Bool=true, max_length=nothing,
                       torus_limit=nothing, monitor=nothing)
    if !isnothing(max_length)
        max_length isa Int && max_length >= 3 || throw(ArgumentError("max_length must be at least 3"))
    end
    if !isnothing(torus_limit)
        torus_limit isa Integer && torus_limit >= 0 || throw(ArgumentError("invalid torus_limit"))
    end
    tiling_stage!(monitor, :symmetry)
    data = _tiling_symmetry(g, monitor)
    net = _VoltageGraph(data.graph)
    tiling_stage!(monitor, :rings)
    enumeration = _strong_rings(net, max_length, monitor)
    tiling_stage!(monitor, :orbits)
    all_faces = _FaceSet(net, enumeration.rings)
    actions = _face_actions(all_faces, data.symmetries, monitor)
    orbits = _face_orbits(enumeration.rings, actions)
    cat = _Catalogue(all_faces, actions, orbits, monitor)
    tiling_stage!(monitor, :selection)
    ctx = _CapSearch(cat, torus_limit, monitor, all_optima)
    _visit!(ctx, _Selection(cat), nothing)
    ctx.finishing = true
    for (upper, selection, parent) in ctx.deferred
        _poll!(monitor)
        upper == ctx.best && _visit!(ctx, selection, parent)
    end
    status, ties = _outcome(ctx.best, ctx.pending, enumeration.complete, all_optima)
    tiling_stage!(monitor, :ties)
    solutions = _solutions(ctx)
    tiling_stage!(monitor, :idle)
    scope = enumeration.complete ? :global : :bounded
    return TilingResult(status, scope, _score(net, ctx.best), _score(net, max(ctx.best, ctx.pending)),
                        solutions, ties, data.graph, data.supercell, data.symmetries, enumeration, orbits)
end

"""
    natural_tiling(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)

Return one certified optimal cap tiling as a primitive `PeriodicComplex{3}`.
Throw if no optimum is certified within the requested scope.
"""
function natural_tiling(g::PeriodicGraph{3}; kwargs...)
    result = tiling_search(g; kwargs..., all_optima=false)
    if result.status == :infeasible
        throw(ArgumentError("no admissible cap tiling in the $(result.scope) search"))
    elseif result.status in (:unresolved, :feasible_incumbent)
        error("optimality unresolved, use tiling_search to inspect the proof bounds")
    end
    return result.complex
end
