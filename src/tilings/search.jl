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

# Reconstruction failures are conclusive for a fixed two-skeleton under
# the embedded-ball hypotheses. A bounded torus test can still be unknown.
function _realize(universe, actions, ids, index, torus_limit, monitor)
    faces = _FaceSet(universe.net, universe.words[ids])
    _admissible_links(faces; selected=true, monitor) || return nothing
    selected = _restrict_actions(universe, actions, faces, ids, index)
    tiling_stage!(monitor, :rotations)
    rotation = _rotation(faces, selected, monitor)
    tiling_stage!(monitor, :selection)
    if isnothing(rotation)
        _count!(monitor, :rotation_rejections)
        return nothing
    end

    tiling_stage!(monitor, :reconstruction)
    cells = _reconstruct(faces, selected, rotation.succ, rotation.links)
    if isnothing(cells)
        _count!(monitor, :reconstruction_rejections)
        tiling_stage!(monitor, :selection)
        return nothing
    end
    tiling_stage!(monitor, :torus)
    test = _torus_test(faces.net, faces.words; limit=torus_limit, monitor)
    tiling_stage!(monitor, :selection)
    test.status == :no && return nothing
    return (; cells..., actions=selected, faces, torus=test.certificate)
end

# For any certified candidate Euler fixes C once F is known. A branch's
# best possible score requires every remaining orbit, fixing L as well.
function _score(net, objective)
    F, neg_length = objective
    return (; F, C=length(net.out)-length(net.edges)+F, L=-neg_length)
end

function _optimize(universe, orbits, actions, torus_limit, monitor)
    net, rings = universe.net, universe.words
    index = zeros(Int, length(rings))
    active = trues(length(rings))
    best = (0, 0)
    pending = (0, 0)
    witness = nothing
    # A two-disk sphere would repeat the very same lifted ring. Every
    # admissible tile therefore uses at least three sides. Combining
    # 3C ≤ 2F with Euler gives F ≤ 3(E−V), even with divalent vertices.
    max_faces = 3 * (length(net.edges) - length(net.out))
    function search(i, upper, chosen)
        _poll!(monitor)
        chosen <= max_faces || return
        upper > best || return
        _score(net, upper).C >= 1 || return
        if i > length(orbits)
            if -upper[2] < 2 * length(net.edges)
                _count!(monitor, :coverage_rejections)
                return
            end
            candidate = _realize(universe, actions, findall(active), index, torus_limit, monitor)
            isnothing(candidate) && return
            if isnothing(candidate.torus)
                pending = max(pending, upper)
            else
                witness = candidate
                best = upper
            end
            return
        end

        orbit = orbits[i]
        m = length(orbit)
        search(i+1, upper, chosen+m)
        without = (upper[1]-m, upper[2]+m*length(rings[first(orbit)]))
        without > best || return
        active[orbit] .= false
        if _admissible_links(_FaceSet(net, rings[active]); selected=false, monitor)
            search(i+1, without, chosen)
        end
        active[orbit] .= true
        return
    end
    search(1, (length(rings), -sum(length, rings; init=0)), 0)
    bound = max(best, pending)
    score = isnothing(witness) ? nothing : _score(net, best)
    upper_bound = bound == (0,0) ? nothing : _score(net, bound)
    return (; witness, score, upper_bound, unresolved=pending > best)
end

const _TilingScore = @NamedTuple{F::Int, C::Int, L::Int}

"""Outcome, objective bounds and proof data returned by [`tiling_search`](@ref)."""
struct TilingResult{E,C}
    status::Symbol
    scope::Symbol
    score::Union{Nothing,_TilingScore}
    upper_bound::Union{Nothing,_TilingScore}
    complex::Union{Nothing,PeriodicComplex{3}}
    certificate::C
    graph::PeriodicGraph{3}
    supercell::SMatrix{3,3,Int,9}
    symmetries::Vector{_NetSymmetry}
    enumeration::E
    orbits::Vector{Vector{Int}}
end

function Base.show(io::IO, r::TilingResult)
    print(io, "TilingResult(", r.status, ", ", r.scope)
    isnothing(r.score) || print(io, ", score=", r.score)
    r.upper_bound == r.score || print(io, ", upper_bound=", r.upper_bound)
    print(io, ")")
end

"""
    tiling_search(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)

Optimize over fully symmetric strong-ring tilings of a connected simple lift
with faithful crystallographic automorphism group. Work in the intrinsic
primitive cell. Maximize tile count, then minimize total face length.

Return a [`TilingResult`](@ref) with the primitive graph, input supercell, ring decisions,
point symmetries, face orbits, status, score `(F, C, L)`, objective upper bound,
complex and certificate. The complex and certificate are `nothing` if no
feasible tiling has been certified. See the README for witness conventions.

`max_length` restricts the face lengths considered. If the cycle module is
already generated, the scope is global even when a cutoff was requested.
`torus_limit` caps proof rounds per face set. Exhaustion leaves a candidate
unresolved. Both limits default to unrestricted search.
Supply a fresh [`TilingMonitor`](@ref) to collect timings or enforce a cooperative
deadline. Expiry throws [`TilingTimeout`](@ref), never an infeasibility result.

Statuses are `:global_optimum`, `:bounded_optimum`, `:feasible_incumbent`,
`:infeasible` and `:unresolved`. Infeasibility is relative to `scope`.
"""
function tiling_search(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)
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
    tiling_stage!(monitor, :selection)
    result = _optimize(all_faces, orbits, actions, torus_limit, monitor)
    certificate = result.witness
    scope = enumeration.complete ? :global : :bounded
    status = if isnothing(certificate)
        result.unresolved ? :unresolved : :infeasible
    elseif result.unresolved
        :feasible_incumbent
    else
        enumeration.complete ? :global_optimum : :bounded_optimum
    end
    tiling_stage!(monitor, :complex)
    complex = isnothing(certificate) ? nothing : _tiling_complex(certificate.faces, certificate.lift)
    tiling_stage!(monitor, :idle)
    return TilingResult(status, scope, result.score, result.upper_bound, complex, certificate,
                        data.graph, data.supercell, data.symmetries, enumeration, orbits)
end

"""
    natural_tiling(g::PeriodicGraph{3}; max_length=nothing, torus_limit=nothing, monitor=nothing)

Return an optimal strong-ring tiling as a primitive `PeriodicComplex{3}`
with ranks 1–4 for vertices, edges, faces and tiles. This uses the strong-ring
objective of [`tiling_search`](@ref), which can differ from the conventional
natural tiling. Throw if no optimum is certified within the requested scope.
"""
function natural_tiling(g::PeriodicGraph{3}; kwargs...)
    result = tiling_search(g; kwargs...)
    if result.status == :infeasible
        throw(ArgumentError("no admissible strong-ring tiling in the $(result.scope) search"))
    elseif result.status in (:unresolved, :feasible_incumbent)
        error("optimality unresolved, use tiling_search to inspect the proof bounds")
    end
    return result.complex
end
