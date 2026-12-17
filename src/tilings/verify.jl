# Check a cyclic permutation on each edge's occurrences without searching.
function _valid_rotations(faces, succ)
    length(succ) == length(faces.occurrences) && isperm(succ) || return false
    for (e, ids) in enumerate(faces.incident)
        r = first(ids)
        for i in eachindex(ids)
            abs(faces.occurrences[r].edge) == e || return false
            r = succ[r]
            (r == first(ids)) == (i == length(ids)) || return false
        end
    end
    return true
end

function _preserves_sectors(action, occurrences, succ)
    for (r, q) in enumerate(succ)
        e = abs(occurrences[r].edge)
        x, y = action.occurrences[r], action.occurrences[q]
        if action.orientation * sign(action.edges[e]) < 0
            x, y = y, x
        end
        succ[x] == y || return false
    end
    return true
end

# Independent of the fast region scan. Group polygons by the lifted tile
# vertex and sum their regular angles as exact rational fractions of π.
function _replay_caps(faces, lift, monitor)
    capped = falses(length(faces.words))
    angles = [1 - 2//length(word) for word in faces.words]
    for tile in lift.tiles
        _poll!(monitor)
        sums = Dict{_LiftedVertex,Rational{BigInt}}()
        for side in tile
            z = last(lift.location[side])
            for i in faces.ranges[abs(side)]
                _poll!(monitor)
                vertex = _rim_vertex(faces.net, faces.occurrences[i], z)
                sums[vertex] = get(sums, vertex, 0) + angles[abs(side)]
            end
        end
        for side in tile
            f = abs(side)
            z = last(lift.location[side])
            capped[f] |= all(faces.ranges[f]) do i
                vertex = _rim_vertex(faces.net, faces.occurrences[i], z)
                sums[vertex] - angles[f] < 1
            end
        end
    end
    return capped
end

_symmetry_data(s) = (s.image, s.shifts, s.basis)
_action_data(a) = (_symmetry_data(a.symmetry), a.orientation, a.edges, a.faces, a.occurrences)

# Rebuild all derived data, including the signed shifts, before using any
# supplied side or corner information to validate a coarsening.
function _replay_cells(cat, w, monitor)
    ids = w.ids
    isempty(ids) && return false
    all(i -> i in eachindex(cat.family), ids) || return false
    ids == _face_ids(cat, _mask(cat, ids)) || return false
    faces, actions = _restriction(cat, ids)
    original = w.faces
    original.words == faces.words && original.net.graph == faces.net.graph || return false
    original.occurrences == faces.occurrences && original.incident == faces.incident &&
        original.ranges == faces.ranges && original.corners == faces.corners || return false
    _action_data.(w.actions) == _action_data.(actions) || return false
    _admissible_links(faces; selected=true, monitor) || return false
    succ = w.successor
    _valid_rotations(faces, succ) || return false
    all(a -> _preserves_sectors(a, faces.occurrences, succ), actions) || return false
    links = _spherical_links(faces, succ, invperm(succ))
    links == w.links || return false
    cells = _reconstruct(faces, actions, succ, links)
    return !isnothing(cells) && cells.lift == w.lift && cells.spheres == w.spheres &&
           cells.tile_maps == w.tile_maps
end

function _positive_proof(w, net, monitor)
    # _verify_torus_certificate also accepts valid *negative* proofs.
    return isnothing(w.ancestor) && !any(w.removed) && !isnothing(w.torus) &&
           w.torus.method == :cayley &&
           _verify_torus_certificate(net, w.faces.words, w.torus, monitor)
end

function _replay_marking(cat, w, ancestors, monitor)
    length(w.removed) == length(cat.orbits) || return false
    ancestor = w.ancestor
    net = cat.universe.net
    isnothing(ancestor) && return _positive_proof(w, net, monitor)
    isnothing(w.torus) && any(w.removed) || return false
    if !haskey(ancestors, ancestor)
        length(ancestor.removed) == length(cat.orbits) || return false
        _replay_cells(cat, ancestor, monitor) || return false
        _positive_proof(ancestor, net, monitor) || return false
        ancestors[ancestor] = _coarsening(ancestor, cat.family, monitor)
    end
    before = _mask(cat, ancestor.ids)
    after = _mask(cat, w.ids)
    any(after .& w.removed) && return false
    before == (after .| w.removed) || return false
    _deletable(ancestors[ancestor], w.removed, monitor) || return false
    inherited = _restrict_order(ancestor, w.faces, w.ids, monitor)
    _valid_rotations(w.faces, inherited) || return false
    all(a -> _preserves_sectors(a, w.faces.occurrences, inherited), w.actions) || return false
    links = _spherical_links(w.faces, inherited, invperm(inherited))
    return !isnothing(links) && !isnothing(_reconstruct(w.faces, w.actions, inherited, links))
end

"""
    verify_tiling(g::PeriodicGraph{3}, result; monitor=nothing)

Replay each cap tiling, positive marking proof, eligibility, score and
distinctness without searching. Optimality and tie completeness require search.
"""
function verify_tiling(g::PeriodicGraph{3}, result::CapTilingResult; monitor=nothing)
    return _during(monitor, :verification) do
        _verify_tiling(g, result, monitor)
    end
end

function _verify_tiling(g, result, monitor)
    isempty(result.solutions) && return false
    cat = _replay_catalogue(g, result, monitor)
    isnothing(cat) && return false
    orbits = cat.orbits
    ancestors = IdDict{Any,_Coarsening}()
    seen = Set{Vector{Vector{Tuple{Int,_Offset}}}}()
    for solution in result.solutions
        _poll!(monitor)
        w = solution.certificate
        _replay_cells(cat, w, monitor) || return false
        _replay_marking(cat, w, ancestors, monitor) || return false
        result.score == (; F=length(w.ids), C=length(w.lift.tiles)) || return false
        _tiling_complex(w.faces, w.lift) == solution.complex || return false
        capped = _replay_caps(w.faces, w.lift, monitor)
        capped == w.capped || return false
        if any(capped)
            cache = _coarsening(w, cat.family, monitor)
            removed = falses(length(orbits))
            for o in unique(cat.family[w.ids[capped]])
                removed[o] = true
                _deletable(cache, removed, monitor) && return false
                removed[o] = false
            end
        end
        key = _boundary_key(w, monitor)
        key in seen && return false
        push!(seen, key)
    end
    return true
end

function _replay_catalogue(g, result, monitor)
    data = _tiling_symmetry(g, monitor)
    data.graph == result.graph && data.supercell == result.supercell || return nothing
    _symmetry_data.(data.symmetries) == _symmetry_data.(result.symmetries) || return nothing
    net = _VoltageGraph(data.graph)
    enumeration = _strong_rings(net, result.enumeration.bound, monitor)
    enumeration == result.enumeration || return nothing
    result.scope == (enumeration.complete ? :global : :bounded) || return nothing
    universe = _FaceSet(net, enumeration.rings)
    actions = _face_actions(universe, data.symmetries, monitor)
    orbits = _face_orbits(enumeration.rings, actions)
    orbits == result.orbits || return nothing
    return _Catalogue(universe, actions, orbits, monitor)
end

"""
    verify_tiling(g::PeriodicGraph{3}, result::TilingResult; monitor=nothing)

Replay the structural and marking proofs, check boundary distinctness and
recompute all three scores. Exhaustion of alternatives requires the search.
"""
function verify_tiling(g::PeriodicGraph{3}, result::TilingResult; monitor=nothing)
    return _during(monitor, :verification) do
        result.complete && result.scope == :global || return false
        n = length(result.solutions)
        n > 0 && n == result.statistics.n_found || return false
        result.status == (n == 1 ? :unique : :multiple) || return false
        cat = _replay_catalogue(g, result, monitor)
        isnothing(cat) && return false
        model = _resistance_model(cat.universe.net, monitor)
        seen = Set{_BoundaryKey}()
        for solution in result.solutions
            w = solution.certificate
            _replay_cells(cat, w, monitor) || return false
            _positive_proof(w, cat.universe.net, monitor) || return false
            _tiling_complex(w.faces, w.lift) == solution.complex || return false
            key = _boundary_key(w, monitor)
            key in seen && return false
            push!(seen, key)
            T = length(w.lift.tiles)
            T == result.upper_bound || return false
            result.score == (; T, _resistance_scores(model, w, monitor)...) || return false
        end
        return true
    end
end
