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

_symmetry_data(s) = (s.image, s.shifts, s.basis)
_action_data(a) = (_symmetry_data(a.symmetry), a.orientation, a.edges, a.faces, a.occurrences)

# Rebuild the signed shifts and incidences from the catalogue before
# comparing the supplied order and lifted cells.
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
    return !isnothing(w.torus) && w.torus.method == :cayley &&
           _verify_torus_certificate(net, w.faces.words, w.torus, monitor)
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
recompute the scores, including any higher-moment comparison. Exhaustion of
alternatives requires the search.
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
        (; n_mean, n_variance, moment_order, moment_coefficients) = result.statistics
        n_variance isa Int && n <= n_variance <= n_mean || return false
        if n_variance == 1
            isnothing(moment_coefficients) && isnothing(moment_order) || return false
        elseif n == 1
            moment_order isa Int && 3 <= moment_order <= size(model.factor, 1) || return false
        else
            isnothing(moment_order) || return false
        end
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
            (; μ, ν, A) = _resistance_scores(model, w, monitor)
            result.score == (; T, μ, ν) || return false
            if n_variance > 1
                _moment_coefficients!(A, monitor) == moment_coefficients || return false
            end
        end
        return true
    end
end
