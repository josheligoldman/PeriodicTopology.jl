# Independent of the net-wide classifier. Inside a verified tiling, the
# dual forest and lifted corner criterion decide which deletions are legal.
# Enumerate minimal retained sets to check that no root comparison is missing.
function _contained_roots(cat, w, monitor)
    cache = _coarsening(_flat(w), cat.family, monitor)
    present = _mask(cat, w.ids)
    active = findall(present)
    function removable(local_mask)
        removed = falses(length(present))
        removed[active] = local_mask
        return _deletable(cache, removed, monitor)
    end
    roots = Vector{Int}[]
    _traverse!(_Requirements(length(active)), monitor) do keep
        if removable(.!keep)
            mask = falses(length(present))
            mask[active] = keep
            push!(roots, _face_ids(cat, mask))
            return nothing
        end
        edge = _shrink(probe -> !removable(probe), .!keep, monitor)
        return count(!, keep), edge
    end
    return roots
end

_loss_data(l) = ((_placement_key(l.loser), l.loser.side),
                 (_placement_key(l.rival), l.rival.side), l.lengths, l.intersections)

function _replay_natural(cat, solution, monitor)
    w = solution.certificate
    _replay_cells(cat, _flat(w), monitor) || return false
    _locally_strong(w.faces, w.geometry.lift) || return false
    _tiling_complex(w.faces, w.geometry.lift) == solution.complex || return false

    # A proof on a contained root suffices, since every extra relator has
    # zero gain. Rebuild its presentation before accepting the proof.
    issubset(w.proof_ids, w.ids) && w.torus.method == :cayley || return false
    _verify_torus_certificate(w.faces.net, cat.universe.words[w.proof_ids],
                              w.torus, monitor) || return false
    terminal = _cut_choices(cat, w, monitor)
    isempty(terminal.survivors) || return false
    _loss_data.(terminal.losses) == _loss_data.(w.losses) || return false

    roots = _contained_roots(cat, w, monitor)
    w.proof_ids in roots || return false
    sort(roots) == sort([h.ids for h in w.history]) || return false
    for h in w.history
        isnothing(h.loss) || return false
        _parent_comparison(cat, w, h.ids, monitor) == h || return false
    end
    return true
end

"""
    verify_tiling(g::PeriodicGraph{3}, result::NaturalTilingResult; monitor=nothing)

Replay the returned marked solutions within the recorded catalogue. Rebuild
the rings and actions, verify the inherited marking, terminal rule and all
contained roots independently of support selection. Returns false for an
empty collection. Exhaustiveness and uniqueness still require search.
"""
function verify_tiling(g::PeriodicGraph{3}, result::NaturalTilingResult; monitor=nothing)
    return _during(monitor, :verification) do
        isempty(result.solutions) && return false
        data = _tiling_symmetry(g, monitor)
        data.graph == result.graph && data.supercell == result.supercell || return false
        _symmetry_data.(data.symmetries) == _symmetry_data.(result.symmetries) || return false
        enumeration = result.enumeration
        isnothing(enumeration) && return false
        result.scope == (enumeration.complete ? :global : :bounded) || return false
        limit = enumeration.complete ? nothing : enumeration.bound
        _natural_rings(_VoltageGraph(data.graph), limit, monitor) == enumeration || return false
        cat = _natural_catalogue(data.graph, data.symmetries, enumeration, monitor)
        cat.orbits == result.orbits || return false
        seen = Set{Vector{Vector{Tuple{Int,_Offset}}}}()
        for solution in result.solutions
            _poll!(monitor)
            _replay_natural(cat, solution, monitor) || return false
            key = _marked_key(solution.certificate, monitor)
            key in seen && return false
            push!(seen, key)
        end
        return true
    end
end
