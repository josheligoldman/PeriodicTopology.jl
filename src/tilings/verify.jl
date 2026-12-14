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

"""
    verify_tiling(g::PeriodicGraph{3}, result; monitor=nothing)

Replay a feasibility certificate from [`tiling_search`](@ref) on the input
graph. Recompute all incidence and symmetry data from the selected boundary
words and edge rotations, and replay the marked-torus proof. Verifies the
complex and its score. Optimality requires the full search.
"""
function verify_tiling(g::PeriodicGraph{3}, result::TilingResult; monitor=nothing)
    tiling_stage!(monitor, :verification)
    valid = _verify_tiling(g, result, monitor)
    tiling_stage!(monitor, :idle)
    return valid
end

function _verify_tiling(g, result, monitor)
    witness = result.certificate
    isnothing(witness) && return false
    data = _tiling_symmetry(g, monitor)
    data.graph == result.graph && data.supercell == result.supercell || return false
    net = _VoltageGraph(data.graph)
    words = witness.faces.words
    !isempty(words) && allunique(words) && all(!isempty, words) || return false
    rings = _strong_rings(net, maximum(length, words), monitor).rings
    issubset(words, rings) || return false
    selected = Set(words)
    actions = _face_actions(_FaceSet(net, rings), data.symmetries, monitor)
    for a in actions, (i, word) in enumerate(rings)
        word in selected && !(rings[a.faces[i].face] in selected) && return false
    end

    faces = _FaceSet(net, words)
    _possible_links(faces; require_planar=true) || return false
    succ = witness.successor
    _valid_rotations(faces, succ) || return false
    actions = _face_actions(faces, data.symmetries, monitor)
    all(a -> _preserves_sectors(a, faces.occurrences, succ), actions) || return false
    links = _spherical_links(faces, succ, invperm(succ))
    isnothing(links) && return false
    cells = _reconstruct(faces, actions, succ, links)
    isnothing(cells) && return false
    _verify_torus_certificate(net, words, witness.torus, monitor) || return false
    score = (; F=length(words), C=length(cells.lift.tiles), L=sum(length, words))
    return score == result.score && _tiling_complex(faces, cells.lift) == result.complex
end
