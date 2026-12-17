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
    # This bound closes descendants only after compatibility is proved.
    length(ids) > 3 * (length(faces.net.edges) - length(faces.net.out)) && return :invalid
    cells = _cells(faces, actions, state.first.succ, state.first.links, m)
    if isnothing(cells)
        _count!(m, :reconstruction_rejections)
        return :invalid
    end
    _count!(m, :group_calls)
    proof = _during(m, :torus) do
        _marked_abelianization(faces.net, faces.words, m) || return nothing
        _torus_test(faces.net, faces.words; limit=ctx.limit, monitor=m)
    end
    isnothing(proof) && return :invalid
    proof.status == :unknown && return :unknown
    proof.status == :no && return :invalid
    return (; cells..., actions, faces, ids, torus=proof.certificate,
            ancestor=nothing, removed=falses(length(mask)))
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

function _validate_limits(max_length, torus_limit)
    if !isnothing(max_length)
        max_length isa Int && max_length >= 3 || throw(ArgumentError("max_length must be at least 3"))
    end
    if !isnothing(torus_limit)
        torus_limit isa Integer && torus_limit >= 0 || throw(ArgumentError("invalid torus_limit"))
    end
    return nothing
end
