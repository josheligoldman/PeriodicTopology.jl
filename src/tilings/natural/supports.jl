# An absent family is undecided. A close excludes extensions, whereas a
# requirement must be hit by every basic support in the whole catalogue.
_support_decision(decision, reason; members=Int[], witness=nothing) =
    (; decision, reason, members, witness)

# Every basic link must cross this cut, even if we first remove a specified
# articulation. Include every family carrying a crossing arc, preserving
# multiplicity in the link itself and deduplicating only the family IDs.
function _link_cut(cat, v, index, component, removed=0)
    universe = cat.universe
    inside = falses(length(universe.net.out[v]))
    inside[component] .= true
    repairs = falses(length(cat.orbits))
    for (a, b) in universe.corners[v]
        i = index[_germ_id(_germ(universe, a))]
        j = index[_germ_id(_germ(universe, b))]
        (i == removed || j == removed || inside[i] == inside[j]) && continue
        repairs[cat.family[universe.occurrences[abs(a)].face]] = true
    end
    return findall(repairs)
end

function _link_requirement(cat, mask, faces, monitor)
    e = findfirst(ids -> length(ids) < 2, faces.incident)
    if !isnothing(e)
        _count!(monitor, :coverage_rejections)
        universe = cat.universe
        incident = falses(length(mask))
        for i in universe.incident[e]
            incident[cat.family[universe.occurrences[i].face]] = true
        end
        # If one family is already incident it cannot repair its own deficit.
        return _support_decision(:require, :coverage; members=findall(incident .& .!mask))
    end
    index = zeros(Int, 2 * length(faces.incident))
    for v in eachindex(faces.net.out)
        _poll!(monitor)
        link = _simple_link(faces, v, index)
        components = Graphs.connected_components(link)
        if length(components) > 1
            _count!(monitor, :disconnected_rejections)
            members = _link_cut(cat, v, index, first(components))
            return _support_decision(:require, :disconnected; members)
        end
        cuts = Graphs.articulation(link)
        if !isempty(cuts)
            _count!(monitor, :articulation_rejections)
            cut = first(cuts)
            rest, original = Graphs.induced_subgraph(link, filter(!=(cut), vertices(link)))
            component = original[first(Graphs.connected_components(rest))]
            members = _link_cut(cat, v, index, component, cut)
            return _support_decision(:require, :articulation; members)
        end
    end
    error("uncovered link without a coverage, connectivity or articulation defect")
end

# Packed edge parities give redundant coordinates for the chord kernel.
# The three area rows use a fixed axis path for each positive dart and
# its reverse for a negative dart. Changing to tree gauge and choosing
# different central lifts of chord generators adds linear combinations of
# the edge rows, so the augmented column dependencies are unchanged.
function _rank_requirement(cat, ids, monitor)
    net = cat.universe.net
    q = count(!, net.tree)
    basis = Vector{Vector{UInt64}}(undef, length(net.edges) + 3)
    function reduce_column(f)
        col = copy(cat.columns[f])
        for i in eachindex(col)
            bits = col[i]
            while !iszero(bits)
                offset = trailing_zeros(bits)
                pivot = 64(i-1) + offset + 1
                if isassigned(basis, pivot)
                    for j in i:length(col)
                        col[j] ⊻= basis[pivot][j]
                    end
                end
                # Skip free bits, but continue eliminating later pivots.
                # The residual must be a linear function of the column.
                bits = col[i] & (typemax(UInt64) << (offset+1))
            end
        end
        return col
    end

    rank = 0
    for f in ids
        _poll!(monitor)
        col = reduce_column(f)
        i = findfirst(!iszero, col)
        isnothing(i) && continue
        basis[64(i-1) + trailing_zeros(col[i]) + 1] = col
        rank += 1
        rank == q && return nothing
    end
    # Choose one residual bit that is nonzero somewhere on the catalogue.
    # The selected columns vanish there, and every spanning set must hit it.
    repairs = falses(length(cat.orbits))
    word, bit = 0, UInt64(0)
    for f in eachindex(cat.columns)
        _poll!(monitor)
        col = reduce_column(f)
        if iszero(word)
            i = findfirst(!iszero, col)
            isnothing(i) && continue
            word, bit = i, UInt64(1) << trailing_zeros(col[i])
        end
        !iszero(col[word] & bit) && (repairs[cat.family[f]] = true)
    end
    return findall(repairs)  # Empty if the entire catalogue is deficient.
end

# Integral column operations put the matrix into triangular form. Once
# earlier pivots are units, the remaining columns must generate a unit
# in the next row. Testing only binary rank would miss odd torsion.
function _spans_integer_lattice!(cols, monitor)
    for i in eachindex(first(cols))
        _poll!(monitor)
        for j in i+1:length(cols)
            x, y = cols[i], cols[j]
            a, b = x[i], y[i]
            iszero(b) && continue
            if isone(abs(a))
                cols[j] = y - (a*b)*x
            else
                d, u, v = gcdx(a, b)
                cols[i] = u*x + v*y
                cols[j] = div(a, d)*y - div(b, d)*x
            end
        end
        isone(abs(cols[i][i])) || return false
    end
    return true
end

# Chord words lifting a lattice basis split the surjective gain map.
# The relators span its integral kernel iff they and this section span Z^q.
function _marked_abelianization(net, words, monitor)
    chords = findall(!, net.tree)
    q = length(chords)
    q == 3 && return true
    length(words) + 3 >= q || return false
    units = _unit_words(chords, _ring_coordinates(net), monitor)
    index = zeros(Int, length(net.edges))
    index[chords] = eachindex(chords)
    function exponents(word)
        col = zeros(BigInt, q)
        for id in word
            i = index[abs(id)]
            iszero(i) || (col[i] += sign(id))
        end
        return col
    end
    cols = [exponents(w) for w in Iterators.flatten((units, words))]
    return _spans_integer_lattice!(cols, monitor)
end

# Orbit closure concerns the faces only. The identity action retains
# synchronization across edge ends without imposing point symmetry.
function _ordinary_shells(faces, actions, monitor)
    ordinary = _ordinary_actions(actions)
    order = _during(monitor, :rotations) do
        _rotation(faces, ordinary, monitor)
    end
    isnothing(order) && return :orders, nothing
    geometry = _during(monitor, :reconstruction) do
        _reconstruct(faces, ordinary, order.succ, order.links)
    end
    isnothing(geometry) && return :shells, nothing
    return :ok, geometry
end

function _classify_support(cat, mask::BitVector, torus_limit, monitor)
    net = cat.universe.net
    ids = _face_ids(cat, mask)
    length(ids) > 3 * (length(net.edges) - length(net.out)) &&
        return _support_decision(:close, :capacity)

    faces = _FaceSet(net, cat.universe.words[ids])
    links = _link_predicates(faces, monitor)
    links.planar || return _support_decision(:close, :nonplanar)
    links.covered || return _link_requirement(cat, mask, faces, monitor)
    members = _rank_requirement(cat, ids, monitor)
    if !isnothing(members)
        _count!(monitor, :rank_rejections)
        return _support_decision(:require, :rank; members)
    end

    actions = _restrict_actions(cat.universe, cat.actions, faces, ids, cat.index)
    reason, geometry = _ordinary_shells(faces, actions, monitor)
    if reason == :orders
        _count!(monitor, :rotation_rejections)
        return _support_decision(:close, reason)
    elseif reason == :shells
        # This compatible order would refine any basic subset. Its failed
        # reconstruction therefore rules out subsets, not extensions.
        _count!(monitor, :reconstruction_rejections)
        return _support_decision(:require, reason; members=findall(!, mask))
    end

    # Full augmented rank implies that the marked group would be unchanged
    # in any basic extension. A negative certificate now closes the branch.
    _count!(monitor, :group_calls)
    proof = _during(monitor, :torus) do
        _marked_abelianization(net, faces.words, monitor) || return nothing
        _torus_test(net, faces.words; limit=torus_limit, monitor)
    end
    isnothing(proof) && return _support_decision(:close, :abelianization)
    proof.status == :unknown && return _support_decision(:pending, :torus)
    proof.status == :no && return _support_decision(:close, :torus)
    witness = (; faces, ids, geometry, torus=proof.certificate, actions)
    return _support_decision(:accept, :basic; witness)
end

# A shrink probe must rule out *every subset* of the enlarged complement.
# Nonplanarity and order incompatibility alone are useless in this direction.
function _no_basic_subset(cat, mask, monitor)
    ids = _face_ids(cat, mask)
    _full_rank(cat, ids, monitor) || return true
    faces = _FaceSet(cat.universe.net, cat.universe.words[ids])
    _admissible_links(faces; selected=false, monitor) || return true
    _link_predicates(faces, monitor).planar || return false
    actions = _restrict_actions(cat.universe, cat.actions, faces, ids, cat.index)
    reason, _ = _ordinary_shells(faces, actions, monitor)
    return reason == :shells
end

function _shrink_requirement(cat, members, monitor)
    complement = trues(length(cat.orbits))
    complement[members] .= false
    for o in members
        _poll!(monitor)
        _count!(monitor, :shrink_probes)
        complement[o] = true
        _no_basic_subset(cat, complement, monitor) || (complement[o] = false)
    end
    return findall(!, complement)
end
