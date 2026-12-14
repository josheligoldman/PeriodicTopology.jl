# Contract the lifted copies of the quotient tree. This is injective on finite
# cycles: a cycle supported entirely in a forest is zero. Each remaining edge
# is a generator, based at the root, with the following translation.
function _chord_voltages(net)
    shifts = [sum(id -> _step(net, id)[3], path; init=zero(_Offset)) for path in net.paths]
    return [shifts[e.src] + e.dst.ofs - shifts[e.dst.v] for e in net.edges]
end

# The choice of monomial variables is free. Use a lattice frame built from
# the chords so that a shear of the input cell does not turn a single
# generator into a long path or make the Gröbner exponents enormous.
function _ring_coordinates(net)
    voltage = _chord_voltages(net)
    frame = _canonical_basis(filter(!iszero, voltage))
    isone(abs(det(frame))) || throw(ArgumentError("disconnected voltage lift"))
    inverse = inv(frame)
    return [_Offset(inverse * t) for t in voltage]
end

const _UNIT_STEPS = (SA[1,0,0], SA[0,1,0], SA[0,0,1])

# A spanning tree in the Cayley graph gives short words for a lattice basis.
# The lift is connected, so each unit vector is reached at finite depth.
function _unit_words(chords, voltage, monitor)
    queue = [zero(_Offset)]
    incoming = Dict(zero(_Offset) => 0)
    for z in queue
        _poll!(monitor)
        all(t -> haskey(incoming, t), _UNIT_STEPS) && break
        for i in chords, s in (-1, 1)
            y = z + s * voltage[i]
            haskey(incoming, y) && continue
            incoming[y] = s * i
            push!(queue, y)
        end
    end
    return map(_UNIT_STEPS) do z
        word = Int[]
        while !iszero(z)
            id = incoming[z]
            push!(word, id)
            z -= sign(id) * voltage[abs(id)]
        end
        reverse!(word)
    end
end

# A finite presentation of the deck group. The relators express every chord
# in three unit words, and make those words commute. The resulting group maps
# isomorphically onto Z^3, so the relators normally generate the voltage kernel.
# Consequently their translates span *all* finite lifted cycles over F₂:
# a conjugating path cancels against its reverse, leaving only a translation.
function _voltage_relators(net::_VoltageGraph, voltage=_ring_coordinates(net), monitor=nothing)
    chords = findall(!, net.tree)
    units = _unit_words(chords, voltage, monitor)
    relations = [[units[i]; units[j]; -reverse(units[i]); -reverse(units[j])]
                 for i in 1:2 for j in i+1:3]
    for id in chords
        word = [-id]
        for (n, unit) in zip(voltage[id], units)
            step = n > 0 ? unit : -reverse(unit)
            for _ in 1:abs(n)
                append!(word, step)
            end
        end
        length(word) == 2 && last(word) == id && continue
        push!(relations, word)
    end
    return relations
end

# A term is a physical edge, i.e. one module component at one monomial.
# Positive and negative exponents denote the x and y variables respectively.
# We always divide out xᵢyᵢ - 1 immediately, so only three exponents are stored.
struct _RingTerm
    edge::Int
    power::_Offset
end
const _Chain = Set{_RingTerm}

function _toggle!(chain, term)
    term in chain ? delete!(chain, term) : push!(chain, term)
end

function _chain(net, voltage, word)
    chain = _Chain()
    z = zero(_Offset)
    for id in word
        i = abs(id)
        net.tree[i] && continue
        t = voltage[i]
        _toggle!(chain, _RingTerm(i, id > 0 ? z : z - t))
        z += sign(id) * t
    end
    iszero(z) || error("ring with nonzero voltage")
    return chain
end

function _add_translate!(chain, generator, shift)
    for term in generator
        _toggle!(chain, _RingTerm(term.edge, term.power + shift))
    end
    return chain
end

# Graded order in six variables, breaking ties by exponent differences,
# then component. These keys uniquely distinguish all reduced monomials.
_term_order(t) = (sum(abs, t.power), Tuple(t.power), t.edge)
_leading(chain) = argmax(_term_order, chain)
_divides(x, y) = sum(abs, x) + sum(abs, y - x) == sum(abs, y)

# A module Gröbner basis, indexed by the component of its leading term.
# For membership or Buchberger insertion, division may stop as soon as the
# leading term is irreducible. No lower term could cancel it.
const _ChainBasis = Vector{Vector{Tuple{_Offset,_Chain}}}

function _reduce_chain!(basis::_ChainBasis, chain::_Chain, monitor=nothing)
    while !isempty(chain)
        _poll!(monitor)
        lead = _leading(chain)
        rows = basis[lead.edge]
        i = findfirst(row -> _divides(row[1], lead.power), rows)
        isnothing(i) && break
        power, generator = rows[i]
        _add_translate!(chain, generator, lead.power - power)
    end
    return chain
end

# Buchberger completion in F₂[x₁,y₁,...,x₃,y₃]^E. Include critical pairs
# with the inverse relations too: their reduced S-polynomial is a single
# translate. When the leading exponent is zero this pair reduces trivially.
function _complete_basis!(basis::_ChainBasis, generators, monitor=nothing)
    queue = copy(generators)
    for chain in queue
        isempty(_reduce_chain!(basis, chain, monitor)) && continue
        lead = _leading(chain)
        x = lead.power
        for (s, step) in zip(sign.(x), _UNIT_STEPS)
            iszero(s) && continue
            push!(queue, _add_translate!(_Chain(), chain, -s * step))
        end
        rows = basis[lead.edge]
        for (y, other) in rows
            _poll!(monitor)
            # LCM in the six-variable ring, evaluated modulo xᵢyᵢ - 1.
            z = max.(x, y, 0) + min.(x, y, 0)
            pair = _add_translate!(_Chain(), chain, z - x)
            _add_translate!(pair, other, z - y)
            push!(queue, pair)
        end
        push!(rows, (x, chain))
    end
    return basis
end

# Distances from each vertex representative to a lifted ball. Translation
# then gives every distance needed to test isometry of a candidate cycle.
function _ring_distances(net, radius, monitor=nothing)
    return map(eachindex(net.out)) do root
        queue = [(root, zero(_Offset))]
        dist = Dict(first(queue) => 0)
        for (u, z) in queue
            _poll!(monitor)
            d = dist[(u, z)]
            d == radius && break
            for id in net.out[u]
                _, v, t = _step(net, id)
                y = (v, z + t)
                haskey(dist, y) && continue
                dist[y] = d + 1
                push!(queue, y)
            end
        end
        dist
    end
end

# A shortcut splits a cycle into shorter cycles. Hence only isometric cycles
# can be strong. Test each newly added vertex against the entire prefix;
# this also forbids a repeated lifted vertex before closure.
function _isometric_rings(net, n, distances, monitor=nothing)
    rings = Vector{Int}[]
    path = Vector{Tuple{Int,_Offset}}(undef, n)
    word = Vector{Int}(undef, n)
    function extend(k)
        _poll!(monitor)
        u, z = path[k]
        for id in net.out[u]
            abs(id) < word[1] && continue
            _, v, t = _step(net, id)
            y = (v, z + t)
            word[k] = id
            if k == n
                y == path[1] && _ring_key(word) == word && push!(rings, copy(word))
                continue
            end
            isometric = true
            for j in 1:k-1
                w, b = path[j]
                d = k + 1 - j
                if get(distances[w], (v, y[2] - b), -1) != min(d, n - d)
                    isometric = false
                    break
                end
            end
            isometric || continue
            path[k+1] = y
            extend(k + 1)
        end
    end
    for (i, e) in enumerate(net.edges)
        word[1] = i
        path[1] = (e.src, zero(_Offset))
        path[2] = (e.dst.v, e.dst.ofs)
        extend(2)
    end
    return rings
end

function _strong_rings(net::_VoltageGraph, max_length::Union{Int,Nothing}, monitor=nothing)
    voltage = _ring_coordinates(net)
    relators = [_chain(net, voltage, word) for word in _voltage_relators(net, voltage, monitor)]
    basis = [Tuple{_Offset,_Chain}[] for _ in net.edges]
    rings = Vector{Int}[]
    decisions = @NamedTuple{boundary::Vector{Int}, strong::Bool}[]
    bound = 2
    complete = false
    while isnothing(max_length) || bound < max_length
        bound += 1
        distances = _ring_distances(net, bound ÷ 2, monitor)
        batch = _Chain[]
        for boundary in _isometric_rings(net, bound, distances, monitor)
            chain = _chain(net, voltage, boundary)
            strong = !isempty(_reduce_chain!(basis, chain, monitor))
            push!(decisions, (; boundary, strong))
            strong || continue
            push!(rings, boundary)
            push!(batch, chain)
        end
        isempty(batch) && continue
        # Equal-length cycles must all be classified against the old basis.
        _complete_basis!(basis, batch, monitor)
        # This stopping test gives a certified bound. Each finite relator
        # splits into simple cycles, so all will eventually reduce to zero.
        filter!(r -> !isempty(_reduce_chain!(basis, r, monitor)), relators)
        if isempty(relators)
            complete = true
            break
        end
    end
    return (; rings, complete, bound, decisions)
end
