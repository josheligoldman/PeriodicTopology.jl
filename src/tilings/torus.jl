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

# The input to this test is already a closed connected three-manifold.
# Its fundamental group has one generator per non-tree edge and one relation
# per face. The voltage marking is onto Z³ by connectivity of the lift. To
# prove injectivity we must kill every normal generator of its kernel in π₁
# itself. A closed 3-manifold with π₁ ≅ Z³ is T³. For this classification
# and residual finiteness see Aschenbrenner–Friedl–Wilton, 3-Manifold Groups,
# Table 2 and p. 42, https://arxiv.org/pdf/1205.0202.
function _torus_presentation(net, faces)
    chords = findall(!, net.tree)
    index = zeros(Int, length(net.tree))
    index[chords] = eachindex(chords)
    voltage = _chord_voltages(net)
    function collapse(word)
        z = sum(id -> sign(id) * voltage[abs(id)], word; init=zero(_Offset))
        iszero(z) || throw(ArgumentError("nonzero voltage around a face"))
        letters = Int[]
        for id in word
            g = sign(id) * index[abs(id)]
            iszero(g) && continue
            if !isempty(letters) && last(letters) == -g
                pop!(letters)
            else
                push!(letters, g)
            end
        end
        return isempty(letters) ? letters : _ring_key(letters)
    end
    relators = unique(collapse.(faces))
    kernel = unique(collapse.(_voltage_relators(net)))
    return (; chords, relators, kernel)
end

# A partial right Cayley graph. Each vertex is a word reached from vertex 1.
# The two slots for each generator are inverse transitions. Coincident
# vertices are merged only when forced by a relator or by determinism.
mutable struct _CayleyGraph
    rows::Vector{Vector{Int}}
    parent::Vector{Int}
    cursor::Int
end
_CayleyGraph(n::Int) = _CayleyGraph([zeros(Int, 2n)], [1], 1)

function _word_root(graph, u)
    while graph.parent[u] != u
        graph.parent[u] = graph.parent[graph.parent[u]]
        u = graph.parent[u]
    end
    return u
end

function _follow!(graph, u, word)
    u = _word_root(graph, u)
    for g in word
        slot = 2abs(g) - (g > 0)
        row = graph.rows[u]
        if iszero(row[slot])
            v = length(graph.rows) + 1
            push!(graph.rows, zeros(Int, length(row)))
            push!(graph.parent, v)
            row[slot] = v
            graph.rows[v][slot + sign(g)] = u
        end
        u = _word_root(graph, row[slot])
    end
    return u
end

function _identify!(graph, u, v, monitor=nothing)
    pending = [(u, v)]
    while !isempty(pending)
        _poll!(monitor)
        a, b = pop!(pending)
        i, j = minmax(_word_root(graph, a), _word_root(graph, b))
        i == j && continue
        graph.parent[j] = i
        left, right = graph.rows[i], graph.rows[j]
        for k in eachindex(left)
            iszero(right[k]) && continue
            if iszero(left[k])
                left[k] = right[k]
            else
                push!(pending, (left[k], right[k]))
            end
        end
    end
end

# In the limit every vertex has every transition, and every relator loops
# at every vertex. Hence π₁ acts on the limit. Any word trivial in π₁ must
# return to 1 there, so its endpoint is identified with 1 at a finite stage.
function _prove_step!(graph, presentation, monitor=nothing)
    while graph.cursor <= length(graph.rows)
        u = graph.cursor
        graph.cursor += 1
        _word_root(graph, u) == u || continue
        for r in presentation.relators
            _poll!(monitor)
            _identify!(graph, u, _follow!(graph, u, r), monitor)
        end
        for i in eachindex(presentation.chords)
            _follow!(graph, u, (i,))
            _follow!(graph, u, (-i,))
        end
        break
    end
    return all(w -> _follow!(graph, 1, w) == 1, presentation.kernel)
end

# Compact 3-manifold groups are residually finite.
# A surviving kernel word therefore moves a point in some finite permutation
# action. Enumerate tuples of permutations in increasing degree.
function _next_action!(images)
    for p in images
        i = findlast(j -> p[j] < p[j+1], 1:length(p)-1)
        if isnothing(i)
            reverse!(p)
            continue
        end
        j = findlast(>(p[i]), p)
        p[i], p[j] = p[j], p[i]
        reverse!(p, i+1)
        return
    end
    for p in images
        push!(p, length(p) + 1)
    end
end

function _acts_trivially(images, word)
    for start in eachindex(first(images))
        v = start
        for g in word
            v = g > 0 ? images[g][v] : findfirst(==(v), images[-g])
        end
        v == start || return false
    end
    return true
end

function _obstructs_marking(images, presentation)
    fixes(w) = _acts_trivially(images, w)
    return all(fixes, presentation.relators) && !all(fixes, presentation.kernel)
end

# Dovetail the two one-sided tests. The number of actions per round is
# purely a scheduling choice. Neither test can starve the other.
function _torus_test(net::_VoltageGraph, faces::Vector{Vector{Int}}; limit=nothing, monitor=nothing)
    if !isnothing(limit)
        limit isa Integer && limit >= 0 || throw(ArgumentError("invalid torus search limit"))
        iszero(limit) && return (; status=:unknown, certificate=nothing)
    end
    presentation = _torus_presentation(net, faces)
    graph = _CayleyGraph(length(presentation.chords))
    images = [[1, 2] for _ in presentation.chords]
    rounds = 0
    while isnothing(limit) || rounds < limit
        rounds += 1
        if _prove_step!(graph, presentation, monitor)
            certificate = (; method=:cayley, presentation, rounds)
            return (; status=:yes, certificate)
        end
        for _ in 1:64
            _poll!(monitor)
            if _obstructs_marking(images, presentation)
                certificate = (; method=:permutation, presentation, images)
                return (; status=:no, certificate)
            end
            _next_action!(images)
        end
    end
    return (; status=:unknown, certificate=nothing)
end

# A positive witness is a finite, deterministic proof replay. A negative
# witness specifies the action on each original non-tree edge directly.
function _verify_torus_certificate(net, faces, certificate, monitor=nothing)
    isnothing(certificate) && return false
    presentation = _torus_presentation(net, faces)
    certificate.presentation == presentation || return false
    if certificate.method == :cayley
        graph = _CayleyGraph(length(presentation.chords))
        return any(_ -> _prove_step!(graph, presentation, monitor), 1:certificate.rounds)
    elseif certificate.method == :permutation
        images = certificate.images
        length(images) == length(presentation.chords) || return false
        all(p -> length(p) == length(first(images)) && isperm(p), images) || return false
        return _obstructs_marking(images, presentation)
    end
    return false
end
