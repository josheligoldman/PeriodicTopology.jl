# A bond has one cyclic order on its edges. A relation transports that
# order through a full dart bijection, reversing it when sign == -1.
struct _OrderRelation
    src::Int
    dst::Int
    perm::Vector{Int}
    sign::Int
end

const _SignedPermutation = Tuple{Vector{Int},Int}

function _check_bijection(d, p, ε)
    length(p) == d && ε in (-1, 1) && isperm(p) ||
        throw(ArgumentError("expected a signed bijection on 1:$d"))
end

function _transports_order(src, dst, p, ε)
    position = invperm(dst)
    start = position[p[first(src)]]
    return all(i -> position[p[src[i]]] == mod1(start + ε*(i-1), length(src)), eachindex(src))
end

# A dihedral action on d ≥ 3 labels is determined by its sign and the
# image of label 1. These 2d slots bound closure even on impossible inputs.
function _circle_group(d, generators, monitor)
    elements = _SignedPermutation[(collect(1:d), 1)]
    slots = zeros(Int, d, 2)
    slots[1, 1] = 1
    for (p, ε) in elements, (q, δ) in generators
        _poll!(monitor)
        sign = ε*δ
        i, j = q[p[1]], sign == 1 ? 1 : 2
        index = slots[i, j]
        if !iszero(index)
            known = first(elements[index])
            all(x -> known[x] == q[p[x]], 1:d) || return nothing
            continue
        end
        product = q[p]
        opposite = slots[i, 3-j]
        !iszero(opposite) && product == first(elements[opposite]) && return nothing
        push!(elements, (product, sign))
        slots[i, j] = length(elements)
    end
    return elements
end

# A generator of the h positive elements must consist entirely of h-cycles.
# Place each cycle in a row, so reading by columns realizes a uniform shift.
function _rotation_cycles(a, h)
    d = length(a)
    cycles = Matrix{Int}(undef, d ÷ h, h)
    seen = falses(d)
    row = 0
    for root in 1:d
        seen[root] && continue
        row += 1
        x = root
        for k in 1:h
            seen[x] && return nothing
            seen[x] = true
            cycles[row, k] = x
            x = a[x]
        end
        x == root || return nothing
    end
    return cycles
end

# Reflection b exchanges two rows or preserves one. On a preserved row it
# maps position k to phase - k (zero-based). Changing the origin changes
# phase by an even amount, leaving two types for even h and one for odd h.
function _reflection_classes(cycles, b)
    m, h = size(cycles)
    position = invperm(vec(cycles))
    fixed = (Tuple{Int,Int}[], Tuple{Int,Int}[])
    pairs = Int[]
    for i in 1:m
        phase, partner = divrem(position[b[cycles[i, 1]]] - 1, m)
        if partner + 1 == i
            kind = iseven(h) && isodd(phase) ? 2 : 1
            push!(fixed[kind], (i, phase))
        elseif i < partner + 1
            push!(pairs, i)
        end
    end
    return fixed, pairs
end

function _reflected_order(cycles, b)
    m, h = size(cycles)
    d = m*h
    fixed, pairs = _reflection_classes(cycles, b)
    # Up to a change of origin the positional reflection is z ↦ t-z
    # for t = 0 or 1 in zero-based coordinates.
    positions = reshape(1:d, m, h)
    for t in 0:1
        mirror = [mod1(t + 2 - i, d) for i in 1:d]
        targets, partners = _reflection_classes(positions, mirror)
        length.(fixed) == length.(targets) && length(pairs) == length(partners) || continue
        order = similar(cycles)
        for kind in 1:2, ((i, phase), (j, target)) in zip(fixed[kind], targets[kind])
            # Solve 2r = target - phase (mod h).
            delta = mod(target - phase, h)
            r = (isodd(delta) ? delta + h : delta) ÷ 2
            for k in 1:h
                order[j, mod1(k + r, h)] = cycles[i, k]
            end
        end
        for (i, j) in zip(pairs, partners), k in 1:h
            x, z = cycles[i, k], positions[j, k]
            order[z] = x
            order[mirror[z]] = b[x]
        end
        return vec(order)
    end
    return nothing
end

# Construct a directed circle in O((g+1)d²) for g signed generators.
function _circle_order(d::Int, generators::Vector{_SignedPermutation}, monitor=nothing)
    d > 0 || throw(ArgumentError("a circle must contain at least one dart"))
    for (p, ε) in generators
        _check_bijection(d, p, ε)
    end
    (d <= 2 || isempty(generators)) && return collect(1:d)
    group = _circle_group(d, generators, monitor)
    isnothing(group) && return nothing
    h = count(g -> last(g) == 1, group)
    iszero(d % h) || return nothing
    reflection = findfirst(g -> last(g) == -1, group)
    for (a, ε) in group
        ε == 1 || continue
        cycles = _rotation_cycles(a, h)
        isnothing(cycles) && continue
        if isnothing(reflection)
            return vec(cycles)
        end
        b = first(group[reflection])
        # b² = 1 and b a b = a⁻¹.
        all(i -> b[b[i]] == i && a[b[a[i]]] == b[i], 1:d) || return nothing
        return _reflected_order(cycles, b)
    end
    return nothing
end

struct _BondComponent
    members::Vector{Int}
    maps::Vector{Vector{Int}}
    signs::Vector{Int}
    generators::Vector{_SignedPermutation}
end

function _transport_circle!(orders, component, circle)
    for (u, image, ε) in zip(component.members, component.maps, component.signs)
        orders[u] = image[circle]
        ε == -1 && reverse!(orders[u])
    end
end

# Transport root labels along a spanning tree. Every non-tree relation
# closes a walk and thus prescribes a signed permutation on the root.
function _bond_components(degrees, relations, monitor)
    incident = [Int[] for _ in degrees]
    for (i, r) in enumerate(relations)
        degrees[r.src] == degrees[r.dst] || throw(ArgumentError("unequal bond degrees"))
        _check_bijection(degrees[r.src], r.perm, r.sign)
        push!(incident[r.src], i)
        push!(incident[r.dst], i)
    end
    seen = falses(length(relations))
    signs = zeros(Int, length(degrees))
    maps = Vector{Vector{Int}}(undef, length(degrees))
    orders = similar(maps)
    components = _BondComponent[]
    for root in eachindex(degrees)
        _poll!(monitor)
        iszero(signs[root]) || continue
        d = degrees[root]
        maps[root], signs[root] = collect(1:d), 1
        generators = _SignedPermutation[]
        component = [root]
        for u in component, i in incident[u]
            seen[i] && continue
            seen[i] = true
            r = relations[i]
            v, p = u == r.src ? (r.dst, r.perm) : (r.src, invperm(r.perm))
            image, ε = p[maps[u]], signs[u]*r.sign
            if iszero(signs[v])
                maps[v], signs[v] = image, ε
                push!(component, v)
            elseif ε != signs[v] || image != maps[v]
                push!(generators, (invperm(maps[v])[image], ε*signs[v]))
            end
        end
        order = _circle_order(d, generators, monitor)
        isnothing(order) && return nothing
        choices = _BondComponent(component, maps[component], signs[component], generators)
        push!(components, choices)
        _transport_circle!(orders, choices, order)
    end
    for r in relations
        _transports_order(orders[r.src], orders[r.dst], r.perm, r.sign) ||
            error("inconsistent reconstructed bond orders")
    end
    return orders, components
end

function _bond_orders(degrees::Vector{Int}, relations::Vector{_OrderRelation}, monitor=nothing)
    solved = _bond_components(degrees, relations, monitor)
    return isnothing(solved) ? nothing : first(solved)
end

# Enumerate only at a component root. Each sector forces its entire orbit
# under the signed generators. The trail doubles as a propagation queue.
function _each_circle(visit, d, generators, monitor=nothing)
    succ = zeros(Int, d)
    pred = zeros(Int, d)
    trail = Int[]
    function assign(x, y)
        succ[x] == y && return true
        iszero(succ[x]) && iszero(pred[y]) || return false
        succ[x], pred[y] = y, x
        push!(trail, x)
        # A closed cycle cannot accept any more darts.
        v = y
        while v != x && !iszero(v)
            v = succ[v]
        end
        return v != x || length(trail) == d
    end
    function propagate(start)
        i = start
        while i <= length(trail)
            _poll!(monitor)
            x = trail[i]
            y = succ[x]
            for (p, ε) in generators
                (ε == 1 ? assign(p[x], p[y]) : assign(p[y], p[x])) || return false
            end
            i += 1
        end
        return true
    end
    function extend(start)
        r = findnext(iszero, succ, start)
        if isnothing(r)
            order = ones(Int, d)
            for i in 2:d
                order[i] = succ[order[i-1]]
            end
            all(g -> _transports_order(order, order, g...), generators) ||
                error("inconsistent root circle")
            return visit(order)
        end
        depth = length(trail)
        for q in eachindex(pred)
            _poll!(monitor)
            iszero(pred[q]) || continue
            assign(r, q) && propagate(depth+1) && extend(r+1) && return true
            while length(trail) > depth
                x = pop!(trail)
                pred[succ[x]] = 0
                succ[x] = 0
            end
        end
        return false
    end
    return extend(1)
end
