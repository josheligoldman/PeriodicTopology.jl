function _positions(g::PeriodicGraph{D}) where D
    1 <= D <= 3 || throw(ArgumentError("expected a 1-, 2- or 3-periodic graph"))
    dims = dimensionality(g)
    haskey(dims, D) || throw(DimensionMismatch("graph does not span its lattice"))
    length(dims) == length(dims[D]) == 1 && last(only(dims[D])) == 1 ||
        throw(ArgumentError("expected one connected periodic graph"))
    return [SVector{D}(v) for v in eachcol(equilibrium(g))]
end

function _wrap_graph(g::PeriodicGraph{D}, positions) where D
    shifts = [-floor.(Int, x) for x in positions]
    all(iszero, shifts) && return g, positions, shifts
    f = PeriodicGraphTransformation(shifts, collect(vertices(g)), SMatrix{D,D,Int}(I))
    return f(g), positions + shifts, shifts
end

_fraction(v) = v - floor.(v)

# Find a permutation realizing a fractional translation. When sites coincide,
# position alone is ambiguous. Backtrack only at those sites and check the
# edges as soon as both endpoints are known.
function _translation(g, pos, sites, t, order)
    carry = [floor.(Int, x + t) for x in pos]
    choices = [get(sites, _fraction(x + t), Int[]) for x in pos]
    any(isempty, choices) && return nothing
    image = zeros(Int, nv(g))
    used = falses(nv(g))
    pending = Int[]
    for i in vertices(g)
        if isone(length(choices[i]))
            j = only(choices[i])
            used[j] && return nothing
            image[i] = j
            used[j] = true
        else
            push!(pending, i)
        end
    end
    function matches(i)
        degree(g, i) == degree(g, image[i]) || return false
        for x in neighbors(g, i)
            j = image[x.v]
            iszero(j) && continue
            offset = x.ofs + carry[x.v] - carry[i]
            has_edge(g, PeriodicEdge(image[i], j, offset)) || return false
        end
        return true
    end
    all(i -> iszero(image[i]) || matches(i), vertices(g)) || return nothing
    function assign(k)
        if k > length(pending)
            # A translation of order q must also return each vertex after q steps.
            return all(i -> _iterate_image(image, i, order) == i, pending)
        end
        i = pending[k]
        for j in choices[i]
            used[j] && continue
            image[i] = j
            used[j] = true
            matches(i) && assign(k + 1) && return true
            used[j] = false
            image[i] = 0
        end
        return false
    end
    return assign(1) ? image : nothing
end

function _iterate_image(image, i, n)
    for _ in 1:n
        i = image[i]
    end
    return i
end

# Collapse only translation orbits, never arbitrary vertices at a common position.
function _quotient(g::PeriodicGraph{D}, pos, image, S) where D
    orbit = zeros(Int, nv(g))
    n = 0
    for i in vertices(g)
        iszero(orbit[i]) || continue
        n += 1
        j = i
        while iszero(orbit[j])
            orbit[j] = n
            j = image[j]
        end
    end
    shift = [floor.(Int, S * x) for x in pos]
    links = PeriodicEdge{D}[]
    for e in edges(g)
        i, j = e.src, e.dst.v
        push!(links, PeriodicEdge{D}(orbit[i], orbit[j], S * e.dst.ofs + shift[j] - shift[i]))
    end
    return PeriodicGraph{D}(n, links)
end

"""
    primitive_cell(g) -> (graph, supercell)

Reduce a connected periodic graph by its translational symmetries. Columns of
`supercell` express the input cell in primitive coordinates. The absolute
determinant is the number of primitive cells in the input.
"""
function primitive_cell(g::PeriodicGraph)
    graph, supercell, _ = _reduce(g)
    return (; graph, supercell)
end

# The final placement is also needed for the key. Keep it so canonical_key
# solves equilibrium just once per cell, including the common primitive case.
function _reduce(g::PeriodicGraph{D}) where D
    S = SMatrix{D,D,Int}(I)
    while true
        positions = _positions(g)
        wrapped, pos, _ = _wrap_graph(g, positions)
        sites = Dict{eltype(pos),Vector{Int}}()
        for (i, x) in enumerate(pos)
            push!(get!(Vector{Int}, sites, x), i)
        end
        reduced = false
        for t in sort!(collect(keys(sites)))
            iszero(t) && continue
            # Translation orbits must divide the vertex count. Check this
            # before taking the lcm, which also bounds it by nv(g).
            all(x -> iszero(rem(nv(g), denominator(x))), t) || continue
            order = lcm(denominator.(t))
            iszero(rem(nv(g), order)) || continue
            image = _translation(wrapped, pos, sites, t, Int(order))
            isnothing(image) && continue
            axes = SMatrix{D,D,Int}(I)
            basis = _lattice_basis([t, (axes[:,i] for i in 1:D)...])
            step = _inverse(basis)
            g = _quotient(wrapped, pos, image, step)
            S = step * S
            reduced = true
            break
        end
        reduced || return g, S, positions
    end
end
