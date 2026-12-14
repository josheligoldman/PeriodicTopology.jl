using LinearAlgebra: cross, dot

# A lift (u, z) ↦ (image[u], basis*z + shifts[u]), modulo a common translation.
struct _NetSymmetry
    image::Vector{Int}
    shifts::Vector{_Offset}
    basis::SMatrix{3,3,Int,9}
end

# The equilibrium equations have a unique solution up to translation. Thus
# any normalizing automorphism acts on equilibrium positions as p ↦ A*p + t,
# with the same A as on voltages. This gives a finite set of possible A even
# when stars are planar or sites coincide. All computations are rational.
function _point_bases(g, pos, monitor=nothing)
    steps = unique([pos[x.v] + x.ofs - pos[u] for u in vertices(g) for x in neighbors(g, u)])
    filter!(!iszero, steps)
    # A permutes the steps and so preserves this positive definite metric.
    metric = inv(sum(d * transpose(d) for d in steps))
    inner(u, v) = dot(u, metric * v)
    shells = Dict{eltype(metric),typeof(steps)}()
    for u in steps
        push!(get!(typeof(steps), shells, inner(u, u)), u)
    end
    images(u) = shells[inner(u, u)]

    # Three independent steps determine A. Prefer steps with few possible images.
    sort!(steps; by=u -> length(images(u)))
    a = first(steps)
    b = first(v for v in steps if !iszero(cross(a, v)))
    c = first(v for v in steps if !iszero(dot(cross(a, b), v)))
    inverse = inv(hcat(a, b, c))
    ab, ac, bc = inner(a, b), inner(a, c), inner(b, c)
    bases = SMatrix{3,3,Int,9}[]
    for u in images(a), v in images(b)
        inner(u, v) == ab || continue
        for w in images(c)
            _poll!(monitor)
            inner(u, w) == ac && inner(v, w) == bc || continue
            A = hcat(u, v, w) * inverse
            all(isinteger, A) && abs(det(A)) == 1 && push!(bases, Int.(A))
        end
    end
    return bases
end

function _symmetry_sites(g, pos)
    sites = Dict{Tuple{Int,eltype(pos)},Vector{Int}}()
    for u in vertices(g)
        key = (degree(g, u), _fraction(pos[u]))
        push!(get!(Vector{Int}, sites, key), u)
    end
    return sites
end

# A fractional position and degree give a candidate list, never a license to
# merge vertices. Check every directed voltage equation as its ends become known.
function _lift_symmetry(g, pos, sites, A, t; skip_identity=false, monitor=nothing)
    image = zeros(Int, nv(g))
    used = falses(nv(g))
    choices = Vector{Vector{Int}}(undef, nv(g))
    shifts = Vector{_Offset}(undef, nv(g))
    pending = Int[]
    function assign(u, v)
        used[v] && return false
        image[u] = v
        shifts[u] = _Offset(A * pos[u] + t - pos[v])
        for x in neighbors(g, u)
            iszero(image[x.v]) && continue
            offset = _Offset(A * big.(x.ofs) + shifts[x.v] - shifts[u])
            if !has_edge(g, PeriodicEdge(v, image[x.v], offset))
                image[u] = 0
                return false
            end
        end
        used[v] = true
        return true
    end
    for u in vertices(g)
        key = (degree(g, u), _fraction(A * pos[u] + t))
        haskey(sites, key) || return nothing
        choices[u] = sites[key]
        if isone(length(choices[u]))
            assign(u, only(choices[u])) || return nothing
        else
            push!(pending, u)
        end
    end
    function complete(i)
        _poll!(monitor)
        i > length(pending) && return !skip_identity || image != vertices(g)
        u = pending[i]
        for v in choices[u]
            assign(u, v) || continue
            complete(i + 1) && return true
            used[v] = false
            image[u] = 0
        end
        return false
    end
    return complete(1) ? _NetSymmetry(image, shifts, A) : nothing
end

# In a faithful crystallographic action the centralizer of the lattice is
# torsion-free. A nonidentity permutation with A = I and t = 0 contradicts
# this premise, since a power fixes every lifted vertex.
function _check_symmetry_kernel(g, pos, sites, monitor=nothing)
    length(sites) == nv(g) && return
    kernel = _lift_symmetry(g, pos, sites, SMatrix{3,3,Int}(I), zero(first(pos)); skip_identity=true, monitor)
    isnothing(kernel) || throw(ArgumentError("a nontrivial finite symmetry commutes with translations"))
end

function _tiling_symmetry(g::PeriodicGraph{3}, monitor=nothing)
    nv(g) > 0 || throw(ArgumentError("empty net"))
    # _reduce verifies connectivity of the lift and exhausts fractional
    # translations. Check the original kernel too if the cell changed.
    graph, supercell, positions = _reduce(g)
    if graph !== g
        original = [Rational{BigInt}.(p) for p in _positions(g)]
        _check_symmetry_kernel(g, original, _symmetry_sites(g, original), monitor)
    end
    pos = [Rational{BigInt}.(p) for p in positions]
    sites = _symmetry_sites(graph, pos)
    _check_symmetry_kernel(graph, pos, sites, monitor)

    # In the primitive cell any two lifts with equal A differ by a lattice
    # translation. The position of the first vertex determines t modulo Z³.
    symmetries = _NetSymmetry[]
    for A in _point_bases(graph, pos, monitor)
        for (d, t) in keys(sites)
            d == degree(graph, 1) || continue
            lift = _lift_symmetry(graph, pos, sites, A, t; monitor)
            isnothing(lift) && continue
            push!(symmetries, lift)
            break
        end
    end
    return (; graph, supercell, symmetries)
end
