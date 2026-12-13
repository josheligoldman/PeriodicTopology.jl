"""
    equiv_mapping(g, h)

Return an invertible transformation from `g` to `h`, or `nothing` if they
differ. Both graphs must use the same cell multiplicity.
"""
equiv_mapping(g::PeriodicGraph, h::PeriodicGraph) = _mapping(g, h, zeros(Int, nv(g)))

function _mapping(g, h, colors)
    typeof(g) == typeof(h) && nv(g) == nv(h) && ne(g) == ne(h) || return nothing
    a = _canonical_form(g, colors)
    b = _canonical_form(h, colors)
    a.graph == b.graph || return nothing
    f = inv(b.transformation) * a.transformation
    return colors[f.vertex_permutation] == colors ? f : nothing
end

"""Whether the two objects admit an equivalence mapping in the given cells."""
isequiv(g::PeriodicGraph, h::PeriodicGraph) = !isnothing(equiv_mapping(g, h))

function isequiv(a::PeriodicGraphEmbedding, b::PeriodicGraphEmbedding)
    if a.g != b.g
        f = equiv_mapping(a.g, b.g)
        isnothing(f) && return false
        a = f(a)
    end
    return isapprox(a.cell.mat, b.cell.mat; rtol=sqrt(eps(Float64))) && a.pos ≈ b.pos
end
