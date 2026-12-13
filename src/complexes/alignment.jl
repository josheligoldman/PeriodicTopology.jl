# Skeletons use ranks 1 and 2 internally. Their graph determines the common
# lattice, but the subdivision graph determines the images of the edge cells.
_skeleton(c, r) = shift_ranks(subcomplex(c, (r, r+1)), 1-r)

function _primitive_skeleton(c)
    all(r -> haskey(c.rank_sizes, r), 1:2) ||
        throw(ArgumentError("expected two consecutive skeleton ranks"))
    if !haskey(c.adjacency, 1) || !haskey(c.adjacency[1], 2)
        add_adjacency!(c, 1, 2)
    end
    graph = PeriodicGraph(c, 1, 2, AdjacencyMode())
    ne(graph) == c.rank_sizes[2] ||
        throw(ArgumentError("expected one edge cell per graph edge"))
    return primitive_cell(graph)
end

function _expansions(a, b)
    mapping = equiv_mapping(b.graph, a.graph)
    isnothing(mapping) && throw(ArgumentError("the two skeletons have different primitive graphs"))
    # Both lattice bases now refer to a's primitive coordinates.
    A = a.supercell
    B = mapping.basis_change * b.supercell
    common = _intersection(A, B)
    expansion(M) = Int.(inv(Rational{BigInt}.(M)) * common)
    return expansion(A), expansion(B)
end

function _check_size(c, expansion, limit)
    count = abs(det(Rational{BigInt}.(expansion))) * sum(big, values(c.rank_sizes))
    count <= limit || throw(ArgumentError("expanded complex exceeds the $limit cell budget"))
end

"""
    align_complexes(lower, upper; max_expanded_cells=2_000_000)

Align the two highest ranks of an embedding with the two lowest ranks of
a complex. Both pairs must be consecutive vertex and edge ranks. Return the
expanded embedding and the transformed upper complex in the same rank labels,
basis and periodic images. The size limit applies to each expanded input.
"""
function align_complexes(lower::PeriodicComplexEmbedding{D}, upper::PeriodicComplex{D};
                         max_expanded_cells::Int=2_000_000) where D
    max_expanded_cells > 0 || throw(ArgumentError("cell budget must be positive"))
    r = maximum(_ranks(lower)) - 1
    s = minimum(_ranks(upper))
    a = _primitive_skeleton(_skeleton(lower.complex, r))
    b = _primitive_skeleton(_skeleton(upper, s))
    A, B = _expansions(a, b)
    _check_size(lower.complex, A, max_expanded_cells)
    _check_size(upper, B, max_expanded_cells)

    base = make_supercell(lower, A)
    extension = shift_ranks(make_supercell(upper, B), r-s)
    shared = (r, r+1)
    source = subcomplex(extension, shared)
    target = subcomplex(base.complex, shared)
    f = equiv_mapping(source, target; mode=SubdivMode())
    isnothing(f) && throw(ArgumentError("incompatible vertex and edge incidences"))
    aligned = f(extension)
    mapped, _ = PeriodicGraph(subcomplex(aligned, shared), SubdivMode())
    expected, _ = PeriodicGraph(target, SubdivMode())
    mapped == expected || error("alignment did not reproduce the embedded skeleton")
    return (lower=base, upper=aligned)
end
