#  PeriodicGraph construction: IncidenceMode / AdjacencyMode / SubdivMode / FullMode

@testset "PeriodicGraph: IncidenceMode" begin
    c = PeriodicComplex{3}(2); add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[1, 0, 0])

    # Bipartite layout: |src| + |dst| vertices
    pg = PeriodicGraph(c, 1, 2, IncidenceMode())
    @test nv(pg) == 3 && ne(pg) == 2
    es = Set(edges(pg))
    @test directedge(PeriodicEdge{3}(1, 3, SA[ 0, 0, 0])) ∈ es
    @test directedge(PeriodicEdge{3}(2, 3, SA[-1, 0, 0])) ∈ es

    pg_flip = PeriodicGraph(c, 2, 1, IncidenceMode())
    @test nv(pg_flip) == 3 && ne(pg_flip) == 2

    # Invalid rank or missing incidence
    @test_throws ArgumentError PeriodicGraph(c, 99, 2, IncidenceMode())
    @test_throws ArgumentError PeriodicGraph(c, 1, 99, IncidenceMode())
    c_noinc = PeriodicComplex{3}(Dict(1 => 2, 2 => 1))
    @test_throws ArgumentError PeriodicGraph(c_noinc, 1, 2, IncidenceMode())
end

@testset "PeriodicGraph: AdjacencyMode" begin
    # Zero-offset adjacency
    c = PeriodicComplex{3}(2); add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[0, 0, 0])
    add_adjacency!(c, 1, 2)
    pg = PeriodicGraph(c, 1, 2, AdjacencyMode())
    @test nv(pg) == 2 && ne(pg) == 1
    @test directedge(PeriodicEdge{3}(1, 2, SA[0, 0, 0])) ∈ Set(edges(pg))

    # Periodic offset adjacency
    c = PeriodicComplex{3}(2); add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[1, 0, 0])
    add_adjacency!(c, 1, 2)
    pg = PeriodicGraph(c, 1, 2, AdjacencyMode())
    @test nv(pg) == 2 && ne(pg) == 1
    @test directedge(PeriodicEdge{3}(1, 2, SA[1, 0, 0])) ∈ Set(edges(pg))

    # Missing through-rank
    @test_throws ArgumentError PeriodicGraph(c, 1, 99, AdjacencyMode())

    # Adjacency not built
    c_noadj = PeriodicComplex{3}(2); add_cells!(c_noadj, 1, 2); add_cell!(c_noadj, 2)
    add_incidence!(c_noadj, 2, 1, 1, 1, SA[0, 0, 0])
    @test_throws ArgumentError PeriodicGraph(c_noadj, 1, 2, AdjacencyMode())
end

@testset "PeriodicGraph: FullMode" begin
    c = make_face_complex()   # rank_sizes = (1=>1, 2=>2, 3=>1)
    pg, node_map = PeriodicGraph(c, FullMode())

    # Packed numbering: sorted ranks (1,2,3), sizes (1,2,1), so 4 total
    @test nv(pg) == 1 + 2 + 1
    @test node_map[(1, 1)] == 1
    @test node_map[(2, 1)] == 2 && node_map[(2, 2)] == 3
    @test node_map[(3, 1)] == 4

    # Every (rank, idx) pair has a unique node
    @test length(Set(values(node_map))) == 4

    # Node-index pairs from all edges (undirected view): every incidence relation
    # connects adjacent ranks, so the set of connected node pairs includes v↔e and e↔f.
    pairs = Set{Tuple{Int,Int}}()
    for v in 1:nv(pg), nb in neighbors(pg, v)
        push!(pairs, (min(v, nb.v), max(v, nb.v)))
    end
    @test (min(node_map[(1,1)], node_map[(2,1)]), max(node_map[(1,1)], node_map[(2,1)])) ∈ pairs
    @test (min(node_map[(2,1)], node_map[(3,1)]), max(node_map[(2,1)], node_map[(3,1)])) ∈ pairs

    # `add_incidence!` stores each pair in both directions; the graph deduplicates.
    # make_face_complex has no adjacency, so all edges are incidence edges.
    total_inc_entries = sum(length(rels) for (_, dd) in c.incidence for (_, id) in dd for (_, rels) in id)
    @test 2 * ne(pg) == total_inc_entries

    # pcu: adjacency edges are included too
    cpcu = make_pcu_complex()
    pg2, nm2 = PeriodicGraph(cpcu, FullMode())
    @test nv(pg2) == 1 + 3   # 1 vertex cell + 3 bond cells
    @test ne(pg2) > 0
    # All node indices in nm2 are contiguous 1..nv
    @test Set(values(nm2)) == Set(1:nv(pg2))
end

@testset "PeriodicGraph: SubdivMode" begin
    # Incidence-only complex: SubdivMode and FullMode agree exactly.
    c = make_face_complex()
    pg_s, nm_s = PeriodicGraph(c, SubdivMode())
    pg_f, nm_f = PeriodicGraph(c, FullMode())
    @test nm_s == nm_f
    @test Set(edges(pg_s)) == Set(edges(pg_f))

    # node_map covers every cell and is contiguous 1..nv (independent of edges)
    @test nv(pg_s) == 1 + 2 + 1
    @test Set(values(nm_s)) == Set(1:nv(pg_s))

    # pcu has both incidence and adjacency: SubdivMode drops the adjacency edges.
    cpcu = make_pcu_complex()
    pg_sub, nm_sub = PeriodicGraph(cpcu, SubdivMode())
    pg_full, nm_full = PeriodicGraph(cpcu, FullMode())
    @test nm_sub == nm_full                       # same nodes regardless of mode
    @test Set(values(nm_sub)) == Set(1:nv(pg_sub))
    @test ne(pg_full) > ne(pg_sub)                # FullMode = SubdivMode + adjacency edges
    @test issubset(Set(edges(pg_sub)), Set(edges(pg_full)))

    # The adjacency relations of pcu are vertex↔vertex self-loops through the bonds
    # (offsets [1,0,0], [0,1,0], [0,0,1]); these must appear in FullMode but not SubdivMode.
    vnode = nm_sub[(1, 1)]
    adj_edges = [directedge(PeriodicEdge{3}(vnode, vnode, ofs)) for ofs in (SA[1,0,0], SA[0,1,0], SA[0,0,1])]
    @test all(e ∈ Set(edges(pg_full)) for e in adj_edges)
    @test all(e ∉ Set(edges(pg_sub)) for e in adj_edges)
    @test ne(pg_full) == ne(pg_sub) + length(adj_edges)
end

#  PeriodicGraphEmbedding: AdjacencyMode (PCE → PGE)

@testset "PeriodicGraphEmbedding: AdjacencyMode" begin
    # pcu: 1 vertex (rank 1), 3 bond cells (rank 2), 1↔1 adjacency through rank 2.
    c = make_pcu_complex()
    coords = Dict(
        1 => [SA[0.0, 0.0, 0.0]],
        2 => [SA[0.5, 0.0, 0.0], SA[0.0, 0.5, 0.0], SA[0.0, 0.0, 0.5]],
    )
    cell = SA[4.0 0.0 0.0; 0.0 4.0 0.0; 0.0 0.0 4.0]
    pce = PeriodicComplexEmbedding(c, coords, cell)

    pge = PeriodicGraphEmbedding(pce, 1, 2, AdjacencyMode())

    # Underlying graph matches the standalone two-rank constructor exactly.
    @test pge.g == PeriodicGraph(c, 1, 2, AdjacencyMode())
    @test nv(pge.g) == 1 && ne(pge.g) == 3

    # Only adj_rank coords retained — through_rank coords are dropped.
    @test length(pge.pos) == 1
    @test pge.pos[1] ≈ SA[0.0, 0.0, 0.0]

    # Unit cell preserved through the BigFloat-typed Cell wrapper.
    @test SMatrix{3,3,Float64,9}(pge.cell.mat) ≈ cell

    # No aliasing between PGE coords and the source PCE.
    pge.pos[1] = SA[0.5, 0.5, 0.5]
    @test pce.cell_coords[1][1] == SA[0.0, 0.0, 0.0]

    # Equivalent to the canonical pcu graph (single vertex with 3 self-loops).
    pge_pcu = PeriodicGraphEmbedding{3, Float64}(
        make_pcu_graph(),
        [SA[0.0, 0.0, 0.0]],
        Cell(SMatrix{3,3,BigFloat,9}(cell)),
    )
    @test PeriodicGraphEmbedding(pce, 1, 2, AdjacencyMode()).g == pge_pcu.g

    # Two adjacent rank-1 cells through a single rank-2 cell: keeps both
    # rank-1 coords, drops the rank-2 coord.
    c2 = PeriodicComplex{3}(2); add_cells!(c2, 1, 2); add_cell!(c2, 2)
    add_incidence!(c2, 2, 1, 1, 1, SA[0, 0, 0])
    add_incidence!(c2, 2, 1, 1, 2, SA[0, 0, 0])
    add_adjacency!(c2, 1, 2)
    coords2 = Dict(
        1 => [SA[0.1, 0.2, 0.3], SA[0.7, 0.8, 0.9]],
        2 => [SA[0.4, 0.5, 0.6]],
    )
    pce2 = PeriodicComplexEmbedding(c2, coords2, I3)
    pge2 = PeriodicGraphEmbedding(pce2, 1, 2, AdjacencyMode())
    @test nv(pge2.g) == 2 && ne(pge2.g) == 1
    @test pge2.pos == [SA[0.1, 0.2, 0.3], SA[0.7, 0.8, 0.9]]

    # Missing through-rank propagates the underlying argument error.
    @test_throws ArgumentError PeriodicGraphEmbedding(pce, 1, 99, AdjacencyMode())

    # Adjacency not built propagates too.
    c_noadj = PeriodicComplex{3}(2); add_cells!(c_noadj, 1, 1); add_cell!(c_noadj, 2)
    add_incidence!(c_noadj, 2, 1, 1, 1, SA[0, 0, 0])
    pce_noadj = PeriodicComplexEmbedding(c_noadj, Dict(1 => [SA[0.0, 0.0, 0.0]]), I3)
    @test_throws ArgumentError PeriodicGraphEmbedding(pce_noadj, 1, 2, AdjacencyMode())
end

#  Conversion vs. transformation commutativity

@testset "PGT commutes with PeriodicGraph conversion" begin
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[1, 0])
    add_adjacency!(c, 1, 2)

    pgt = PeriodicGraphTransformation([SA[1, 0], SA[0, -1]], [2, 1], SA[0 1; 1 0])
    @test PeriodicGraph(pgt(c), 1, 2, AdjacencyMode()) == pgt(PeriodicGraph(c, 1, 2, AdjacencyMode()))
end

#  equiv_mapping and isequiv

@testset "equiv_mapping / isequiv: PeriodicGraph{3}" begin
    pg = make_pcu_graph()
    @test isequiv(pg, make_pcu_graph())

    # Basis-change preserving topology
    pgt_b = PeriodicGraphTransformation([SA[0,0,0]], [1], SA[1 0 0; 1 1 0; 0 0 1])
    @test isequiv(pg, pgt_b(pg))

    # Short-circuit on nv / ne mismatch
    @test !isequiv(pg, PeriodicGraph{3}(4))
    pg_extra = deepcopy(pg); add_edge!(pg_extra, directedge(PeriodicEdge{3}(1, 1, SA[1, 1, 0])))
    @test !isequiv(pg, pg_extra)

    # dia ≠ pcu
    pg_dia = PeriodicGraph{3}(2)
    for ofs in [SA[0,0,0], SA[-1,0,0], SA[0,-1,0], SA[0,0,-1]]
        add_edge!(pg_dia, directedge(PeriodicEdge{3}(1, 2, ofs)))
    end
    @test !isequiv(pg, pg_dia)

    # equiv_mapping parallels isequiv
    @test !isnothing(equiv_mapping(pg, make_pcu_graph()))
    @test isnothing(equiv_mapping(pg, PeriodicGraph{3}(4)))
    @test isnothing(equiv_mapping(pg, pg_extra))
end

@testset "equiv_mapping / isequiv: PeriodicComplex{3}" begin
    c = make_pcu_complex()

    @test isequiv(c, make_pcu_complex())

    # Symmetry operations preserve equivalence
    @test isequiv(c, permute_rank(c, 2, [3, 2, 1]))
    @test isequiv(c, translate_cells(c, 1, [SA[2, -1, 3]]))
    @test isequiv(c, change_basis(c, SA[1 0 0; 1 1 0; 0 0 1]))

    # Short-circuit: differing rank_sizes
    c_small = PeriodicComplex{3}(Dict(1 => 1, 2 => 1))
    add_adjacency!(c_small, 1, 2, 1, SA[0,0,0], 1, SA[1,0,0], 1)
    @test !isequiv(c, c_small)

    # Short-circuit: same rank_sizes but no adjacency stored
    c_no_adj = PeriodicComplex{3}(Dict(1 => 1, 2 => 3))
    @test !isequiv(c, c_no_adj)

    # Different topology at identical size vector
    c_dia = PeriodicComplex{3}(Dict(1 => 2, 2 => 4))
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[ 0,0,0], 1)
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[-1,0,0], 2)
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[ 0,-1,0], 3)
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[ 0,0,-1], 4)
    @test !isequiv(c, c_dia)

    # mode kwarg (SubdivMode vs FullMode): same rank_sizes and incidence as pcu,
    # but no adjacency.
    c_inc_only = PeriodicComplex{3}(Dict(1 => 1, 2 => 3))
    add_incidence!(c_inc_only, 2, 1, 1, 1, SA[0,0,0]); add_incidence!(c_inc_only, 2, 1, 1, 1, SA[1,0,0])
    add_incidence!(c_inc_only, 2, 2, 1, 1, SA[0,0,0]); add_incidence!(c_inc_only, 2, 2, 1, 1, SA[0,1,0])
    add_incidence!(c_inc_only, 2, 3, 1, 1, SA[0,0,0]); add_incidence!(c_inc_only, 2, 3, 1, 1, SA[0,0,1])

    # Default mode is FullMode
    @test isequiv(c, make_pcu_complex(); mode=FullMode()) == isequiv(c, make_pcu_complex())

    # FullMode: adjacency differs → not equivalent. SubdivMode: adjacency ignored → equivalent.
    @test !isequiv(c, c_inc_only; mode=FullMode())
    @test !isequiv(c, c_inc_only)                      # default matches FullMode
    @test isequiv(c, c_inc_only; mode=SubdivMode())

    # equiv_mapping honors the mode too
    @test isnothing(equiv_mapping(c, c_inc_only))                     # FullMode default
    @test !isnothing(equiv_mapping(c, c_inc_only; mode=SubdivMode()))

    # equiv_mapping returns a transformation whose application reconstructs pc2
    c2 = permute_rank(c, 2, [3, 2, 1])
    pct = equiv_mapping(c, c2)
    @test !isnothing(pct)
    @test pct isa PeriodicComplexTransformation{3, 9}
    @test first(PeriodicGraph(pct(c), FullMode())) == first(PeriodicGraph(c2, FullMode()))
end

@testset "equiv_mapping / isequiv: PeriodicComplexEmbedding{3}" begin
    c = make_pcu_complex()
    coords = Dict(1 => [SA[0.0,0.0,0.0]],
                  2 => [SA[0.5,0.0,0.0], SA[0.0,0.5,0.0], SA[0.0,0.0,0.5]])
    pce1 = PeriodicComplexEmbedding(c, coords, I3)

    # Identical embedding
    @test isequiv(pce1, deepcopy(pce1))

    # Embedding whose complex differs at the topology level
    c_dia = PeriodicComplex{3}(Dict(1 => 2, 2 => 4))
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[ 0,0,0], 1)
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[-1,0,0], 2)
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[ 0,-1,0], 3)
    add_adjacency!(c_dia, 1, 2, 1, SA[0,0,0], 2, SA[ 0,0,-1], 4)
    pce_dia = PeriodicComplexEmbedding(c_dia,
        Dict(1 => [SA[0.0,0.0,0.0], SA[0.25,0.25,0.25]],
             2 => [SA[0.125,0.125,0.125], SA[-0.125,0.125,0.125],
                   SA[0.125,-0.125,0.125], SA[0.125,0.125,-0.125]]), I3)
    @test !isequiv(pce1, pce_dia)

    # Same topology but different geometry → not equivalent
    coords_other = Dict(1 => [SA[0.3,0.0,0.0]],
                        2 => [SA[0.5,0.0,0.0], SA[0.0,0.5,0.0], SA[0.0,0.0,0.5]])
    pce_other = PeriodicComplexEmbedding(c, coords_other, I3)
    @test !isequiv(pce1, pce_other)

    # Permuting bond cells yields an equivalent embedding
    pce_perm = permute_rank(pce1, 2, [3, 2, 1])
    @test isequiv(pce1, pce_perm)

    # mode kwarg: an incidence-only complex with identical coords. Under FullMode the
    # missing adjacency makes them inequivalent; under SubdivMode (incidence only) the
    # topology and geometry match.
    c_inc_only = PeriodicComplex{3}(Dict(1 => 1, 2 => 3))
    add_incidence!(c_inc_only, 2, 1, 1, 1, SA[0,0,0]); add_incidence!(c_inc_only, 2, 1, 1, 1, SA[1,0,0])
    add_incidence!(c_inc_only, 2, 2, 1, 1, SA[0,0,0]); add_incidence!(c_inc_only, 2, 2, 1, 1, SA[0,1,0])
    add_incidence!(c_inc_only, 2, 3, 1, 1, SA[0,0,0]); add_incidence!(c_inc_only, 2, 3, 1, 1, SA[0,0,1])
    pce_inc_only = PeriodicComplexEmbedding(c_inc_only, coords, I3)
    @test !isequiv(pce1, pce_inc_only; mode=FullMode())
    @test isequiv(pce1, pce_inc_only; mode=SubdivMode())
end
