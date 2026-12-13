#  Primitive relation types

@testset "Relation primitives" begin
    # PeriodicCell: full + 2-arg constructors
    cell = PeriodicCell{3}(2, 4, SA[1, -1, 0])
    @test cell.rank == 2 && cell.index == 4 && cell.ofs == SA[1, -1, 0]
    @test PeriodicCell{3}(1, 5).ofs == SA[0, 0, 0]

    rel = PeriodicIncidenceRelation(1, 2, 3, 4, SA[1, 0])
    @test rel.src_rank == 1 && rel.src_index == 2
    @test rel.dst.rank == 3 && rel.dst.index == 4 && rel.dst.ofs == SA[1, 0]

    arel = PeriodicAdjacencyRelation(1, 2, 3, 4, SA[0, 1], 1, 5, SA[1, 1])
    @test arel.through.rank == 3 && arel.through.index == 4 && arel.through.ofs == SA[0, 1]
    @test arel.dst.rank == 1 && arel.dst.index == 5 && arel.dst.ofs == SA[1, 1]
end

#  PeriodicComplex construction

@testset "PeriodicComplex constructors" begin
    # Int → 1..num_ranks, all empty
    c1 = PeriodicComplex{3}(2)
    @test c1 isa PeriodicComplex3D
    @test c1.rank_sizes == Dict(1 => 0, 2 => 0)
    @test isempty(c1.incidence) && isempty(c1.adjacency)
    @test keys(c1.categorical_features) == keys(c1.rank_sizes)
    @test keys(c1.continuous_features) == keys(c1.rank_sizes)

    # Vector{Int} → arbitrary rank labels
    c2 = PeriodicComplex{2}([0, 5, -3])
    @test c2 isa PeriodicComplex2D
    @test Set(keys(c2.rank_sizes)) == Set([0, 5, -3])

    # Dict → explicit sizes
    c3 = PeriodicComplex{2}(Dict(1 => 4, 2 => 1))
    @test c3.rank_sizes == Dict(1 => 4, 2 => 1)

    # Type aliases resolve correctly
    @test PeriodicComplex2D === PeriodicComplex{2}
    @test PeriodicComplex3D === PeriodicComplex{3}

    # show methods run without error
    io = IOBuffer(); show(io, c3)
    @test occursin("PeriodicComplex{2}", String(take!(io)))
    io = IOBuffer(); show(io, MIME("text/plain"), c3)
    s = String(take!(io))
    @test occursin("Rank 1", s) && occursin("4 cells", s)
end

#  Cell management

@testset "Cell management" begin
    c = PeriodicComplex{2}(2)

    # add_cell! / add_cells! return the NEW total for that rank
    @test add_cell!(c, 1) == 1
    @test add_cells!(c, 1, 3) == 4
    @test add_cell!(c, 2) == 1
    @test c.rank_sizes == Dict(1 => 4, 2 => 1)

    # invalid rank throws
    @test_throws ArgumentError add_cell!(c, 99)
    @test_throws ArgumentError add_cells!(c, 99, 1)

    # has_cell: boundary values
    @test  has_cell(c, 1, 1)
    @test  has_cell(c, 1, 4)        # last valid
    @test !has_cell(c, 1, 0)        # below
    @test !has_cell(c, 1, 5)        # above
    @test !has_cell(c, 1, -1)       # negative
    @test !has_cell(c, 99, 1)       # missing rank

    # add_rank!: new rank initializes all three dicts; duplicate throws
    add_rank!(c, 7)
    @test c.rank_sizes[7] == 0
    @test c.categorical_features[7] == Dict{String, Vector{Int}}()
    @test c.continuous_features[7] == Dict{String, Matrix{Float64}}()
    @test_throws ArgumentError add_rank!(c, 1)
end

#  Incidence relations

@testset "Incidence relations" begin
    c = PeriodicComplex{2}(2)
    add_cells!(c, 1, 2); add_cells!(c, 2, 2)

    # add_di_incidence!: invalid src / dst throws
    @test_throws ArgumentError add_di_incidence!(c, 1, 99, 2, 1, SA[0, 0])
    @test_throws ArgumentError add_di_incidence!(c, 1, 1, 2, 99, SA[0, 0])

    # add_di_incidence!: only populates the one direction
    add_di_incidence!(c, 1, 1, 2, 1, SA[1, 0])
    @test length(c.incidence[1][2][1]) == 1
    @test !haskey(c.incidence, 2)

    # add_incidence!: symmetric (offset negated in reverse)
    c2 = PeriodicComplex{2}(2); add_cells!(c2, 1, 2); add_cells!(c2, 2, 2)
    add_incidence!(c2, 1, 1, 2, 1, SA[1, 0])
    @test c2.incidence[1][2][1][1].dst.ofs == SA[1, 0]
    @test c2.incidence[2][1][1][1].dst.ofs == SA[-1, 0]
    @test c2.incidence[2][1][1][1].src_rank == 2
    @test c2.incidence[2][1][1][1].dst.index == 1

    # Multiple relations from the same source accumulate in order
    add_incidence!(c2, 1, 1, 2, 2, SA[0, 1])
    @test length(c2.incidence[1][2][1]) == 2
    @test c2.incidence[1][2][1][2].dst.index == 2
end

#  Adjacency relations

@testset "Adjacency relations" begin
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cells!(c, 2, 1)

    # add_di_adjacency!: enforces src_rank == dst_rank
    @test_throws ArgumentError add_di_adjacency!(c, 1, 1, 2, 1, SA[0,0], 2, 1, SA[0,0])

    # add_adjacency!(7-arg): zero offsets both ways
    add_adjacency!(c, 1, 2, 1, SA[0, 0], 2, SA[0, 0], 1)
    r_ab = c.adjacency[1][2][1][1]
    r_ba = c.adjacency[1][2][2][1]
    @test r_ab.dst.index == 2 && r_ab.dst.ofs == SA[0, 0]
    @test r_ba.dst.index == 1 && r_ba.dst.ofs == SA[0, 0]
    @test r_ab.through.rank == 2 && r_ab.through.index == 1

    # add_adjacency!(7-arg): periodic offset reciprocity
    # A at home, B at +[1,0]  ⇒  from B's home, A is at -[1,0], through is at -[1,0]
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cells!(c, 2, 1)
    add_adjacency!(c, 1, 2, 1, SA[0, 0], 2, SA[1, 0], 1)
    @test c.adjacency[1][2][1][1].dst.ofs      == SA[1, 0]
    @test c.adjacency[1][2][1][1].through.ofs  == SA[0, 0]
    @test c.adjacency[1][2][2][1].dst.ofs      == SA[-1, 0]
    @test c.adjacency[1][2][2][1].through.ofs  == SA[-1, 0]

    # add_adjacency!(3-arg, through-rank): synthesize from incidence
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cells!(c, 2, 1)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[1, 0])
    add_adjacency!(c, 1, 2)
    @test c.adjacency[1][2][1][1].dst.ofs == SA[1, 0]
    @test c.adjacency[1][2][2][1].through.ofs == SA[-1, 0]

    # add_adjacency!(1-arg, everything): no-op when no incidence
    c_empty = PeriodicComplex{2}(2)
    add_adjacency!(c_empty)
    @test isempty(c_empty.adjacency)

    # add_adjacency!(1-arg): calls each through/adj pair
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cells!(c, 2, 1)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[0, 0])
    add_adjacency!(c)
    @test haskey(c.adjacency, 1) && haskey(c.adjacency[1], 2)
end

#  Equality

@testset "Equality" begin
    c = make_single_edge_complex()
    @test c == deepcopy(c)

    # Different N
    @test PeriodicComplex{2}(1) != PeriodicComplex{3}(1)

    # Incidence matters
    c2 = deepcopy(c)
    add_incidence!(c2, 1, 1, 2, 1, SA[5, 0])
    @test c != c2

    # Adjacency matters
    c3 = deepcopy(c); add_adjacency!(c3, 1, 2)
    @test c != c3

    # Features matter
    c4 = deepcopy(c)
    c4.categorical_features[1]["Z"] = [6, 7]
    @test c != c4

    # Continuous features matter
    c5 = deepcopy(c)
    c5.continuous_features[1]["x"] = [1.0; 2.0;;]
    @test c != c5
end

#  Feature manipulation

@testset "Features" begin
    c = PeriodicComplex{2}(2)
    add_cells!(c, 1, 3); add_cells!(c, 2, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0]); add_incidence!(c, 2, 1, 1, 2, SA[0, 0])
    add_incidence!(c, 2, 2, 1, 2, SA[0, 0]); add_incidence!(c, 2, 2, 1, 3, SA[0, 0])

    c.categorical_features[1]["Z"] = [6, 7, 8]
    c.continuous_features[1]["charge"] = [0.1; -0.2; 0.05;;]

    # 3-arg add_degree_features! with default name
    add_degree_features!(c, 1, 2)
    @test c.categorical_features[1]["rank_2_degree"] == [1, 2, 1]

    # 3-arg with custom dst_rank_name
    add_degree_features!(c, 2, 1; dst_rank_name="vertices")
    @test c.categorical_features[2]["vertices_degree"] == [2, 2]

    # 0-arg version: fills every (src, dst) pair present in incidence
    c0 = deepcopy(c)
    empty!(c0.categorical_features[1]); empty!(c0.categorical_features[2])
    add_degree_features!(c0)
    @test c0.categorical_features[2]["rank_1_degree"] == [2, 2]
    @test c0.categorical_features[1]["rank_2_degree"] == [1, 2, 1]

    # 0-arg with rank_names overrides default label
    c1 = deepcopy(c); empty!(c1.categorical_features[2])
    add_degree_features!(c1; rank_names = Dict(1 => "v"))
    @test c1.categorical_features[2]["v_degree"] == [2, 2]

    # Invalid rank throws
    @test_throws ArgumentError add_degree_features!(c, 99, 1)

    # permute_rank permutes feature vectors
    c_perm = permute_rank(c, 1, [3, 1, 2])
    @test c_perm.categorical_features[1]["Z"] == [8, 6, 7]
    @test c_perm.continuous_features[1]["charge"] ≈ [0.1; -0.2; 0.05;;][[3,1,2], :]

    # reindex_ranks remaps feature keys
    c_ri = reindex_ranks(c, Dict(1 => 10, 2 => 20))
    @test c_ri.categorical_features[10]["Z"] == [6, 7, 8]
    @test !haskey(c_ri.categorical_features, 1)
    @test haskey(c_ri.continuous_features, 10)
end

#  compose_incidence!

@testset "compose_incidence!" begin
    # face → edges → vertex: collects all three vertex copies the face touches.
    c = make_face_complex()
    compose_incidence!(c, 1, 3, 2)
    offsets = Set(r.dst.ofs for r in c.incidence[3][1][1])
    @test offsets == Set([SA[0, 0], SA[1, 0], SA[0, 1]])
    @test length(c.incidence[3][1][1]) == 3  # no duplicate entries

    compose_incidence!(c, 1, 3, 2)
    @test length(c.incidence[3][1][1]) == 3
    @test_throws ArgumentError compose_incidence!(c, 1, 3, 3)

    # Symmetric: reverse direction also populated (same offsets negated)
    rev_offsets = Set(r.dst.ofs for (_, rels) in c.incidence[1][3] for r in rels)
    @test SA[0, 0] ∈ rev_offsets

    # Periodic offsets accumulate: edge offset composes with inner incidence offset
    c = PeriodicComplex{2}(3)
    add_cells!(c, 1, 1); add_cells!(c, 2, 1); add_cells!(c, 3, 1)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0]); add_incidence!(c, 2, 1, 1, 1, SA[1, 0])
    add_incidence!(c, 3, 1, 2, 1, SA[0, 1])
    compose_incidence!(c, 1, 3, 2)
    offsets = Set(r.dst.ofs for r in c.incidence[3][1][1])
    @test offsets == Set([SA[0, 1], SA[1, 1]])

    # No-op if parent → mid or mid → child is missing
    c = PeriodicComplex{2}(3); add_cells!(c, 1, 1); add_cells!(c, 2, 1); add_cells!(c, 3, 1)
    compose_incidence!(c, 1, 3, 2)
    @test isempty(c.incidence)

    # Embedding path also recomputes incidence_geo
    c = make_face_complex()
    pce = PeriodicComplexEmbedding(c,
        Dict(1 => [SA[0.0, 0.0]], 2 => [SA[0.5, 0.0], SA[0.0, 0.5]], 3 => [SA[0.5, 0.5]]), I2)
    compose_incidence!(pce, 1, 3, 2)
    @test length(pce.incidence_geo[3][1][1]) == 3
    # the face → vertex composed displacement from the face center to v1+[0,0] = -[0.5, 0.5]
    @test SA[-0.5, -0.5] ∈ pce.incidence_geo[3][1][1]
    @test haskey(pce.incidence_geo[1], 3)  # reverse direction also filled
end

#  Transformations: reindex_ranks

@testset "reindex_ranks" begin
    c = make_single_edge_complex()

    # Identity mapping is a no-op (up to deep structure)
    @test reindex_ranks(c, Dict(1 => 1, 2 => 2)) == c

    # Unmapped ranks default to identity (partial mappings)
    c_pm = reindex_ranks(c, Dict(1 => 7))
    @test Set(keys(c_pm.rank_sizes)) == Set([7, 2])

    # Collisions throw
    @test_throws ArgumentError reindex_ranks(c, Dict(1 => 2))
    @test_throws ArgumentError reindex_ranks(c, Dict(1 => 3, 2 => 3))

    # Incidence key and relation metadata (src_rank, dst.rank) both remapped
    c_r = reindex_ranks(c, Dict(1 => 10, 2 => 20))
    @test haskey(c_r.incidence, 20) && haskey(c_r.incidence[20], 10)
    rel = c_r.incidence[20][10][1][1]
    @test rel.src_rank == 20 && rel.dst.rank == 10

    # Adjacency remapping
    c_adj = make_pcu_complex()
    c_adj_r = reindex_ranks(c_adj, Dict(1 => 5, 2 => 6))
    @test haskey(c_adj_r.adjacency, 5) && haskey(c_adj_r.adjacency[5], 6)
    arel = first(values(c_adj_r.adjacency[5][6]))[1]
    @test arel.src_rank == 5 && arel.through.rank == 6 && arel.dst.rank == 5
end

#  Transformations: shift_ranks

@testset "shift_ranks" begin
    c = make_pcu_complex()
    @test shift_ranks(c, 0) == c
    @test shift_ranks(shift_ranks(c, 5), -5) == c
    @test shift_ranks(shift_ranks(c, -3), 3) == c

    c_sh = shift_ranks(c, 10)
    @test Set(keys(c_sh.rank_sizes)) == Set([11, 12])
end

#  Transformations: subcomplex

@testset "subcomplex" begin
    # --- PeriodicComplex ---
    c = make_pcu_complex()  # rank 1 (1 vertex), rank 2 (3 bonds); adj 1-through-2, inc 2→1

    # Keeping all ranks is the identity
    @test subcomplex(c, [1, 2]) == c

    # Keeping the empty set yields a fully empty complex
    c_empty = subcomplex(c, Int[])
    @test isempty(c_empty.rank_sizes)
    @test isempty(c_empty.incidence) && isempty(c_empty.adjacency)

    # Keeping only the vertex rank: counts preserved, but incidence (src_rank 2)
    # and adjacency (through_rank 2) both reference the dropped rank → dropped.
    c1 = subcomplex(c, [1])
    @test c1.rank_sizes == Dict(1 => 1)
    @test isempty(c1.incidence)
    @test isempty(c1.adjacency)

    # Keeping only the bond rank: incidence (dst_rank 1) and adjacency (adj_rank 1)
    # both reference the dropped rank → dropped.
    c2 = subcomplex(c, [2])
    @test c2.rank_sizes == Dict(2 => 3)
    @test isempty(c2.incidence)
    @test isempty(c2.adjacency)

    # Original rank labels are preserved (not reindexed to be contiguous)
    f = make_face_complex()  # rank 1, 2, 3; inc 2→1 and 3→2
    f12 = subcomplex(f, [1, 2])
    @test Set(keys(f12.rank_sizes)) == Set([1, 2])
    @test f12.rank_sizes[1] == 1 && f12.rank_sizes[2] == 2
    # 2→1 incidence is retained, 3→2 incidence is dropped (rank 3 gone)
    @test haskey(f12.incidence, 2) && haskey(f12.incidence[2], 1)
    @test !haskey(f12.incidence, 3)

    # Dropping the connecting middle rank removes incidence on both sides
    f13 = subcomplex(f, [1, 3])
    @test Set(keys(f13.rank_sizes)) == Set([1, 3])
    @test isempty(f13.incidence)

    # Features follow their ranks
    f.categorical_features[1]["Z"] = [6]
    f.continuous_features[3]["area"] = reshape([1.0], 1, 1)
    fsub = subcomplex(f, [1, 2])
    @test haskey(fsub.categorical_features, 1) && fsub.categorical_features[1]["Z"] == [6]
    @test !haskey(fsub.categorical_features, 3)
    @test !haskey(fsub.continuous_features, 3)

    # --- PeriodicComplexEmbedding ---
    ca = PeriodicComplex{2}(2); add_cells!(ca, 1, 2); add_cell!(ca, 2)
    add_incidence!(ca, 2, 1, 1, 1, SA[0, 0]); add_incidence!(ca, 2, 1, 1, 2, SA[0, 0])
    add_adjacency!(ca, 1, 2)
    pce = PeriodicComplexEmbedding(ca,
        Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]], 2 => [SA[0.25, 0.0]]), I2)

    # Keeping all ranks is the identity
    @test embedding_fields_match(subcomplex(pce, [1, 2]), pce)

    # Keeping only rank 1: coords retained, geo crossing rank 2 dropped, and the
    # sliced .complex matches the topological subcomplex.
    pce1 = subcomplex(pce, [1])
    @test pce1.complex == subcomplex(ca, [1])
    @test Set(keys(pce1.cell_coords)) == Set([1])
    @test pce1.cell_coords[1] ≈ pce.cell_coords[1]
    @test isempty(pce1.incidence_geo)   # src_rank 2 dropped
    @test isempty(pce1.adjacency_geo)   # through_rank 2 dropped
    @test pce1.unit_cell == pce.unit_cell
end

#  Transformations: translate_cells

@testset "translate_cells" begin
    c = make_single_edge_complex()

    # Zero shift is identity
    @test translate_cells(c, 1, [SA[0,0], SA[0,0]]) == c

    # Roundtrip for non-trivial shifts
    shifts = [SA[1, 2], SA[-3, 4]]
    @test translate_cells(translate_cells(c, 1, shifts), 1, -shifts) == c

    # Non-trivial shift actually mutates stored offsets (sanity)
    c_t = translate_cells(c, 1, shifts)
    @test c_t != c

    # Shifting a rank that isn't a source or destination is a no-op
    c_u = translate_cells(c, 7, SVector{2,Int}[])  # rank 7 doesn't exist → safe
    @test c_u == c

    # Translation invariance in embedding: incidence_geo unchanged
    #  (use an edge-only complex so both ranks have coords)
    c_edge = PeriodicComplex{2}(Dict(1 => 2))
    add_incidence!(c_edge, 1, 1, 1, 2, SA[0, 0])
    pce = PeriodicComplexEmbedding(c_edge, Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]]), I2)
    pce_t = translate_cells(pce, 1, [SA[2, -1], SA[0, 3]])
    @test pce_t.incidence_geo[1][1][1] ≈ pce.incidence_geo[1][1][1]

    # Translation invariance of adjacency geometry
    ca = PeriodicComplex{2}(2); add_cells!(ca, 1, 2); add_cell!(ca, 2)
    add_incidence!(ca, 2, 1, 1, 1, SA[0, 0]); add_incidence!(ca, 2, 1, 1, 2, SA[0, 0])
    add_adjacency!(ca, 1, 2)
    pce_a = PeriodicComplexEmbedding(ca,
        Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]], 2 => [SA[0.25, 0.0]]), I2)
    pce_at = translate_cells(pce_a, 1, [SA[3, -2], SA[0, 5]])
    @test all(a ≈ b for (a, b) in zip(pce_at.adjacency_geo[1][2][1][1], pce_a.adjacency_geo[1][2][1][1]))
end

#  Transformations: permute_rank

@testset "permute_rank" begin
    c = make_single_edge_complex()

    # Identity permutation is no-op
    @test permute_rank(c, 1, [1, 2]) == c

    # Roundtrip
    perm = [2, 1]
    @test permute_rank(permute_rank(c, 1, perm), 1, invperm(perm)) == c

    # Permutation of features
    c.categorical_features[1]["Z"] = [6, 7]
    c_p = permute_rank(c, 1, [2, 1])
    @test c_p.categorical_features[1]["Z"] == [7, 6]

    # 3-element cycle with adjacency: relations remap correctly
    c3 = make_pcu_complex()
    c3p = permute_rank(c3, 2, [3, 1, 2])
    # cycle applied twice is the inverse
    c3pp = permute_rank(c3p, 2, [3, 1, 2])
    c3ppp = permute_rank(c3pp, 2, [3, 1, 2])
    @test c3ppp == c3

    # Through-rank permutation also updates through.index inside adjacency
    # pcu has through-rank 2 with 3 cells; permutation keeps structure intact
    @test haskey(c3p.adjacency, 1) && haskey(c3p.adjacency[1], 2)
    through_indices = Set(r.through.index for rels in values(c3p.adjacency[1][2]) for r in rels)
    @test through_indices == Set([1, 2, 3])
end

#  Transformations: change_basis

@testset "change_basis" begin
    c = make_single_edge_complex()
    I = SA[1 0; 0 1]
    @test change_basis(c, I) == c

    basis    = SA[1 1; 0 1]
    inv_basis = SA[1 -1; 0 1]
    @test change_basis(change_basis(c, basis), inv_basis) == c

    # Features unaffected by change_basis
    c.categorical_features[1]["Z"] = [6, 7]
    c_b = change_basis(c, basis)
    @test c_b.categorical_features[1]["Z"] == [6, 7]

    # Non-trivial basis really changes the stored offsets: swap basis maps [1,0] ↔ [0,1]
    c_swap = change_basis(c, SA[0 1; 1 0])
    orig_offsets = Set(r.dst.ofs for (_, rels) in c.incidence[2][1] for r in rels)
    new_offsets  = Set(r.dst.ofs for (_, rels) in c_swap.incidence[2][1] for r in rels)
    @test orig_offsets != new_offsets
    @test SA[0, 1] ∈ new_offsets   # [1, 0] was remapped to [0, 1]

    # Works with adjacency (pcu basis change roundtrip)
    c3 = make_pcu_complex()
    B = SA[1 0 0; 1 1 0; 0 0 1]
    B⁻¹ = SA[1 0 0; -1 1 0; 0 0 1]
    @test change_basis(change_basis(c3, B), B⁻¹) == c3
end
