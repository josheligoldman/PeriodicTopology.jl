@testset "make_supercell" begin
    inc_targets(c, sr, si, dr) = Set((rel.dst.index, Tuple(rel.dst.ofs)) for rel in c.incidence[sr][dr][si])

    function incidence_symmetric(c)
        for (sr, dd) in c.incidence, (dr, idd) in dd, (si, rels) in idd, rel in rels
            di, o = rel.dst.index, rel.dst.ofs
            ok = haskey(c.incidence, dr) && haskey(c.incidence[dr], sr) &&
                 haskey(c.incidence[dr][sr], di) &&
                 any(r -> r.dst.index == si && r.dst.ofs == -o, c.incidence[dr][sr][di])
            ok || return false
        end
        return true
    end

    @testset "identity (k=1)" begin
        c = make_pcu_complex()
        @test make_supercell(c, (1, 1, 1)) == c
        @test make_supercell(c, SA[1 0 0; 0 1 0; 0 0 1]) == c
        cse = make_single_edge_complex()
        @test make_supercell(cse, (1, 1)) == cse
    end

    @testset "diagonal vs PeriodicGraphs ground truth" begin
        c = make_pcu_complex()
        pg = PeriodicGraph(c, 1, 2, AdjacencyMode())   # pcu: 1 vertex, 3 self-loops
        for t in [(2, 1, 1), (2, 2, 2), (1, 2, 3)]
            sc = make_supercell(c, t)
            for (r, n) in c.rank_sizes
                @test sc.rank_sizes[r] == prod(t) * n
            end
            pg_sc = PeriodicGraph(sc, 1, 2, AdjacencyMode())
            @test nv(pg_sc) == prod(t) * nv(pg)
            @test ne(pg_sc) == prod(t) * ne(pg)
            # Same topology as the trusted diagonal supercell on the 1-skeleton.
            @test canonical_key(pg_sc) == canonical_key(make_supercell(pg, collect(t)))
        end
    end

    @testset "non-diagonal det=k preserves genome" begin
        c = make_pcu_complex()
        g0 = canonical_key(PeriodicGraph(c, 1, 2, AdjacencyMode()))
        for S in (SA[1 1 0; 0 1 0; 0 0 2], SA[2 1 0; 1 2 0; 0 0 1])
            k = round(Int, abs(det(S)))
            sc = make_supercell(c, S)
            @test sc.rank_sizes[1] == k * c.rank_sizes[1]
            @test sc.rank_sizes[2] == k * c.rank_sizes[2]
            # A supercell of pcu must share pcu's genome.
            @test canonical_key(PeriodicGraph(sc, 1, 2, AdjacencyMode())) == g0
        end
    end

    @testset "hand-built oracle (2D, S = diag(2,1))" begin
        c = make_single_edge_complex()                 # rank1: 2 verts, rank2: 1 edge
        sc = make_supercell(c, (2, 1))
        @test sc.rank_sizes == Dict(1 => 4, 2 => 2)
        # cosets reps = [(0,0), (1,0)]; coset-major index = (j-1)*n_r + i.
        @test inc_targets(sc, 2, 1, 1) == Set([(1, (0, 0)), (4, (0, 0))])
        @test inc_targets(sc, 2, 2, 1) == Set([(3, (0, 0)), (2, (1, 0))])
    end

    @testset "symmetry invariant" begin
        @test incidence_symmetric(make_supercell(make_pcu_complex(), (2, 2, 2)))
        @test incidence_symmetric(make_supercell(make_pcu_complex(), SA[2 1 0; 1 2 0; 0 0 1]))
    end

    @testset "features replicate coset-major" begin
        c = make_pcu_complex()                         # rank2: 3 cells
        c.categorical_features[2]["lbl"] = [10, 20, 30]
        c.continuous_features[2]["x"] = reshape(Float64[1, 2, 3], 3, 1)
        sc = make_supercell(c, (2, 1, 1))              # k = 2
        @test sc.categorical_features[2]["lbl"] == [10, 20, 30, 10, 20, 30]
        @test sc.continuous_features[2]["x"] == reshape(Float64[1, 2, 3, 1, 2, 3], 6, 1)
    end

    @testset "embedding" begin
        c = make_pcu_complex()
        coords = Dict(1 => [SA[0.0, 0.0, 0.0]],
                      2 => [SA[0.5, 0.0, 0.0], SA[0.0, 0.5, 0.0], SA[0.0, 0.0, 0.5]])
        pce = PeriodicComplexEmbedding(c, coords, I3)
        sc = make_supercell(pce, (2, 2, 2))            # k = 8
        @test sc.unit_cell ≈ pce.unit_cell * SA[2.0 0 0; 0 2.0 0; 0 0 2.0]
        @test length(sc.cell_coords[1]) == 8
        @test length(sc.cell_coords[2]) == 24
        @test sc.complex.rank_sizes == Dict(1 => 8, 2 => 24)
        # Rank-1 copies are lattice images of the single origin vertex ⇒ their
        # Cartesian positions (original cell = I3) are integer points.
        for f in sc.cell_coords[1]
            cart = sc.unit_cell * f
            @test all(isapprox.(cart .- round.(cart), 0.0; atol=1e-9))
        end
    end

    @testset "edge cases" begin
        c = make_pcu_complex()
        # det(S) < 0, |det| = 1: same topology, sizes unchanged.
        scn = make_supercell(c, SA[-1 0 0; 0 1 0; 0 0 1])
        @test scn.rank_sizes == c.rank_sizes
        @test canonical_key(PeriodicGraph(scn, 1, 2, AdjacencyMode())) ==
              canonical_key(PeriodicGraph(c, 1, 2, AdjacencyMode()))
        # Singular S is rejected.
        @test_throws ArgumentError make_supercell(c, SA[1 0 0; 1 0 0; 0 0 1])
    end
end

@testset "Large shear with a small index" begin
    c = make_pcu_complex()
    S = SA[1 100000 0; 0 1 0; 0 0 2]
    expanded = make_supercell(c, S)
    @test expanded.rank_sizes == Dict(1 => 2, 2 => 6)
    @test canonical_key(expanded) == canonical_key(c)
end
