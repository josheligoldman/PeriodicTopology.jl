@testset "Graph transformations" begin

    @testset "Exports are defined" begin
        # Regression guard: every exported name must resolve to a binding.
        for nm in names(PeriodicTopology)
            @test isdefined(PeriodicTopology, nm)
        end
    end

    # --- Setup 2D Transformations ---
    perm1 = [2, 3, 1]
    ofs1 = [SVector{2, Int32}(1, 0), SVector{2, Int32}(0, -1), SVector{2, Int32}(2, 1)]
    mat1 = @SMatrix [0 1; 1 0]
    pgt1 = PeriodicGraphTransformation(ofs1, perm1, mat1)

    perm2 = [3, 1, 2]
    ofs2 = [SVector{2, Int32}(-1, 1), SVector{2, Int32}(0, 0), SVector{2, Int32}(1, -2)]
    mat2 = @SMatrix [1 1; 0 1]
    pgt2 = PeriodicGraphTransformation(ofs2, perm2, mat2)

    # A third 2D pgt for associativity
    perm_c = [1, 3, 2]
    ofs_c = [SVector{2, Int}(2, -1), SVector{2, Int}(-1, 0), SVector{2, Int}(0, 1)]
    mat_c = @SMatrix [1 0; 1 1]
    pgt_c = PeriodicGraphTransformation(ofs_c, perm_c, mat_c)

    id_perm = [1, 2, 3]
    id_ofs = [SVector{2, Int}(0, 0), SVector{2, Int}(0, 0), SVector{2, Int}(0, 0)]
    id_mat = @SMatrix [1 0; 0 1]

    @testset "Type Alias and Casting Checks" begin
        @test pgt1 isa PeriodicGraphTransformation2D
        @test eltype(pgt1.vertex_offsets) == SVector{2, Int}

        # Constructor must accept any Integer element type for offsets
        pgt_int16 = PeriodicGraphTransformation(
            [SVector{2, Int16}(1, 0), SVector{2, Int16}(0, -1), SVector{2, Int16}(2, 1)],
            perm1, mat1,
        )
        @test eltype(pgt_int16.vertex_offsets) == SVector{2, Int}
    end

    @testset "Inverse Identity: P * P^-1 == I and P^-1 * P == I" begin
        inv_pgt1 = inv(pgt1)

        id_calc1 = pgt1 * inv_pgt1
        @test id_calc1.vertex_permutation == id_perm
        @test id_calc1.vertex_offsets == id_ofs
        @test id_calc1.basis_change == id_mat

        id_calc2 = inv_pgt1 * pgt1
        @test id_calc2.vertex_permutation == id_perm
        @test id_calc2.vertex_offsets == id_ofs
        @test id_calc2.basis_change == id_mat
    end

    @testset "Composition Recovery: (P1 * P2) * P2^-1 == P1" begin
        comp = pgt1 * pgt2
        inv_pgt2 = inv(pgt2)
        recovered_pgt1 = comp * inv_pgt2

        @test recovered_pgt1.vertex_permutation == pgt1.vertex_permutation
        @test recovered_pgt1.vertex_offsets == pgt1.vertex_offsets
        @test recovered_pgt1.basis_change == pgt1.basis_change
    end

    @testset "Composition Associativity: (A*B)*C == A*(B*C)" begin
        left = (pgt1 * pgt2) * pgt_c
        right = pgt1 * (pgt2 * pgt_c)
        @test left.vertex_permutation == right.vertex_permutation
        @test left.vertex_offsets == right.vertex_offsets
        @test left.basis_change == right.basis_change
    end

    @testset "3D Transformations" begin
        perm3 = [2, 4, 1, 3]
        ofs3 = [
            SVector{3, Int32}(1, 0, -1),
            SVector{3, Int32}(0, 2, 1),
            SVector{3, Int32}(-1, -1, 0),
            SVector{3, Int32}(2, 1, -2)
        ]
        mat3 = @SMatrix [1 1 0; 0 1 1; 0 0 1]
        pgt3 = PeriodicGraphTransformation(ofs3, perm3, mat3)

        @test pgt3 isa PeriodicGraphTransformation3D
        @test eltype(pgt3.vertex_offsets) == SVector{3, Int}

        perm4 = [4, 3, 2, 1]
        ofs4 = [
            SVector{3, Int32}(0, 0, 0),
            SVector{3, Int32}(1, -1, 1),
            SVector{3, Int32}(-2, 2, 0),
            SVector{3, Int32}(1, 1, 1)
        ]
        mat4 = @SMatrix [1 0 0; 0 0 -1; 0 1 0]
        pgt4 = PeriodicGraphTransformation(ofs4, perm4, mat4)

        # Third 3D pgt for associativity
        perm5 = [3, 1, 4, 2]
        ofs5 = [
            SVector{3, Int}(0, 1, 0),
            SVector{3, Int}(-1, 0, 2),
            SVector{3, Int}(1, -1, 0),
            SVector{3, Int}(0, 0, -1)
        ]
        mat5 = @SMatrix [1 0 0; 1 1 0; 0 1 1]
        pgt5 = PeriodicGraphTransformation(ofs5, perm5, mat5)

        id_perm_3d = [1, 2, 3, 4]
        id_ofs_3d = [SVector{3, Int}(0, 0, 0) for _ in 1:4]
        id_mat_3d = @SMatrix [1 0 0; 0 1 0; 0 0 1]

        @testset "Inverse Identity: P * P^-1 == I and P^-1 * P == I" begin
            inv_pgt3 = inv(pgt3)

            id_calc3 = pgt3 * inv_pgt3
            @test id_calc3.vertex_permutation == id_perm_3d
            @test id_calc3.vertex_offsets == id_ofs_3d
            @test id_calc3.basis_change == id_mat_3d

            id_calc4 = inv_pgt3 * pgt3
            @test id_calc4.vertex_permutation == id_perm_3d
            @test id_calc4.vertex_offsets == id_ofs_3d
            @test id_calc4.basis_change == id_mat_3d
        end

        @testset "Composition Recovery: (P1 * P2) * P2^-1 == P1" begin
            comp_3d = pgt3 * pgt4
            inv_pgt4 = inv(pgt4)

            recovered_pgt3 = comp_3d * inv_pgt4
            @test recovered_pgt3.vertex_permutation == pgt3.vertex_permutation
            @test recovered_pgt3.vertex_offsets == pgt3.vertex_offsets
            @test recovered_pgt3.basis_change == pgt3.basis_change
        end

        @testset "Composition Associativity: (A*B)*C == A*(B*C)" begin
            left = (pgt3 * pgt4) * pgt5
            right = pgt3 * (pgt4 * pgt5)
            @test left.vertex_permutation == right.vertex_permutation
            @test left.vertex_offsets == right.vertex_offsets
            @test left.basis_change == right.basis_change
        end
    end

    @testset "Invalid transformations fail at construction" begin
        @test_throws ArgumentError PeriodicGraphTransformation([SA[0,0]], [1], SA[2 0; 0 1])
        @test_throws ArgumentError PeriodicGraphTransformation([SA[0,0]], [2], SA[1 0; 0 1])
        @test_throws DimensionMismatch PeriodicGraphTransformation([SA[0,0]], Int[], SA[1 0; 0 1])
    end

    @testset "Applying Transform" begin

        @testset "Manual Verification (2D Graph)" begin
            # Simple graph: 1 --(1, 0)--> 2
            g_manual = PeriodicGraph2D([PeriodicEdge2D(1, 2, (1, 0))])

            # Transformation:
            # 1. Offset vertex 1 by (0, 1), leave vertex 2 alone.
            # 2. Swap vertices (new 1 is old 2, new 2 is old 1)
            # 3. 90-degree rotation basis change
            perm_manual = [2, 1]
            ofs_manual = [SVector{2, Int}(0, 1), SVector{2, Int}(0, 0)]
            mat_manual = @SMatrix [0 -1; 1 0]
            pgt_manual = PeriodicGraphTransformation(ofs_manual, perm_manual, mat_manual)

            g_trans = pgt_manual(g_manual)

            # --- Hand calculation ---
            # Step 1: offset_representatives!
            # Edge src=1, dst=2, ofs=(1,0) -> new ofs = (1,0) - (0,0) + (0,1) = (1,1)
            # Step 2: permutation -> edge 2->1 (1,1)
            # Step 3: M * (1,1) = (-1, 1). Canonicalizes to 1 --(1,-1)--> 2.
            expected_edge = PeriodicEdge2D(1, 2, (1, -1))
            @test g_trans == PeriodicGraph2D([expected_edge])
        end

        @testset "Input immutability" begin
            # pgt(pg) and pgt(pge) must not mutate the caller's arguments.
            g = PeriodicGraph2D([
                PeriodicEdge2D(1, 2, (0, 1)),
                PeriodicEdge2D(2, 3, (1, -1)),
                PeriodicEdge2D(3, 1, (-1, 0)),
            ])
            g_snapshot = deepcopy(g)

            pgt = PeriodicGraphTransformation(
                [SVector{2, Int}(1, -1), SVector{2, Int}(0, 2), SVector{2, Int}(-1, 0)],
                [3, 1, 2],
                (@SMatrix [1 1; 0 1]),
            )
            pgt(g)
            @test g == g_snapshot

            pos = [
                SVector{2, Rational{Int}}(1//5, 1//5),
                SVector{2, Rational{Int}}(2//5, 4//5),
                SVector{2, Rational{Int}}(4//5, 1//2),
            ]
            cell = Cell(1, (10, 15, 1), (90, 90, 90))
            pge = PeriodicGraphEmbedding(g, pos, cell)
            pge_g_snap = deepcopy(pge.g)
            pge_pos_snap = deepcopy(pge.pos)
            pge_cell_snap = deepcopy(pge.cell)

            pgt(pge)
            @test pge.g == pge_g_snap
            @test pge.pos == pge_pos_snap
            @test pge.cell == pge_cell_snap
        end

        @testset "Reversibility (2D & 3D Graphs and Embeddings)" begin
            # --- 2D ---
            g2d = PeriodicGraph2D([
                PeriodicEdge2D(1, 2, (0, 1)),
                PeriodicEdge2D(2, 3, (1, -1)),
                PeriodicEdge2D(3, 1, (-1, 0)),
            ])
            pos2d = [
                SVector{2, Rational{Int}}(1//5, 1//5),
                SVector{2, Rational{Int}}(2//5, 4//5),
                SVector{2, Rational{Int}}(4//5, 1//2),
            ]
            cell2d = Cell(1, (10, 15, 1), (90, 90, 90))
            pge2d = PeriodicGraphEmbedding(g2d, pos2d, cell2d)

            pgt2d = PeriodicGraphTransformation(
                [SVector{2, Int}(1, -1), SVector{2, Int}(0, 2), SVector{2, Int}(-1, 0)],
                [3, 1, 2],
                (@SMatrix [1 1; 0 1]),
            )

            @test inv(pgt2d)(pgt2d(g2d)) == g2d

            pge2d_recovered = inv(pgt2d)(pgt2d(pge2d))
            @test pge2d_recovered.g == pge2d.g
            @test pge2d_recovered.pos == pge2d.pos
            @test pge2d_recovered.cell == pge2d.cell

            # --- 3D ---
            g3d = PeriodicGraph3D([
                PeriodicEdge3D(1, 2, (0, 0, 1)),
                PeriodicEdge3D(2, 1, (1, 0, 0)),
            ])
            pos3d = [
                SVector{3, Rational{Int}}(0, 1//2, 1//3),
                SVector{3, Rational{Int}}(1//2, 1//4, 3//4),
            ]
            pge3d = PeriodicGraphEmbedding(g3d, pos3d, Cell())

            pgt3d = PeriodicGraphTransformation(
                [SVector{3, Int}(1, 0, -1), SVector{3, Int}(-2, 1, 0)],
                [2, 1],
                (@SMatrix [0 1 0; 0 0 1; 1 0 0]),
            )

            @test inv(pgt3d)(pgt3d(g3d)) == g3d

            pge3d_recovered = inv(pgt3d)(pgt3d(pge3d))
            @test pge3d_recovered.g == pge3d.g
            @test pge3d_recovered.pos == pge3d.pos
            @test pge3d_recovered.cell == pge3d.cell
        end

        @testset "Composition (P1 * P2 == Sequential Application)" begin
            g3d = PeriodicGraph3D([
                PeriodicEdge3D(1, 2, (1, -1, 0)),
                PeriodicEdge3D(2, 3, (0, 1, 1)),
                PeriodicEdge3D(3, 1, (-1, 0, -1)),
            ])
            pos3d = [
                SVector{3, Rational{Int}}(1//10, 1//10, 1//10),
                SVector{3, Rational{Int}}(2//10, 5//10, 8//10),
                SVector{3, Rational{Int}}(9//10, 1//10, 5//10),
            ]
            pge3d = PeriodicGraphEmbedding(g3d, pos3d, Cell())

            pgt_A = PeriodicGraphTransformation(
                [SVector{3, Int}(0, 0, 1), SVector{3, Int}(1, 0, 0), SVector{3, Int}(0, -1, 0)],
                [2, 3, 1],
                (@SMatrix [1 1 0; 0 1 1; 0 0 1]),
            )
            pgt_B = PeriodicGraphTransformation(
                [SVector{3, Int}(-1, 1, 0), SVector{3, Int}(0, 0, 0), SVector{3, Int}(2, -2, 1)],
                [3, 1, 2],
                (@SMatrix [0 0 1; 1 0 0; 0 1 0]),
            )

            @test pgt_A(pgt_B(g3d)) == (pgt_A * pgt_B)(g3d)

            pge_sequential = pgt_A(pgt_B(pge3d))
            pge_composed = (pgt_A * pgt_B)(pge3d)
            @test pge_sequential.g == pge_composed.g
            @test pge_sequential.pos == pge_composed.pos
            @test pge_sequential.cell == pge_composed.cell
        end

        @testset "Rigid similarity: new Cartesian == M * old Cartesian" begin
            # Core physical contract: pgt is a rigid similarity. In Cartesian space
            # each atom moves as cart' = M * cart. Inputs are chosen so the transformed
            # fractional coords stay in [0, 1) — no wrap, exact equality.
            g = PeriodicGraph3D([PeriodicEdge3D(1, 2, (0, 0, 0))])
            pos = [
                SVector{3, Rational{Int}}(1//10, 1//10, 1//10),
                SVector{3, Rational{Int}}(3//10, 2//10, 4//10),
            ]
            cell = Cell(1, (10, 15, 20), (90, 90, 90))
            pge = PeriodicGraphEmbedding(g, pos, cell)

            # Unimodular shear; zero offsets; swap permutation. M * pos stays in [0,1).
            M = @SMatrix [1 1 0; 0 1 0; 0 0 1]
            perm = [2, 1]
            ofs = [SVector{3, Int}(0, 0, 0), SVector{3, Int}(0, 0, 0)]
            pgt = PeriodicGraphTransformation(ofs, perm, M)

            pge_out = pgt(pge)

            for i in 1:nv(pge.g)
                orig_v = perm[i]
                cart_new = pge_out.cell.mat * pge_out.pos[i]
                cart_old = pge.cell.mat * pge.pos[orig_v]
                @test cart_new ≈ M * cart_old
            end
        end

        @testset "Coordinate Bounds Safety" begin
            # Transformation forces positions out of [0,1); the return must wrap them
            # back and adjust edge offsets to match.
            g_wrap = PeriodicGraph2D([PeriodicEdge2D(1, 1, (1, 0))])
            pos_wrap = [SVector{2, Rational{Int}}(3//4, 1//4)]
            pge_wrap = PeriodicGraphEmbedding(g_wrap, pos_wrap, Cell())

            pgt_wrap = PeriodicGraphTransformation(
                [SVector{2, Int}(2, -3)],
                [1],
                (@SMatrix [1 0; 0 1]),
            )

            pge_trans = pgt_wrap(pge_wrap)

            @test all(0 .<= pge_trans.pos[1] .< 1)
            @test pge_trans.pos[1] == SVector{2, Rational{Int}}(3//4, 1//4)
            @test nv(pge_trans.g) == 1
        end
    end
end
