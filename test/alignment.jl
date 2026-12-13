# A cubic skeleton with one extra lower-rank cell per vertex. Its extension
# uses different labels and contains square faces and one cube per unit cell.
function cubic_pair()
    upper = make_pcu_complex()
    lower = shift_ranks(upper, 1)
    add_rank!(lower, 1)
    add_cell!(lower, 1)
    z = SA[0,0,0]
    add_incidence!(lower, 1, 1, 2, 1, z)
    lower.categorical_features[1]["label"] = [6]
    lower.continuous_features[2]["value"] = [0.75;;]
    axes = [SA[1,0,0], SA[0,1,0], SA[0,0,1]]
    coords = Dict(1 => [SA[0.1,0.0,0.0]], 2 => [0.0*z], 3 => [0.5*x for x in axes])
    base = PeriodicComplexEmbedding(lower, coords, 2 * I3)
    add_rank!(upper, 3)
    add_cells!(upper, 3, 3)
    add_rank!(upper, 4)
    add_cell!(upper, 4)
    for (i, j, k) in ((1,2,3), (2,3,1), (3,1,2))
        for offset in (z, axes[k])
            add_incidence!(upper, 3, i, 2, j, offset)
        end
        for offset in (z, axes[j])
            add_incidence!(upper, 3, i, 2, k, offset)
        end
        for offset in (z, axes[i])
            add_incidence!(upper, 4, 1, 3, i, offset)
        end
    end
    upper.categorical_features[4]["signature"] = [7]
    return base, upper
end

@testset "Alignment and merge" begin
    base, upper = cubic_pair()
    original = deepcopy(upper)
    merged = merge_complexes(base, upper)
    @test merged.complex.rank_sizes == Dict(1=>1, 2=>1, 3=>3, 4=>3, 5=>1)
    @test merged.complex.categorical_features[1]["label"] == [6]
    @test merged.complex.categorical_features[5]["signature"] == [7]
    @test merged.complex.continuous_features[2]["value"] == [0.75;;]
    @test merged.cell_coords[1] == base.cell_coords[1]
    @test Set(merged.cell_coords[4]) == Set([SA[0,0.5,0.5], SA[0.5,0,0.5], SA[0.5,0.5,0]])
    @test merged.cell_coords[5] == [SA[0.5,0.5,0.5]]
    @test upper == original

    moved = translate_cells(upper, 2, [SA[1,0,0], SA[0,-1,0], SA[0,0,2]])
    moved = permute_rank(moved, 2, [3,1,2])
    again = merge_complexes(base, moved)
    for r in 1:5
        @test Set(again.cell_coords[r]) == Set(merged.cell_coords[r])
    end

    @testset "Common supercell" begin
        twice = make_supercell(base, (2,1,1))
        thrice = make_supercell(upper, (3,1,1))
        six = merge_complexes(twice, thrice)
        @test six.complex.rank_sizes == Dict(1=>6, 2=>6, 3=>18, 4=>18, 5=>6)
        @test abs(det(six.unit_cell)) ≈ 6 * abs(det(base.unit_cell))
        @test six.complex.categorical_features[1]["label"] == fill(6, 6)

        skew = make_supercell(base, SA[1 1 0; -1 1 0; 0 0 1])
        result = merge_complexes(skew, upper)
        @test abs(det(result.unit_cell)) ≈ abs(det(skew.unit_cell))
        @test all(norm(v) ≈ 1 for links in values(result.incidence_geo[3][2]) for v in links)
        @test_throws ArgumentError align_complexes(twice, thrice; max_expanded_cells=20)
        @test_throws ArgumentError align_complexes(base, upper; max_expanded_cells=0)
        invalid = deepcopy(upper)
        add_cell!(invalid, 2)
        @test_throws ArgumentError merge_complexes(base, invalid)
    end

    @testset "Independent results" begin
        merged.complex.categorical_features[1]["label"][1] = 0
        @test base.complex.categorical_features[1]["label"] == [6]
        @test PeriodicComplexEmbedding(base).unit_cell == base.unit_cell
        @test_throws ArgumentError add_cells!(upper, 1, -1)
    end
end

@testset "Exact lattice intersection" begin
    # Independently enumerate points in small boxes and test membership
    # in the two lattices, including negative determinants and shear.
    A = SA[2 1 0; 0 2 0; 0 0 1]
    B = SA[-1 0 1; 0 1 1; 0 0 3]
    M = PeriodicTopology._intersection(A, B)
    belongs(S, v) = all(isinteger, inv(Rational.(S)) * v)
    points = (SA[x,y,z] for x in -4:4, y in -4:4, z in -4:4)
    @test all(belongs(M, v) == (belongs(A, v) && belongs(B, v)) for v in points)
    @test abs(det(M)) == 12
end
