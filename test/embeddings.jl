#  PeriodicComplexEmbedding: construction

@testset "Embedding constructors" begin
    # Dict-only 1-arg: identity unit cell auto-generated
    pce0 = PeriodicComplexEmbedding(Dict{Int, Vector{SVector{2, Float64}}}(1 => [SA[0.2, 0.3]]); wrap=false)
    @test pce0.unit_cell == I2
    @test pce0.cell_coords[1] == [SA[0.2, 0.3]]

    # 2-arg: coords + explicit unit cell
    uc = SA[2.0 0.0; 0.0 3.0]
    pce1 = PeriodicComplexEmbedding(Dict(1 => [SA[0.1, 0.2]]), uc)
    @test pce1.unit_cell == uc
    # no incidence, so incidence_geo is empty
    @test isempty(pce1.incidence_geo)

    # 3-arg: complex + coords + unit cell — fills incidence_geo
    c = PeriodicComplex{2}(Dict(1 => 2))
    add_incidence!(c, 1, 1, 1, 2, SA[0, 0])
    pce = PeriodicComplexEmbedding(c, Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]]), I2)
    @test pce.incidence_geo[1][1][1] ≈ [SA[0.5, 0.0]]
    @test pce.incidence_geo[1][1][2] ≈ [SA[-0.5, 0.0]]

    # wrap=false preserves out-of-cell fractional coordinates
    coords_oob = Dict{Int, Vector{SVector{2, Float64}}}(1 => [SA[1.8, -0.4]])
    pce_nw = PeriodicComplexEmbedding(coords_oob; wrap=false)
    @test pce_nw.cell_coords[1][1] == SA[1.8, -0.4]

    # wrap=true snaps fractional coords into [0, 1)
    pce_w = PeriodicComplexEmbedding(coords_oob; wrap=true)
    @test pce_w.cell_coords[1][1] ≈ SA[0.8, 0.6]

    # wrap=true is a no-op when coords are already inside [0, 1)
    c_edge = PeriodicComplex{2}(Dict(1 => 2))
    add_incidence!(c_edge, 1, 1, 1, 2, SA[0, 0])
    base = PeriodicComplexEmbedding(c_edge, Dict(1 => [SA[0.1, 0.0], SA[0.6, 0.0]]), I2)
    same  = PeriodicComplexEmbedding(c_edge, Dict(1 => [SA[0.1, 0.0], SA[0.6, 0.0]]); wrap=true)
    @test same.cell_coords[1] ≈ base.cell_coords[1]
    @test same.incidence_geo[1][1][1] ≈ base.incidence_geo[1][1][1]

    # Reconstruction: PCE → (same complex, same coords) via the copy constructor
    rebuilt = PeriodicComplexEmbedding(base; wrap=false)
    @test embedding_fields_match(rebuilt, base)

    # Type aliases
    @test pce isa PeriodicComplexEmbedding2D{Float64}
end

#  Embedding cell management

@testset "Embedding: add_rank!, add_cell!" begin
    pce = PeriodicComplexEmbedding(Dict{Int, Vector{SVector{2, Float64}}}(1 => [SA[0.1, 0.2]]))
    add_rank!(pce, 2)
    @test pce.complex.rank_sizes[2] == 0
    @test isempty(pce.cell_coords[2])
    @test isempty(pce.incidence_geo[2])
    @test isempty(pce.adjacency_geo[2])
    @test_throws ArgumentError add_rank!(pce, 1)

    # add_cell! returns the new index and appends coord
    idx = add_cell!(pce, 2, SA[0.5, 0.5])
    @test idx == 1 && pce.cell_coords[2][1] == SA[0.5, 0.5]
    idx2 = add_cell!(pce, 2, SA[0.0, 0.5])
    @test idx2 == 2 && pce.cell_coords[2][2] == SA[0.0, 0.5]
end

#  incidence_geo computation

@testset "incidence_geo" begin
    # Basic displacement (unit identity cell)
    c = PeriodicComplex{2}(Dict(1 => 2))
    add_incidence!(c, 1, 1, 1, 2, SA[0, 0])
    pce = PeriodicComplexEmbedding(c, Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]]), I2)
    @test pce.incidence_geo[1][1][1] ≈ [SA[0.5, 0.0]]
    @test pce.incidence_geo[1][1][2] ≈ [SA[-0.5, 0.0]]

    # Periodic offset contributes additively
    c = PeriodicComplex{2}(Dict(1 => 2))
    add_incidence!(c, 1, 1, 1, 2, SA[1, 0])
    pce = PeriodicComplexEmbedding(c, Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]]), I2)
    @test pce.incidence_geo[1][1][1] ≈ [SA[1.5, 0.0]]

    # Non-identity unit cell scales fractional → Cartesian
    uc = SA[2.0 0.0; 0.0 3.0]
    c = PeriodicComplex{2}(Dict(1 => 2))
    add_incidence!(c, 1, 1, 1, 2, SA[0, 0])
    pce = PeriodicComplexEmbedding(c, Dict(1 => [SA[0.0, 0.0], SA[0.5, 1/3]]), uc)
    @test pce.incidence_geo[1][1][1] ≈ [SA[1.0, 1.0]]

    # Missing coords for one rank → empty inner dict, not an error
    c = PeriodicComplex{2}(Dict(1 => 1, 2 => 1))
    add_incidence!(c, 1, 1, 2, 1, SA[0, 0])
    pce = PeriodicComplexEmbedding(c, Dict(1 => [SA[0.0, 0.0]]), I2)  # no rank-2 coords
    @test isempty(pce.incidence_geo[1][2])
    @test isempty(pce.incidence_geo[2][1])
end

#  adjacency_geo computation

@testset "adjacency_geo" begin
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0]); add_incidence!(c, 2, 1, 1, 2, SA[0, 0])
    add_adjacency!(c, 1, 2)
    pce = PeriodicComplexEmbedding(c,
        Dict(1 => [SA[0.0, 0.0], SA[0.5, 0.0]], 2 => [SA[0.25, 0.0]]), I2)

    g1 = pce.adjacency_geo[1][2][1][1]
    @test g1[1] ≈ SA[-0.25, 0.0]  # src - through
    @test g1[2] ≈ SA[ 0.25, 0.0]  # dst - through
    @test g1[3] ≈ SA[ 0.50, 0.0]  # dst - src

    g2 = pce.adjacency_geo[1][2][2][1]
    @test g2[1] ≈ SA[ 0.25, 0.0]
    @test g2[3] ≈ SA[-0.50, 0.0]

    # Invariant: g[3] == g[2] - g[1]  (algebraically always true)
    @test g1[3] ≈ g1[2] - g1[1]
    @test g2[3] ≈ g2[2] - g2[1]

    # reindex_ranks remaps keys, values unchanged
    pce_ri = reindex_ranks(pce, Dict(1 => 10, 2 => 20))
    @test !haskey(pce_ri.adjacency_geo, 1)
    g_ri = pce_ri.adjacency_geo[10][20][1][1]
    @test g_ri[1] ≈ g1[1] && g_ri[3] ≈ g1[3]

    # permute_rank on adj rank: new-v1 geometry matches old-v2
    pce_p = permute_rank(pce, 1, [2, 1])
    @test all(a ≈ b for (a, b) in zip(pce_p.adjacency_geo[1][2][1][1], g2))

    # change_basis rotates Cartesian vectors
    pce_b = change_basis(pce, SA[0 1; 1 0])
    g_b = pce_b.adjacency_geo[1][2][1][1]
    @test g_b[1] ≈ SA[0.0, -0.25]
    @test g_b[3] ≈ SA[0.0,  0.50]
end

#  Embedding transformations

@testset "Embedding transformations" begin
    c = PeriodicComplex{2}(2); add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0]); add_incidence!(c, 2, 1, 1, 2, SA[0, 0])
    coords = Dict(1 => [SA[0.1, 0.2], SA[0.8, 0.9]], 2 => [SA[0.5, 0.5]])
    pce = PeriodicComplexEmbedding(c, coords; wrap=false)

    # shift_ranks remaps all dict keys
    pce_sh = shift_ranks(pce, 5)
    @test haskey(pce_sh.cell_coords, 6) && !haskey(pce_sh.cell_coords, 1)
    @test pce_sh.cell_coords[6] == coords[1]
    @test haskey(pce_sh.incidence_geo, 7) && haskey(pce_sh.incidence_geo[7], 6)

    # translate_cells updates only the chosen rank's coords, leaves original untouched
    shifts = [SA[1.0, 0.0], SA[0.0, 1.0]]
    pce_t = translate_cells(pce, 1, shifts)
    @test pce_t.cell_coords[1][1] ≈ SA[1.1, 0.2]
    @test pce_t.cell_coords[2] == pce.cell_coords[2]   # rank-2 untouched
    @test pce.cell_coords[1][1] == SA[0.1, 0.2]        # original untouched (no aliasing)

    # permute_rank swaps coordinates
    pce_p = permute_rank(pce, 1, [2, 1])
    @test pce_p.cell_coords[1][1] == pce.cell_coords[1][2]

    # change_basis transforms fractional coords
    pce_b = change_basis(pce, SA[0 1; 1 0])
    @test pce_b.cell_coords[1][1] == SA[0.2, 0.1]
    # and rotates the unit cell matrix: swap basis → swap rows
    @test pce_b.unit_cell == SA[0.0 1.0; 1.0 0.0] * I2 * inv(SA[0.0 1.0; 1.0 0.0])

    # change_basis roundtrip preserves everything
    B = SA[1 1; 0 1]; B⁻¹ = SA[1 -1; 0 1]
    pce_bb = change_basis(change_basis(pce, B), B⁻¹)
    @test embedding_fields_match(pce_bb, pce)

    # permute roundtrip
    pce_pp = permute_rank(permute_rank(pce, 1, [2, 1]), 1, [2, 1])
    @test embedding_fields_match(pce_pp, pce)
end

#  PeriodicGraphTransformation and PeriodicComplexTransformation

@testset "Graph/complex transformations" begin
    # PGT on PeriodicComplex
    c = make_single_edge_complex()
    pgt = PeriodicGraphTransformation([SA[1, 0], SA[0, -1]], [2, 1], SA[0 1; 1 0])
    c_pgt = pgt(c)
    @test c_pgt != c
    @test inv(pgt)(c_pgt) == c

    # PGT on PeriodicComplexEmbedding: coords roundtrip through inverse
    coords = Dict(1 => [SA[0.1, 0.2], SA[0.8, 0.9]], 2 => [SA[0.5, 0.5]])
    pce = PeriodicComplexEmbedding(c, coords; wrap=false)
    pce_t = pgt(pce)
    @test inv(pgt)(pce_t).cell_coords[1] ≈ pce.cell_coords[1]

    # PeriodicComplexTransformation: identity PCT is a no-op
    pct = PeriodicComplexTransformation{2, 4}(
        Dict(1 => [1, 2], 2 => [1]),
        Dict(1 => [SA[0, 0], SA[0, 0]], 2 => [SA[0, 0]]),
        SA[1 0; 0 1],
    )
    @test pct(c) == c
    @test embedding_fields_match(pct(pce), pce)

    # PeriodicComplexTransformation on embedding carries through unit_cell change
    pct2 = PeriodicComplexTransformation{2, 4}(
        Dict(1 => [2, 1], 2 => [1]),
        Dict(1 => [SA[0, 0], SA[0, 0]], 2 => [SA[0, 0]]),
        SA[1 1; 0 1],
    )
    pce_t = pct2(pce)
    @test pce_t.cell_coords[1][1] ≈ SA[1 1; 0 1] * pce.cell_coords[1][2]
end
