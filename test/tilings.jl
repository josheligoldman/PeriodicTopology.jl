@testset "Cubic tiling" begin
    g = make_pcu_graph()
    result = tiling_search(g)
    @test result isa TilingResult
    @test result.status == :unique
    @test result.complete
    solution = only(result.solutions)
    @test length(sprint(show, result)) < 100
    @test result.score.T == result.upper_bound == 1
    @test verify_tiling(g, result)
    witness = solution.certificate
    @test length(witness.actions) == length(witness.tile_maps) == 48
    @test length(only(witness.links)) == 8
    @test length(only(witness.lift.tiles)) == 6
    @test length(unique([(abs(f), p) for (f, (_, p)) in witness.lift.location])) == 6
    cube = only(witness.spheres)
    @test (cube.V, cube.E, cube.F) == (8, 12, 6)

    c = natural_tiling(g)
    @test c == solution.complex
    @test c.rank_sizes == Dict(1=>1, 2=>3, 3=>3, 4=>1)
    @test [length(c.incidence[4][r][1]) for r in 1:3] == [8, 12, 6]
    @test all(rs -> length(rs) == 4, values(c.incidence[2][3]))
    @test all(rs -> length(rs) == 2, values(c.incidence[3][4]))
    @test PeriodicGraph(c, 1, 2, AdjacencyMode()) == g
    base, _ = cubic_pair()
    merged = merge_complexes(base, c)
    @test merged.complex.rank_sizes == Dict(1=>1, 2=>1, 3=>3, 4=>3, 5=>1)
    @test only(merged.cell_coords[5]) ≈ SA[0.5, 0.5, 0.5]

    large = make_supercell(g, [2, 1, 1])
    moved = random_map(MersenneTwister(82), large)(large)
    again = tiling_search(moved)
    @test abs(det(again.supercell)) == 2
    @test again.score == result.score
    @test verify_tiling(moved, again)
    @test canonical_key(only(again.solutions).complex) == canonical_key(g)

    # A permutation with multiple cycles at an edge is not a rotation.
    invalid = deepcopy(result)
    only(invalid.solutions).certificate.successor .= eachindex(witness.successor)
    @test !verify_tiling(g, invalid)
    pop!(only(invalid.solutions).complex.incidence[4][1][1])
    only(invalid.solutions).certificate.successor .= witness.successor
    @test !verify_tiling(g, invalid)
end

@testset "Face-orbit selection and reconstruction" begin
    # bcu has two strong-ring orbits. Taking both gives a nonplanar link.
    # qtz has 18 rings, with different lengths. Its winning set mixes both.
    cases = [
        ("bcu", "3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 1 1", 12, (6,3)),
        ("dia", "3 1 2 0 0 0 1 2 0 0 1 1 2 0 1 0 1 2 1 0 0", 4, (4,2)),
        ("fcu", "3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 0 1 1 1 1 1 0 1 1 1 1 1", 8, (8,3)),
        ("qtz", "3 1 2 0 0 0 1 2 1 0 0 1 3 0 0 0 1 3 0 1 0 2 3 -1 -1 -1 2 3 0 0 -1", 18, (6,3)),
        ("srs", "3 1 2 0 0 0 1 3 0 0 0 1 4 0 0 0 2 3 1 0 0 2 4 0 -1 0 3 4 0 0 -1", 6, (6,4)),
    ]
    for (name, key, count, objective) in cases
        @testset "$name" begin
            g = PeriodicGraph(key)
            r = tiling_search(g)
            @test r.status == :unique
            @test (length(only(r.solutions).certificate.ids), r.score.T) == objective
            @test length(r.enumeration.rings) == count
            @test verify_tiling(g, r)
            @test PeriodicGraph(only(r.solutions).complex, 1, 2, AdjacencyMode()) == r.graph
            @test all(s -> s.V - s.E + s.F == 2, only(r.solutions).certificate.spheres)
        end
    end

    # Subdivide each cubic edge. Every midpoint link consists of two
    # vertices with four parallel edges, all of which must be retained.
    g = PeriodicGraph("3 1 2 0 0 0 1 2 1 0 0 1 3 0 0 0 1 3 0 1 0 1 4 0 0 0 1 4 0 0 1")
    r = tiling_search(g)
    @test r.score.T == 1
    @test verify_tiling(g, r)
    @test length.(only(r.solutions).certificate.links) == [8,4,4,4]
    @test all(region -> length(region) == 2, only(r.solutions).certificate.links[2])
end

@testset "Lifted side consistency" begin
    lift = PeriodicTopology._lift_sides
    t = SA[1,0,0]
    @test isnothing(lift(Dict(1=>[(1,t)])))
    @test isnothing(lift(Dict(1=>[(2,t), (2,-t)], 2=>[(1,-t), (1,t)])))
    @test lift(Dict(1=>[(2,t)], 2=>[(1,-t)])).location[2] == (1,t)
end

@testset "Cooperative tiling deadlines and stage times" begin
    g = make_pcu_graph()
    @test_throws ArgumentError TilingMonitor(timeout=0)
    @test_throws ArgumentError TilingMonitor(timeout=Inf)
    expired = TilingMonitor(timeout=1e-12)
    @test tiling_search(g; monitor=expired).statistics.timeout_stage == :input
    interrupted = tiling_profile(expired)
    @test interrupted[:input] > 0
    @test tiling_profile(expired) == interrupted
    m = TilingMonitor()
    @test m.counts.rotation_states == 0
    r = tiling_search(g; monitor=m)
    @test r.status == :unique
    states = m.counts.rotation_states
    @test states > 0
    @test m.counts.complete_rotations > 0
    @test verify_tiling(g, r; monitor=m)
    @test m.counts.rotation_states == states
    times = tiling_profile(m)
    @test !haskey(times, :moments)
    @test r.statistics.n_variance == r.statistics.n_found == 1
    @test isnothing(r.statistics.moment_coefficients) && isnothing(r.statistics.moment_order)
    @test all(stage -> times[stage] >= 0, (:symmetry, :rings, :orbits, :selection,
              :rotations, :reconstruction, :torus, :factorization, :realizations,
              :mean, :variance, :complex, :verification))
    @test tiling_profile(m) == times
    @test only(r.solutions).complex == natural_tiling(g)
end
