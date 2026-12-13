function random_map(rng, g::PeriodicGraph{D}) where D
    M = Matrix{Int}(I, D, D)
    M[1,1] = -1
    if D > 1
        for _ in 1:3
            i, j = randperm(rng, D)[1:2]
            M[:, i] += rand(rng, (-2,-1,1,2)) * M[:, j]
        end
    end
    offsets = [SVector{D}(rand(rng, -5:5, D)) for _ in vertices(g)]
    return PeriodicGraphTransformation(offsets, randperm(rng, nv(g)), SMatrix{D,D}(M))
end

@testset "Canonical representatives" begin
    rng = MersenneTwister(101)
    # Small archive keys cover a single vertex, nontrivial permutations,
    # coplanar neighborhoods, and different coordination sequences.
    keys = [
        "3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0", # pcu
        "3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 1 1", # bcu
        "3 1 1 1 0 0 1 2 0 0 0 1 2 0 1 0 2 2 0 0 1", # cds
        "3 1 2 0 0 0 1 2 0 0 1 1 2 0 1 0 1 2 1 0 0", # dia
        "3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 0 1 1 1 1 1 0 1 1 1 1 1", # fcu
        "3 1 2 0 0 0 1 2 0 0 1 1 3 0 0 0 2 4 0 0 0 3 4 0 1 0 3 4 1 0 0", # ths
        "3 1 2 0 0 0 1 2 1 1 1 1 3 0 0 0 1 3 0 0 1 2 3 -1 0 0 2 3 0 -1 0", # nbo
        "3 1 2 0 0 0 1 3 0 0 0 1 4 0 0 0 2 3 1 0 0 2 4 0 -1 0 3 4 0 0 -1", # srs
        "3 1 2 0 0 0 1 2 1 0 0 1 3 0 0 0 1 3 0 1 0 2 3 -1 -1 -1 2 3 0 0 -1", # qtz
        "3 1 2 0 0 0 1 3 0 0 0 1 4 0 0 0 1 5 0 0 0 2 6 0 0 0 2 7 0 0 0 3 6 0 0 1 3 7 0 1 1 4 6 -1 0 1 4 7 0 0 1 5 6 -1 0 0 5 7 0 1 0", # bor
    ]
    for key in keys
        g = PeriodicGraph(key)
        for _ in 1:3
            h = random_map(rng, g)(g)
            representative, f = canonicalize(h)
            @test representative == g
            @test f(h) == g
            @test inv(f)(g) == h
            @test equiv_mapping(g, h)(g) == h
            @test canonical_key(h) == key
        end
        super = make_supercell(g, [2,1,1])
        moved = random_map(rng, super)(super)
        reduced, S = primitive_cell(moved)
        @test abs(det(S)) == 2
        @test nv(reduced) == nv(g)
        @test canonical_key(moved) == key
        @test canonical_key(moved; minimize=false) != key
        @test isnothing(equiv_mapping(g, moved))
    end

    @testset "Lower dimensions and coincident sites" begin
        for key in ("1 1 1 1", "2 1 2 0 0 1 2 0 1 1 2 1 0",
                    "1 1 1 1 1 2 0 1 3 0 2 3 0",
                    "2 1 1 1 0 1 2 0 0 1 3 0 0 1 4 0 0 1 2 0 1 1 3 0 1 1 4 0 1 2 3 0 0")
            g = PeriodicGraph(key)
            h = random_map(rng, g)(g)
            @test canonicalize(g).graph == canonicalize(h).graph
            @test equiv_mapping(g, h)(g) == h
            doubled = make_supercell(h, [2; ones(Int, ndims(h)-1)])
            @test canonical_key(doubled) == canonical_key(g)
        end
    end

    @test canonical_key(make_pcu_complex()) == first(keys)
    @test_throws DimensionMismatch canonicalize(PeriodicGraph("2 1 1 1 0"))
    @test_throws ArgumentError canonicalize(PeriodicGraph("1 1 1 2"))
    @test_throws ArgumentError canonicalize(PeriodicGraph("1 1 1 1 2 2 1"))
end
