@testset "Delaney–Dress symbol invariance" begin
    graphs = read_arc(joinpath(@__DIR__, "io", "fixtures", "nets.arc"))
    rng = MersenneTwister(934)
    @testset "$name" for name in ("pcu", "dia", "qtz", "srs")
        c = natural_tiling(graphs[name])
        symbol = dress_symbol(c)
        @test isvalid(symbol)
        @test length(symbol) == size(symbol.s, 1) == size(symbol.m, 1)
        @test hash(deepcopy(symbol)) == hash(symbol)

        # The only required input is downward incidence between consecutive ranks.
        empty!(c.adjacency)
        for (r, targets) in c.incidence
            filter!(p -> first(p) == r-1, targets)
        end
        @test dress_symbol(c) == symbol
        for rank in 1:4
            n = c.rank_sizes[rank]
            c = permute_rank(c, rank, randperm(rng, n))
            shifts = [SVector{3}(rand(rng, -10:10, 3)) for _ in 1:n]
            c = translate_cells(c, rank, shifts)
        end
        @test dress_symbol(c) == symbol
        for rank in 2:4, boundary in values(c.incidence[rank][rank-1])
            shuffle!(rng, boundary)
        end
        @test dress_symbol(c) == symbol
        c = change_basis(c, SA[0 1 0; 1 0 0; 2 -3 1])
        @test dress_symbol(c) == symbol
        @test dress_symbol(make_supercell(c, SA[2 1 0; 0 1 -1; 0 0 2])) == symbol

        # Canonical numbering is independent of the order of compact chambers.
        for _ in 1:10
            perm = randperm(rng, length(symbol))
            relabeled = DressSymbol(invperm(perm)[symbol.s[perm, :]], symbol.m[perm, :])
            @test PeriodicTopology._canonical_symbol(relabeled) == symbol
        end
    end
end

@testset "Tiling boundary errors" begin
    cube = natural_tiling(make_pcu_graph())
    @test_throws ArgumentError dress_symbol(make_pcu_complex())
    for rank in 2:4
        incomplete = deepcopy(cube)
        pop!(incomplete.incidence[rank][rank-1][1])
        @test_throws ArgumentError dress_symbol(incomplete)
    end
    duplicate = deepcopy(cube)
    edges = duplicate.incidence[3][2][1]
    push!(edges, first(edges))
    @test_throws ArgumentError dress_symbol(duplicate)
    orphan = deepcopy(cube)
    add_cell!(orphan, 1)
    @test_throws ArgumentError dress_symbol(orphan)

    # Two disjoint copies have valid local incidence but no common traversal.
    copies = PeriodicComplex{3}(Dict(r => 2n for (r, n) in cube.rank_sizes))
    for r in 2:4, (i, links) in cube.incidence[r][r-1], link in links, copy in 0:1
        src = i + copy * cube.rank_sizes[r]
        dst = link.dst.index + copy * cube.rank_sizes[r-1]
        add_di_incidence!(copies, r, src, r-1, dst, link.dst.ofs)
    end
    @test_throws ArgumentError dress_symbol(copies)
end

@testset "Symbol axioms" begin
    s = [2 1 1 2; 1 2 2 1]
    m = [6 2 6; 6 3 6]
    @test isvalid(DressSymbol(s, m))
    @test !isvalid(DressSymbol(zeros(Int, 0, 4), zeros(Int, 0, 3)))
    @test !isvalid(DressSymbol(s, s))
    @test !isvalid(DressSymbol(s .- 1, m))
    @test !isvalid(DressSymbol(s, -m))
    @test !isvalid(DressSymbol([1 1 1 2; 1 2 2 1], m))  # not an involution
    @test !isvalid(DressSymbol([1 1 1 1; 2 2 2 2], m))  # disconnected
    @test !isvalid(DressSymbol([2 1 1 1; 1 2 3 2; 3 3 2 3], fill(6, 3, 3)))  # noncommuting
    @test !isvalid(DressSymbol(s, [6 2 6; 8 3 6]))  # inconsistent on an orbit
    @test !isvalid(DressSymbol(s, [5 2 6; 5 3 6]))  # indivisible by the period
end
