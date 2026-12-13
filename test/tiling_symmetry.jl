@testset "Full point symmetry in the primitive presentation" begin
    symmetry = PeriodicTopology._tiling_symmetry
    pcu = make_pcu_graph()
    dia = PeriodicGraph("3 1 2 0 0 0 1 2 0 0 1 1 2 0 1 0 1 2 1 0 0")
    srs = PeriodicGraph("3 1 2 0 0 0 1 3 0 0 0 1 4 0 0 0 2 3 1 0 0 2 4 0 -1 0 3 4 0 0 -1")
    for (net, order) in ((pcu, 48), (dia, 48), (srs, 24))
        # An anisotropic input lattice hides some of the point symmetries.
        large = make_supercell(net, [2, 1, 1])
        shifts = [SA[i, 2, -i] for i in vertices(large)]
        change = PeriodicGraphTransformation(shifts, reverse(collect(vertices(large))),
                                             SA[1 2 -1; 0 1 1; 0 0 -1])
        g, supercell, actions = symmetry(change(large))
        @test nv(g) == nv(net)
        @test abs(det(supercell)) == 2
        @test length(actions) == order
        @test allunique(a.basis for a in actions)
        @test count(a -> det(a.basis) == 1, actions) == 24
        for a in actions
            @test isperm(a.image)
            @test all(edges(g)) do e
                u, v = e.src, e.dst.v
                t = a.basis * e.dst.ofs + a.shifts[v] - a.shifts[u]
                has_edge(g, PeriodicEdge(a.image[u], a.image[v], t))
            end
        end
    end

    # Equal equilibrium coordinates alone do not imply a hidden symmetry.
    chain = PeriodicGraph(string(pcu) * " 1 2 0 0 0 2 3 0 0 0 3 4 0 0 0")
    @test length(symmetry(chain).symmetries) == 48
    twins = PeriodicGraph(string(pcu) * " 1 2 0 0 0 1 3 0 0 0")
    @test_throws ArgumentError symmetry(twins)
    @test_throws ArgumentError symmetry(make_supercell(twins, [2, 1, 1]))
    @test_throws ArgumentError symmetry(PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 2 0 0"))
    @test_throws DimensionMismatch symmetry(PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0"))
end
