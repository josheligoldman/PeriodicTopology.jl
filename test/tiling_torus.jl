@testset "Marked torus group decision" begin
    net = PeriodicTopology._VoltageGraph(make_pcu_graph())
    squares = [[1, 2, -1, -2], [1, 3, -1, -3], [2, 3, -2, -3]]
    decide = PeriodicTopology._torus_test
    verify = PeriodicTopology._verify_torus_certificate

    cube = decide(net, squares)
    @test cube.status == :yes
    @test verify(net, squares, cube.certificate)
    @test !verify(net, squares, merge(cube.certificate, (; rounds=0)))
    @test decide(net, squares; limit=0).status == :unknown
    @test_throws ArgumentError decide(net, squares; limit=-1)
    @test_throws ArgumentError decide(net, [[1, 2, -1]])

    # Test the group gate separately from the manifold checks. Removing
    # one commutator leaves H₁ = Z³, but π₁ = F₂ × Z has a nonabelian image.
    fewer = squares[2:3]
    obstruction = decide(net, fewer)
    @test obstruction.status == :no
    @test verify(net, fewer, obstruction.certificate)
    @test !verify(net, squares, obstruction.certificate)
    trivial = merge(obstruction.certificate, (; images=[[1, 2] for _ in 1:3]))
    @test !verify(net, fewer, trivial)

    # Commuting with both a² and a³ implies commuting with a. This takes
    # several rounds of consequences and cannot be decided by word matching.
    rectangles = [fewer; [[1, 1, 2, -1, -1, -2], [1, 1, 1, 2, -1, -1, -1, -2]]]
    proof = decide(net, rectangles; limit=100)
    @test proof.status == :yes
    @test verify(net, rectangles, proof.certificate)
    @test decide(net, rectangles; limit=proof.certificate.rounds - 1).status == :unknown

    # The tree contraction must respect a nontrivial marking, including
    # repeated quotient edges and distinct translates of the same square.
    large = PeriodicTopology._VoltageGraph(make_supercell(make_pcu_graph(), [2, 1, 1]))
    faces = PeriodicTopology._strong_rings(large, 4).rings
    cover = decide(large, faces; limit=100)
    @test cover.status == :yes
    @test verify(large, faces, cover.certificate)
end
