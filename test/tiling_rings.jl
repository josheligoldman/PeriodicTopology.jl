@testset "Strong rings in the lift" begin
    pt = PeriodicTopology
    net = pt._VoltageGraph(make_pcu_graph())
    bounded = pt._strong_rings(net, 3)
    @test isempty(bounded.rings)
    @test !bounded.complete
    @test bounded.bound == 3

    # In the ordinary quotient these squares have *zero* F₂ chains.
    squares = pt._strong_rings(net, nothing)
    @test squares.complete && squares.bound == 4
    @test length(squares.rings) == 3
    for word in squares.rings
        @test pt._ring_key(-reverse(word)) == pt._ring_key(circshift(word, 1)) == word
        @test length(pt._chain(net, pt._chord_voltages(net), word)) == 4
    end

    # A unimodular shear changes the presentation, not ring lengths.
    sheared = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 10000 0")
    shear = pt._strong_rings(pt._VoltageGraph(sheared), nothing)
    @test shear.complete && shear.bound == 4 && length(shear.rings) == 3

    # All twelve shortest bcu rings must survive even though their chains
    # have relations. A sequential, same-length basis test loses some.
    bcu = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 1 1")
    body = pt._strong_rings(pt._VoltageGraph(bcu), nothing)
    @test body.complete && body.bound == 4
    @test length(unique(body.rings)) == 12

    # Four parallel quotient edges, one contracted tree edge.
    dia = PeriodicGraph("3 1 2 0 0 0 1 2 0 0 1 1 2 0 1 0 1 2 1 0 0")
    diamond = pt._strong_rings(pt._VoltageGraph(dia), nothing)
    @test diamond.complete && diamond.bound == 6
    @test length(diamond.rings) == 4
    @test all(r -> length(r) == 6, diamond.rings)

    # Z³ is generated, but no triple of quotient edges is a lattice basis.
    mixed = PeriodicGraph("3 1 1 2 0 0 1 1 3 0 0 1 1 0 1 0 1 1 0 0 1")
    lengths = pt._strong_rings(pt._VoltageGraph(mixed), nothing)
    @test lengths.complete && lengths.bound == 5
    @test sort(length.(lengths.rings)) == [4,4,4,4,4,4,5,5]

    # Layers of square grids with both diagonals. The four diagonals
    # around a vertex form an isometric square equal to four triangles.
    grid = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 1 0 1 1 1 -1 0")
    layers = pt._strong_rings(pt._VoltageGraph(grid), nothing)
    @test layers.complete && layers.bound == 4
    @test sort(length.(layers.rings)) == [3,3,3,3,4,4,4,4]
    weak = only(filter(d -> !d.strong, layers.decisions))
    @test length(weak.boundary) == 4
end

@testset "Laurent module membership" begin
    pt = PeriodicTopology
    chain(offsets...) = Set(pt._RingTerm(1, SA[x,0,0]) for x in offsets)
    basis = [Tuple{pt._Offset,pt._Chain}[]]
    pt._complete_basis!(basis, [chain(0, 2)])
    # 1 + X is not divisible by 1 + X². A rational-function-field test
    # or a test forgetting translations would give a false positive.
    @test !isempty(pt._reduce_chain!(basis, chain(0, 1)))
    @test isempty(pt._reduce_chain!(basis, chain(-101, -99)))
    @test isempty(pt._reduce_chain!(basis, chain(-37, 37)))
    # The two generators overlap only after translating one of them.
    pt._complete_basis!(basis, [chain(-1, 2)])
    @test isempty(pt._reduce_chain!(basis, chain(0, 1)))
    @test !isempty(pt._reduce_chain!(basis, chain(0)))
end
