@testset "Vertex-link pruning" begin
    pt = PeriodicTopology

    # K₃,₃ passes the density test. Dropping an optional face could repair
    # nonplanarity, so only a fixed selection can be ruled out here.
    k33 = complete_bipartite_graph(3, 3)
    @test ne(k33) <= 3nv(k33) - 6
    @test isnothing(pt._link_rejection(k33, false))
    @test pt._link_rejection(k33, true) == :planarity_rejections
    @test pt._link_rejection(complete_graph(5), true) == :planarity_rejections

    # Two triangles joined at a single germ have full coverage and a cut
    # vertex. Deleting corners cannot repair it while retaining all germs.
    bowtie = SimpleGraph(5)
    for (a, b) in ((1, 2), (2, 3), (3, 1), (3, 4), (4, 5), (5, 3))
        add_edge!(bowtie, a, b)
    end
    for selected in (false, true)
        @test pt._link_rejection(bowtie, selected) == :articulation_rejections
        @test pt._link_rejection(SimpleGraph(3), selected) == :disconnected_rejections
    end

    # The three quotient loops at the cubic vertex give six distinct germs.
    net = pt._VoltageGraph(make_pcu_graph())
    squares = pt._strong_rings(net, nothing).rings
    @test pt._admissible_links(pt._FaceSet(net, squares); selected=true)
    @test !pt._admissible_links(pt._FaceSet(net, squares[1:1]); selected=false)

    # A subdivided cubic edge has a midpoint link with four parallel corners.
    # Collapsing them for graph tests must not destroy their multiplicity.
    grid = PeriodicGraph("3 1 2 0 0 0 1 2 1 0 0 1 3 0 0 0 1 3 0 1 0 1 4 0 0 0 1 4 0 0 1")
    split = pt._VoltageGraph(grid)
    faces = pt._FaceSet(split, pt._strong_rings(split, nothing).rings)
    @test pt._admissible_links(faces; selected=true)
    @test length.(faces.corners) == [12, 4, 4, 4]
end
