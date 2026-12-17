@testset "Abstract shell corners before lifted coordinate tests" begin
    pt = PeriodicTopology
    net = pt._VoltageGraph(make_pcu_graph())
    faces = pt._FaceSet(net, pt._strong_rings(net, nothing).rings)
    actions = pt._face_actions(faces, pt._tiling_symmetry(net.graph).symmetries)
    (; succ, links) = pt._rotation(faces, actions)
    cube = pt._reconstruct(faces, actions, succ, links)
    @test length(unique(only(cube.spheres).corners)) == 8
    @test all(f -> cube.lift.location[f] != cube.lift.location[-f], eachindex(faces.words))

    # Keep the same six squares, abstract corners and edge pairings, but
    # assign gains x, y, x+y. Opposite corners now meet at one physical
    # point. Test the shell check in isolation on this degenerate marking.
    flat = pt._VoltageGraph(PeriodicGraph("3 1 1 1 0 0 1 1 0 1 0 1 1 1 1 0"))
    pinched = pt._FaceSet(flat, faces.words)
    lift = pt._lift_sides(pt._side_graph(pinched, succ))
    @test !isnothing(lift)
    corners = [pt._corner(pinched, lift.location, first(region)) for region in only(links)]
    @test length(corners) == 8 && length(unique(corners)) == 7
    @test isnothing(pt._shell_vertices(pinched, lift, links))
    @test isnothing(pt._manifold(pinched, lift, links))

    # A false action is an internal inconsistency, not an exclusion that
    # the primary search may learn and use to reject other face sets.
    bad = deepcopy(first(actions))
    f = first(bad.faces)
    bad.faces[1] = pt._FaceImage(f.face, f.orientation, f.shift + SA[1,0,0])
    @test_throws ErrorException pt._tile_images(bad, cube.lift)
end

@testset "Simple spherical regions and signed transports" begin
    pt = PeriodicTopology
    # Two parallel arcs between opposite germs bound two distinct digons.
    faces = (; net=(; out=[[1,-1]]), corners=[[(1,-1),(2,-2)]],
             occurrences=fill((; edge=1), 2), incident=[[1,2]])
    succ = [2,1]
    links = pt._spherical_links(faces, succ, succ)
    @test length.(only(links)) == [2,2]

    # Doubling every edge in a four-germ path gives four planar regions.
    # Euler passes, but the outer walk revisits both internal germs.
    pinched = (; net=(; out=[[1,-1,2,-2]]), incident=[[1,2,3,4],[5,6]],
               corners=[[(1,5),(2,6),(3,-3),(4,-4),(-1,-5),(-2,-6)]],
               occurrences=[(; edge=i <= 4 ? 1 : 2) for i in 1:6])
    succ = [2,3,4,1,6,5]
    @test isnothing(pt._spherical_links(pinched, succ, invperm(succ)))

    # A reversed edge cancels a negative determinant and preserves the
    # positive order. Either reversal on its own would require its mirror.
    triple = (; net=(; out=[[1,-1]]), incident=[[1,2,3]],
              corners=[[(1,-1),(2,-2),(3,-3)]], occurrences=fill((; edge=1), 3))
    action = (; orientation=-1, edges=[-1], occurrences=[1,2,3])
    succ = [2,3,1]
    @test pt._checked_rotation(triple, [action], succ, nothing).succ == succ
    for orientation in (0, 1)
        bad = merge(action, (; orientation))
        @test_throws ErrorException pt._checked_rotation(triple, [bad], succ, nothing)
    end
end
