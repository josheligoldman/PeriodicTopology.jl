@testset "Natural cut comparisons" begin
    pt = PeriodicTopology
    placement(id, side; carrier=1) = pt._Placement(id, carrier, SA[0,0,0], BitSet(side))
    a = placement(1, 2:3)
    b = placement(2, 3:4)
    c = placement(3, 4:5)
    @test pt._crosses(a, b) && pt._crosses(b, c) && !pt._crosses(a, c)
    @test !pt._crosses(a, placement(2, 3:4; carrier=2))
    @test !pt._crosses(a, placement(2, 2:4))

    # A defeats B, and B still defeats C even though it has lost to A.
    orbit(p, n) = pt._CutOrbit(p.rim, [p], n)
    eligible = [orbit(a, 4), orbit(b, 5), orbit(c, 6)]
    for order in (eligible, reverse(eligible))
        cuts = pt._cut_competition(order, nothing)
        @test only(cuts.survivors).family == 1
        @test sort([l.loser.rim for l in cuts.losses]) == [2, 3]
        @test all(l -> allunique(l.intersections), cuts.losses)
    end
    tied = pt._cut_competition([orbit(a, 5), orbit(b, 5)], nothing)
    @test isempty(tied.survivors) && length(tied.losses) == 2
    alternatives = pt._cut_competition([orbit(a, 4), orbit(placement(1, 2:3; carrier=2), 4)], nothing)
    @test length(alternatives.survivors) == 2

    # Either cut alone is legal. Jointly they isolate a chamber with
    # lengths 6, 4, 4. Test the actual inherited multiset, not just rims.
    outer = placement(4, 2:4)
    tree(cuts, n=4, lengths=fill(6, 6)) = pt._chambers(_ -> n, lengths, cuts, nothing)
    @test !isnothing(tree([outer]))
    @test !isnothing(tree([b]))
    @test isnothing(tree([outer, b]))
    @test isnothing(tree([a, b], 6))
    @test isnothing(tree([outer], 4, [6, 6, 4, 4, 4, 4]))
    @test tree([b, outer], 6).parent == [0,1,2]
end

@testset "Shared rim arcs in a translated carrier" begin
    # Merge three cubes in a 2 × 2 × 1 marking into an L-shaped carrier.
    # Delete two squares meeting along a vertical edge. Swapping x,y
    # exchanges the cuts, so one orbit restores both disks at once.
    pt = PeriodicTopology
    g = make_supercell(make_pcu_graph(), [2,2,1])
    net = pt._VoltageGraph(g)
    shift = fill(SA[0,0,0], 4)
    id = pt._NetSymmetry([1,2,3,4], shift, SA[1 0 0; 0 1 0; 0 0 1])
    swap = pt._NetSymmetry([1,3,2,4], shift, SA[0 1 0; 1 0 0; 0 0 1])
    words = pt._strong_rings(net, 4).rings
    faces = pt._FaceSet(net, words)
    actions = pt._face_actions(faces, [id, swap])
    cat = pt._Catalogue(faces, actions, pt._face_orbits(words, actions), nothing)
    r = pt._rotation(faces, actions)
    geometry = pt._reconstruct(faces, actions, r.succ, r.links)
    original = (; faces, actions, geometry, ids=collect(eachindex(words)))
    removed = findall(words) do word
        es = net.edges[abs.(word)]
        any(e -> e.src == e.dst.v == 1, es) && any(e -> e.src == 1 &&
            e.dst.v != 1 && !iszero(e.dst.ofs), es)
    end
    @test length(removed) == 2
    kept = setdiff(original.ids, removed)
    parent = pt._natural_parent(cat, original, kept, nothing)
    @test sort(length.(parent.geometry.lift.tiles)) == [6,14]
    choices = pt._cut_choices(cat, parent, nothing)
    orbit = only(choices.survivors)
    @test length(orbit.placements) == 2
    @test isempty(choices.losses)
    @test isnothing(pt._subdivide(cat, parent, [orbit, orbit], nothing))
    restored = pt._subdivide(cat, parent, [orbit], nothing)
    @test restored.geometry.successor == original.geometry.successor
    @test restored.geometry.lift == original.geometry.lift
    @test pt._inserted_placements(restored, parent, nothing) ==
          pt._placement_key.(orbit.placements)
    @test isnothing(pt._parent_comparison(cat, restored, kept, nothing).loss)
end

@testset "A longer missing rim on a cube" begin
    pt = PeriodicTopology
    g = make_pcu_graph()
    net = pt._VoltageGraph(g)
    words = pt._natural_rings(net, 6).rings
    faces = pt._FaceSet(net, words)
    actions = pt._face_actions(faces, pt._tiling_symmetry(g).symmetries)
    cat = pt._Catalogue(faces, actions, pt._face_orbits(words, actions), nothing)
    ids = findall(w -> length(w) == 4, words)
    squares, group = pt._restriction(cat, ids)
    r = pt._rotation(squares, group)
    geometry = pt._reconstruct(squares, group, r.succ, r.links)
    cube = (; faces=squares, actions=group, geometry, ids)
    missing = only(pt._cut_orbits(cat, cube, nothing))
    @test missing.length == 6 && length(missing.placements) == 4
    @test all(p -> length(p.side) == 3, missing.placements)
    @test isempty(pt._cut_choices(cat, cube, nothing).eligible)
    @test isnothing(pt._chambers(_ -> 6, fill(4, 6), missing.placements[1:1], nothing))
end
