@testset "Strict corner angles and signed sides" begin
    pt = PeriodicTopology
    z = zero(pt._Offset)
    # Only the face lengths and signed occurrences enter the integer test.
    occurrence(f) = pt._Occurrence(f, 1, 1, z)
    function corner(lengths...)
        faces = (words=[1:n for n in lengths], occurrences=occurrence.(collect(eachindex(lengths))))
        return pt._cap_corner(faces, collect(eachindex(lengths)), 1)
    end
    @test corner(6, 100)
    for n in 3:5
        @test corner(4, 3, n)
        @test corner(4, n, 3)
    end
    @test !corner(4, 3, 6)
    @test !corner(4, 4, 4)
    @test !corner(4, 3, 3, 3)

    # One failing corner on one side leaves the opposite side untouched.
    faces = (words=[1:3, 1:4, 1:4], occurrences=occurrence.([1, 2, 3, 1, 2, 3]))
    links = [[[1, 2, 3], [-1, 4], [-2, -3, 5], [-4, 6], [-5, -6]]]
    sides = pt._cap_sides(faces, links)
    @test !pt._is_capped(sides, -1)
    @test pt._is_capped(sides, 1)
    @test pt._capped(faces, links)[1]
    @test_throws ErrorException pt._cap_sides(faces, [[[1]]])
    @test_throws ErrorException pt._cap_sides(faces, [[[1, 2]]])
end

@testset "Deletion in the lifted dual" begin
    pt = PeriodicTopology
    net = pt._VoltageGraph(make_pcu_graph())
    z, t = SA[0,0,0], SA[0,1,0]
    # Distinguish physical vertices entirely by their offsets.
    corners(ids, offset=z) = Set((1, SA[i,0,0] + offset) for i in ids)
    center = corners(1:6)
    rims = [corners(1:3), corners(4:6)]
    location = Dict(1=>(1,z), -1=>(2,t), 2=>(1,z), -2=>(3,-t))

    # Two tetrahedral leaves on disjoint end triangles ABC and QRS
    # of a center. Test an allowed star, a sibling pinch off the rims,
    # and a single leaf touching the center outside its rim.
    for (apex, valid) in [(8, true), (7, false), (1, false)]
        vertices = [center, corners([1,2,3,7], t), corners([4,5,6,apex], -t)]
        cache = pt._dual(net, vertices, rims, [1,1], location, nothing)
        @test pt._deletable(cache, trues(1)) == valid
        @test only(pt._removable(cache, trues(1))) == valid
        @test only(pt._batch_stars!(falses(1), cache, [(1, 1)], nothing)) == valid
        separate = pt._dual(net, vertices, rims, [1,2], location, nothing)
        @test pt._deletable(separate, BitVector([1,0]))
        @test pt._deletable(separate, BitVector([0,1])) == (apex != 1)
        @test pt._deletable(separate, trues(2)) == valid
    end

    # A nonzero-shift quotient cycle is still a cycle. The two
    # parallel families here are removable individually but not jointly.
    loop = pt._dual(net, [center], rims[1:1], [1], Dict(1=>(1,z), -1=>(1,t)), nothing)
    @test !pt._deletable(loop, trues(1))
    @test !only(pt._removable(loop, trues(1)))
    second = union(corners(1:3, t), corners(4:6, -t))
    parallel = pt._dual(net, [center, second], rims, [1,2],
                        merge(location, Dict(-2=>(2,-t))), nothing)
    @test all(pt._removable(parallel, trues(2)))
    @test !pt._deletable(parallel, trues(2))
end

@testset "Batch translated contacts when many families reuse the same tiles" begin
    pt = PeriodicTopology
    z = zero(pt._Offset)
    g = PeriodicGraph{3}(24)
    for i in 1:23
        add_edge!(g, PeriodicEdge{3}(i, i+1, z))
    end
    # Each pair of tile classes has eight possible relative translations.
    # Physical contact for a given shift is just one of the triangles.
    rims = [Set((v, z) for v in 3i-2:3i) for i in 1:8]
    a = Set((v, z) for v in 1:24)
    b = Set((v, SA[cld(v,3),0,0]) for v in 1:24)
    location = Dict(i => (1, z) for i in 1:8)
    for i in 1:8
        location[-i] = (2, SA[i,0,0])
    end
    cache = pt._dual(pt._VoltageGraph(g), [a, b], rims, 1:8, location, nothing)
    monitor = TilingMonitor()
    @test all(pt._removable(cache, trues(8), monitor))
    @test monitor.counts.batch_queries == 8
    @test !pt._deletable(cache, trues(8))
end

@testset "Caps and deletions on full catalogues" begin
    pt = PeriodicTopology
    fixtures = Dict{String,String}()
    for line in eachline(joinpath(@__DIR__, "fixtures", "caps.tsv"))
        name, key = split(line, '\t')
        fixtures[name] = key
    end
    fixtures["fcu"] = "3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0 1 1 1 0 1 1 1 1 1 0 1 1 1 1 1"
    for (name, expected) in [("fcu", 0), ("hcp", 1), ("tcj", 3), ("cap-tie", 14)]
        @testset "$name" begin
            data = pt._tiling_symmetry(PeriodicGraph(String(fixtures[name])))
            net = pt._VoltageGraph(data.graph)
            faces = pt._FaceSet(net, pt._strong_rings(net, nothing).rings)
            actions = pt._face_actions(faces, data.symmetries)
            orbits = pt._face_orbits(faces.words, actions)
            cat = pt._Catalogue(faces, actions, orbits, nothing)
            rotation = pt._rotation(faces, actions)
            cells = pt._reconstruct(faces, actions, rotation.succ, rotation.links)
            witness = (; faces, ids=collect(eachindex(faces.words)), cells...)
            cache = pt._coarsening(witness, cat.family)
            mask = trues(length(orbits))
            removable = pt._removable(cache, mask)
            @test count(removable) == expected
            for o in eachindex(mask)
                @test removable[o] == pt._deletable(cache, BitVector(eachindex(mask) .== o))
            end
            queries = [(o, pt._star_center(cache, o)) for o in eachindex(mask)
                       if !iszero(pt._star_center(cache, o))]
            @test pt._batch_stars!(falses(length(mask)), cache, queries, nothing) == removable
            @test pt._deletable(cache, removable) == (name != "cap-tie")
            if name != "cap-tie"
                forced = pt._forced_omissions(cache, removable)
                @test sum(o -> length(orbits[o]), forced; init=0) == Dict("fcu"=>0, "hcp"=>2, "tcj"=>6)[name]
                capped = pt._capped(faces, cells.links)
                @test all(f -> pt._forced_cap(faces, cells.links, f), findall(capped))
                name == "fcu" && @test all(capped)
            end
        end
    end
end
