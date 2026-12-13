@testset "WebGavrog tiling export" begin
    graphs = read_arc(joinpath(@__DIR__, "fixtures", "nets.arc"))
    tilings = Dict(k => natural_tiling(g) for (k, g) in graphs if g isa PeriodicGraph{3})
    cube = tilings["pcu"]
    output = sprint(write_3dt, cube)
    @test startswith(output, "TILING\n  NAME unnamed_1\n  GROUP P1\n  CELL 1 1 1 90 90 90\n  TILE 6\n")
    @test endswith(output, "END\n")
    @test_throws ArgumentError read_cgd(IOBuffer(output))

    # The one vertex of pcu has eight different images on a cube. Wrapping
    # the coordinates or emitting the corners in incidence order breaks it.
    triples(text) = [SVector{3}(parse.(Float64, split(line))) for line in split(text, '\n')
                     if startswith(line, "      ")]
    points = triples(output)
    @test length(points) == 24
    @test length(unique(points)) == 8
    @test all(p -> count(==(p), points) == 3, points)
    for face in Iterators.partition(points, 4)
        @test allunique(face)
        @test all(i -> sum(abs2, face[i] - face[mod1(i+1, 4)]) == 1, 1:4)
    end

    # Move edge and face representatives and scramble the boundary order.
    shifts = [SA[1,2,3], SA[-4,0,5], SA[0,6,7]]
    moved = translate_cells(translate_cells(cube, 2, shifts), 3, reverse(shifts))
    empty!(moved.adjacency)
    for links in values(moved.incidence[3][2])
        links[:] = links[[3,1,4,2]]
    end
    @test sprint(write_3dt, moved) == output

    mktempdir() do dir
        path = joinpath(dir, "example_3dt.cgd")
        shift = SA[0.25, -0.125, 0.5]
        write_3dt(path, cube; name="pcu", positions=[shift])
        @test triples(read(path, String)) == points .+ Ref(shift)
        write_3dt(path, tilings)
        text = read(path, String)
        @test text == sprint(write_3dt, tilings)
        blocks = split(text, "\n\n")
        counts = Dict("bcu" => (3,96), "dia" => (2,96), "fcu" => (3,96),
                      "pcu" => (1,48), "qtz" => (3,168), "srs" => (4,240))
        @test length(blocks) == length(counts)
        for (name, block) in zip(sort!(collect(keys(counts))), blocks)
            tiles, chambers = counts[name]
            @test startswith(block, "TILING\n  NAME $name\n")
            @test count("  TILE ", block) == tiles
            @test count("    FACE ", block) == 2 * tilings[name].rank_sizes[3]
            @test 2 * length(triples(block)) == chambers
        end
    end

    @test_throws ArgumentError write_3dt(IOBuffer(), make_pcu_complex())
    @test_throws ArgumentError write_3dt(IOBuffer(), cube; positions=[])
    @test_throws ArgumentError write_3dt(IOBuffer(), cube; positions=[(NaN,0,0)])
    @test_throws ArgumentError write_3dt(IOBuffer(), tilings["dia"]; positions=[(0,0,0), (1,0,0)])
    broken = deepcopy(cube)
    pop!(broken.incidence[3][2][1])
    @test_throws ArgumentError write_3dt(IOBuffer(), broken)
    open_cube = deepcopy(cube)
    pop!(open_cube.incidence[4][3][1])
    @test_throws ArgumentError write_3dt(IOBuffer(), open_cube)
end
