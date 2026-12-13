@testset "CGD periodic graphs" begin
    cube = make_pcu_graph()
    square = PeriodicGraph("2 1 1 0 1 1 1 1 0")
    input = """
        # An unnamed graph with zero-based labels
        periodic_graph
          Edges 0 0 0 -1
                0 0 +1 0 # continuation
        end
        PERIODIC_GRAPH
          ID "cube #1"  # preserve the hash in the name
          edge 5 5 0 1 0
          bond 5 5 0 0 -1
          5 5 1 0 0
        END
        PERIODIC_GRAPH
          edges
          17 9 -2 0 1
        END
        """
    graphs = read_cgd(IOBuffer(input))
    @test graphs isa Dict{String,PeriodicGraph}
    @test graphs == Dict("unnamed_1" => square, "cube #1" => cube,
                         "unnamed_2" => PeriodicGraph("3 1 2 2 0 -1"))

    io = IOBuffer()
    write_cgd(io, cube)
    @test isopen(io)
    @test read_cgd(seekstart(io)) == Dict("unnamed_1" => cube)
    @test isopen(io)
    @test isempty(read_cgd(IOBuffer("# no blocks")))

    graphs["007"] = square
    graphs["two  words"] = cube
    graphs["α"] = PeriodicGraph("3 1 3 -1 1 1 1 2 2 3 -1")
    mktempdir() do dir
        path = joinpath(dir, "graphs.cgd")
        write_cgd(path, cube; name="pcu")
        @test read_cgd(path) == Dict("pcu" => cube)
        write_cgd(path, graphs)
        @test read_cgd(path) == graphs
        text = read(path, String)
        @test startswith(text, "PERIODIC_GRAPH\n  NAME \"007\"\n")
        @test text == sprint(write_cgd, Dict(reverse(collect(graphs))))
        @test_throws ArgumentError write_cgd(path, Dict("ok" => cube, "wrong" => PeriodicGraph{3}(1)))
        @test read(path, String) == text
    end

    @testset "Invalid CGD" begin
        for bad in ("CRYSTAL\nEND", "TILING\nEND", "END", "PERIODIC_GRAPH\nEND",
                    "PERIODIC_GRAPH\nEDGE 1 2 0 0", "PERIODIC_GRAPH\nNAME \"open\nEND")
            @test_throws ArgumentError read_cgd(IOBuffer(bad))
        end
        for bad in ("NAME a\nID b", "NAME", "EDGE 1 1 0 0", "EDGE 1 2 3",
                    "EDGE 1 2 x 0 0", "EDGE 1 2 0 0\n1 2 0 1 2", "1 2 0 0")
            @test_throws ArgumentError read_cgd(IOBuffer("PERIODIC_GRAPH\n$bad\nEDGE 1 2 1 0\nEND"))
        end
        block = "PERIODIC_GRAPH\nID dup\nEDGE 1 2 0 0\nEND\n"
        @test_throws ArgumentError read_cgd(IOBuffer(block^2))
        @test_throws ArgumentError write_cgd(IOBuffer(), cube; name="oops\nEND")
        @test_throws ArgumentError write_cgd(IOBuffer(), Dict(1 => cube))
        @test_throws ArgumentError write_cgd(IOBuffer(), PeriodicGraph("1 1 1 1"))
        @test_throws ArgumentError write_cgd(IOBuffer(), PeriodicGraph("2 1 3 0 0"))
    end
end
