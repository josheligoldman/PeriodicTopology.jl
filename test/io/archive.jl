@testset "Systre archive" begin
    path = joinpath(@__DIR__, "fixtures", "nets.arc")
    graphs = read_arc(path)
    @test graphs isa Dict{String,PeriodicGraph}
    @test sort!(collect(keys(graphs))) == ["bcu", "dia", "fcu", "pcu", "qtz", "sql", "srs"]
    @test graphs["sql"] == PeriodicGraph("2 1 1 1 0 1 1 0 1")
    @test graphs["pcu"] == make_pcu_graph()
    @test read_cgd(IOBuffer(sprint(write_cgd, graphs))) == graphs

    archive = read_arc(path; metadata=true)
    @test Dict(id => item.graph for (id, item) in archive) == graphs
    @test archive["sql"].ref == "Example reference"
    @test archive["sql"].desc == "Square net"
    entry = archive["pcu"]
    @test entry.id == "pcu"
    @test entry.key == "3 1 1 -1 0 0 1 1 0 -1 0 1 1 0 0 -1"
    @test entry.key != string(entry.graph)
    @test entry.version == "1.0"
    @test entry.checksum == "17a6f64aeaa5a3ae97c3cf7c1201a176"
    @test entry.ref == entry.desc == ""

    single = "# comment\nkey $(entry.key)\nversion 1.0\nid cubic net\nnote custom field\nend\n"
    stream = IOBuffer(replace(single, "\n"=>"\r\n"))
    @test read_arc(stream) == Dict("cubic net" => entry.graph)
    item = only(values(read_arc(seekstart(stream); metadata=true)))
    @test isnothing(item.checksum)
    @test item.attributes == Dict("note" => "custom field")
    unnamed = replace(single, "id cubic net\n" => "")
    @test read_arc(IOBuffer(unnamed^2)) == Dict("unnamed_$i" => entry.graph for i in 1:2)

    # Reversing the loops gives the same graph but invalidates the digest.
    corrupt = replace(read(path, String), entry.key => string(entry.graph))
    @test_throws "checksum mismatch for pcu" read_arc(IOBuffer(corrupt))
    @test_throws ArgumentError read_arc(IOBuffer(single^2))
    @test_throws ArgumentError read_arc(IOBuffer(replace(single, "end\n" => "")))
    @test_throws ArgumentError read_arc(IOBuffer("id x\nversion 1.0\nend"))
    @test_throws ArgumentError read_arc(IOBuffer("key $(entry.key)\nend"))
    @test_throws ArgumentError read_arc(IOBuffer(replace(single, "end\n" => "id x\nend\n")))
    for bad in ("3", "3 1 2 0", "3 0 2 0 0 0", "99 1", "3 1 1 0 0 0", "3 1 1 a 0 1")
        @test_throws ArgumentError read_arc(IOBuffer(replace(single, entry.key => bad)))
    end
end
