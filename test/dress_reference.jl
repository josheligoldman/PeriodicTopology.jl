# Each block gives the RCSR name, Systre key and one row per compact chamber.
# The seven columns are s₀ s₁ s₂ s₃  m₀₁ m₁₂ m₂₃, all in WebGavrog order.
# Generated with josheligoldman/webGavrog@9d7363bffa10d51c6513946269729c5b2dbd5231.
# For each write_3dt block, WebGavrog produced the expected tables from
# canonical(minimal(handlers.processCGD(block).cover)), iterating elements().
@testset "WebGavrog reference symbols" begin
    pt = PeriodicTopology
    path = joinpath(@__DIR__, "fixtures", "webgavrog.txt")
    cases = split(strip(replace(read(path, String), "\r\n" => "\n")), "\n\n")

    # The external tables describe specific complexes. Freeze their input
    # independently of future optimizer choices. At PeriodicTopology 266f11b,
    # cap_tiling_search(graph; max_length=12, torus_limit=2000) gave each row:
    # name, semicolon-separated certificate.faces.words, certificate.successor.
    inputs = joinpath(@__DIR__, "fixtures", "webgavrog_inputs.tsv")
    records = readlines(inputs)
    @test length(cases) == length(records) == 60
    for (block, record) in zip(cases, records)
        lines = split(block, '\n')
        name, key = lines[1:2]
        @testset "$name" begin
            expected = stack(row -> parse.(Int, split(row)), lines[3:end]; dims=1)
            graph = PeriodicGraph{3}(String(key))
            label, words, rotation = split(record, '\t')
            @test label == name
            net = pt._VoltageGraph(pt._tiling_symmetry(graph).graph)
            faces = pt._FaceSet(net, [parse.(Int, split(w)) for w in split(words, ';')])
            succ = parse.(Int, split(rotation))
            @test pt._valid_rotations(faces, succ)
            lift = pt._lift_sides(pt._side_graph(faces, succ))
            symbol = dress_symbol(pt._tiling_complex(faces, lift))
            @test isvalid(symbol)
            @test symbol.s == expected[:, 1:4]
            @test symbol.m == expected[:, 5:7]
        end
    end
end
