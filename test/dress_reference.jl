# Each block gives the RCSR name, Systre key and one row per compact chamber.
# The seven columns are s₀ s₁ s₂ s₃  m₀₁ m₁₂ m₂₃, all in WebGavrog order.
# Generated with josheligoldman/webGavrog@9d7363bffa10d51c6513946269729c5b2dbd5231.
# For each write_3dt block, WebGavrog produced the expected tables from
# canonical(minimal(handlers.processCGD(block).cover)), iterating elements().
@testset "WebGavrog reference symbols" begin
    path = joinpath(@__DIR__, "fixtures", "webgavrog.txt")
    cases = split(strip(replace(read(path, String), "\r\n" => "\n")), "\n\n")
    @test length(cases) == 60
    for block in cases
        lines = split(block, '\n')
        name, key = lines[1:2]
        @testset "$name" begin
            expected = stack(row -> parse.(Int, split(row)), lines[3:end]; dims=1)
            graph = PeriodicGraph{3}(String(key))
            result = tiling_search(graph; max_length=12, torus_limit=2000)
            @test result.status == :global_optimum
            symbol = dress_symbol(result.complex)
            @test isvalid(symbol)
            @test symbol.s == expected[:, 1:4]
            @test symbol.m == expected[:, 5:7]
        end
    end
end
