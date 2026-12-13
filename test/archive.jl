# Optional compatibility test. Input lines are name<TAB>canonical graph.
using PeriodicTopology
using Graphs
using Test
using Random
using StaticArrays

function check_archive(path)
    rng = MersenneTwister(10)
    basis = SA[1 2 -1; 0 1 1; 0 0 -1]
    @testset "Archive compatibility" begin
        for (i, line) in enumerate(eachline(path))
            name, key = split(line, '\t')
            @testset "$name" begin
                g = PeriodicGraph(key)
                offsets = [SVector{3}(rand(rng, -3:3, 3)) for _ in vertices(g)]
                f = PeriodicGraphTransformation(offsets, randperm(rng, nv(g)), basis)
                h = f(g)
                representative, mapping = canonicalize(h)
                @test representative == g
                @test inv(mapping)(g) == h
                if i % 31 == 1
                    @test canonical_key(make_supercell(h, [2, 1, 1])) == key
                end
            end
        end
    end
end

check_archive(only(ARGS))
