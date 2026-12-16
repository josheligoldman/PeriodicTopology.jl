module RequirementTests
using PeriodicTopology, Test, Random
const PT = PeriodicTopology

# An antichain describes either minimal requirements or minimal forbidden
# sets. Use integer masks here, independently of the traversal's BitVectors.
function antichains(n)
    out = [Int[]]
    for x in 0:(1<<n)-1
        append!(out, [[a; x] for a in out if all(y -> x & y != y, a)])
    end
    return out
end

function check(n, needs, forbidden)
    valid(s) = all(x -> x & s != 0, needs) && !any(x -> x & s == x, forbidden)
    minimal(s) = valid(s) && all(i -> !valid(s & ~(1 << i)), trailing_bits(s))
    expected = filter(minimal, 0:(1<<n)-1)
    seen, found = BitSet(), Int[]
    r = PT._Requirements(n)
    PT._traverse!(r) do mask
        s = sum(i -> 1 << (i-1), findall(mask); init=0)
        s in seen && error("revisited a classified support")
        push!(seen, s)
        any(x -> x & s == x, forbidden) && return nothing
        j = findfirst(x -> x & s == 0, needs)
        if isnothing(j)
            push!(found, s)
            return nothing
        end
        edge = [i+1 for i in trailing_bits(needs[j])]
        return length(edge), edge
    end
    return sort!(found) == expected
end

trailing_bits(s) = (i for i in 0:8 if !iszero(s & (1 << i)))

@testset "Learned prefixes and minimality" begin
    lists = antichains(4)
    @test length(lists) == 168
    @test all(check(4, a, b) for a in lists for b in lists)
    @test check(5, [3,6,24], Int[])
    @test check(6, [15,51,60], [3,12,48])
    @test check(3, [3,5,6], Int[])
    rng = MersenneTwister(1607)
    @test all(1:2500) do _
        n = rand(rng, 5:9)
        draw() = rand(rng, 1:(1<<n)-1, rand(rng, 0:12))
        check(n, draw(), draw())
    end
end
end
