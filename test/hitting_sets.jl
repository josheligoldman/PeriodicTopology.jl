module HittingSetTests
using PeriodicTopology, Test, Random
const PT = PeriodicTopology

# Integer masks encode omitted families. Each synthetic coverage constraint
# needs one surviving member, providing two occurrences of a dummy edge.
bit(i) = 1 << (i - 1)
function solve(weights, conflicts, coverage)
    n = length(weights)
    counts = [[j => 2 for j in eachindex(coverage) if !iszero(coverage[j] & bit(i))]
              for i in 1:n]
    cat = (; weights, counts)
    sel = PT._Selection(falses(n), trues(n), 2 .* count_ones.(coverage), sum(weights))
    r = PT._Requirements(n)
    seen = BitSet()
    winners = Int[]
    best = -1
    PT._traverse!(r, cat, sel, sum(weights), () -> best) do available
        mask = sum(bit, findall(!, available); init=0)
        mask in seen && error("revisited a classified support")
        push!(seen, mask)
        j = findfirst(edge -> iszero(edge & mask), conflicts)
        if !isnothing(j)
            edge = [i for i in 1:n if !iszero(bit(i) & conflicts[j])]
            return length(edge), edge
        end
        sel.weight >= best || error("classified a dominated support")
        sel.weight > best && empty!(winners)
        best = sel.weight
        push!(winners, mask)
        return nothing
    end
    return sort!(winners), r
end

function exhaustive(weights, conflicts, coverage)
    valid(z) = all(x -> !iszero(z & x), conflicts) && !any(x -> z & x == x, coverage)
    cost(z) = sum((weights[i] for i in eachindex(weights) if !iszero(z & bit(i))); init=0)
    masks = filter(valid, 0:(1 << length(weights))-1)
    best = minimum(cost, masks; init=typemax(Int))
    return filter(z -> cost(z) == best, masks)
end

function antichains(n)
    out = [Int[]]
    for x in 1:(1<<n)-1
        append!(out, [[a; x] for a in out if all(y -> x & y != y, a)])
    end
    return out
end

@testset "Online conflicts and weighted ties" begin
    # {a,b}, {b,c}. A new {d,e} edge appears below {a,c} and must also
    # be scanned by the sibling {b}, whose own prefix is still just {a,b}.
    winners, r = solve([1,2,1], [3,6], Int[])
    @test winners == [2,5]
    @test isempty(r.frontier)
    winners, r = solve([1,2,1,1,1], [3,6,24], Int[])
    @test winners == [10,13,18,21]
    stats = PT._requirement_stats(r)
    @test (stats.k, stats.h, stats.m) == (5,2,3)
    @test stats.private_rejections > 0
    _, r = solve([1,2], Int[], Int[])
    @test r.nodes == 1
    check(w, c, a) = first(solve(w, c, a)) == exhaustive(w, c, a)
    lists = antichains(4)
    @test all(check([1,2,3,2], c, a) for c in lists for a in lists)
    rng = MersenneTwister(1607)
    @test all(1:2000) do _
        n = rand(rng, 5:9)
        draw() = rand(rng, 1:(1<<n)-1, rand(rng, 0:12))
        check(rand(rng, 1:5, n), draw(), draw())
    end
end

@testset "Interrupted branch retains the sibling bound" begin
    # At {a,c} only b remains (weight 2), but the sibling {b} still has
    # a and c available (weight 4). The bound must account for both.
    cat = (; weights=[1,2,3], counts=[Pair{Int,Int}[] for _ in 1:3])
    r = PT._Requirements(3)
    sel = PT._Selection(falses(3), trues(3), Int[], 6)
    function classify(available)
        available[1] && return 2, [1,2]
        available[3] && return 2, [2,3]
        throw(TilingTimeout(:selection))
    end
    @test_throws TilingTimeout PT._traverse!(classify, r, cat, sel, 6, () -> 0)
    @test last(r.frontier) == 2
    @test maximum(r.frontier) == 4
end

function catalogue(g)
    data = PT._tiling_symmetry(g)
    net = PT._VoltageGraph(data.graph)
    faces = PT._FaceSet(net, PT._strong_rings(net, nothing).rings)
    actions = PT._face_actions(faces, data.symmetries)
    return PT._Catalogue(faces, actions, PT._face_orbits(faces.words, actions), nothing)
end

@testset "Integral abelianization and primary bounds" begin
    for (columns, expected) in (([[2,0], [3,0], [0,1]], true),
                                ([[2,1], [1,2]], false),  # determinant 3
                                ([[1,2], [2,4]], false))
        @test PT._spans_integer_lattice!([BigInt.(c) for c in columns], nothing) == expected
    end
    nets = read_arc(joinpath(@__DIR__, "io", "fixtures", "nets.arc"))
    cat = catalogue(nets["bcu"])
    net = cat.universe.net
    w = first(filter(w -> allunique(abs.(w)), cat.universe.words))
    @test PT._marked_abelianization(net, [w], nothing)
    @test !PT._marked_abelianization(net, [repeat(w, 3)], nothing)

    cube = catalogue(nets["pcu"])
    ctx = PT._select!(PT._PrimarySearch(cube, nothing, nothing))
    @test ctx.best == length(only(ctx.winners).ids) == 3
    @test iszero(ctx.pending)
    pending = PT._select!(PT._PrimarySearch(cube, 0, nothing))
    @test isempty(pending.winners) && pending.pending == ctx.best
    m = TilingMonitor(timeout=1e-12)
    m.polls = 0xff
    interrupted = PT._PrimarySearch(cube, nothing, m)
    @test_throws TilingTimeout PT._select!(interrupted)
    @test interrupted.pending == ctx.best
end
end
