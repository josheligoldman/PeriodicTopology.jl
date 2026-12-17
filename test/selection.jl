@testset "Weighted disjoint conflict packing and first omissions" begin
    pt = PeriodicTopology
    rng = MersenneTwister(44)
    for n in 2:8, _ in 1:40
        weights = rand(rng, 1:7, n)
        available = bitrand(rng, n)
        required = bitrand(rng, n) .& available
        sel = pt._Selection(required, available, Int[], sum(weights[available]))
        conflicts = [pt._Conflict(findall(bitrand(rng, n)), :local) for _ in 1:4]
        filter!(d -> !isempty(d.members), conflicts)
        upper, split = pt._bounds(sel, conflicts, weights, sum(weights), nothing)
        for bits in 0:(1<<n)-1
            candidate = [isodd(bits >> (i-1)) for i in 1:n]
            all(candidate[required]) && !any(candidate[.!available]) || continue
            any(d -> all(candidate[d.members]), conflicts) && continue
            @test sum(weights[candidate]) <= upper
            isnothing(split) && continue
            branches = count(eachindex(split)) do j
                !candidate[split[j]] && all(candidate[split[1:j-1]])
            end
            @test branches == 1
        end
    end
    # Component 1 is a trivial edge; component 2 is nonplanar K3,3.
    disconnected = SimpleGraph(8)
    add_edge!(disconnected, 1, 2)
    for a in 3:5, b in 6:8
        add_edge!(disconnected, a, b)
    end
    @test !pt._planar_link(disconnected)
end

@testset "Score and tie completeness" begin
    pt = PeriodicTopology
    @test pt._outcome(4, 4, true, true) == (:global_optimum, false)
    @test pt._outcome(4, 3, true, true) == (:global_optimum, true)
    @test pt._outcome(4, 5, true, true) == (:feasible_incumbent, false)
    @test pt._outcome(4, 0, false, true) == (:bounded_optimum, true)
    @test pt._outcome(4, 0, true, false) == (:global_optimum, false)
    @test pt._outcome(0, 1, true, true) == (:unresolved, false)
    # Two masks with the same face count but very different perimeter.
    ctx = (; best=2, winners=NamedTuple[])
    for (ids, lengths) in (([1,2], [3,3]), ([1,3], [3,10]))
        pt._record!(ctx, (; ids, lengths))
    end
    @test length(ctx.winners) == 2
    @test sum(ctx.winners[1].lengths) != sum(ctx.winners[2].lengths)
end

@testset "Replay the submitted solution collection" begin
    pt = PeriodicTopology
    fixtures = joinpath(@__DIR__, "fixtures", "caps.tsv")
    for line in eachline(fixtures)
        name, key = split(line, '\t')
        graph = PeriodicGraph(key)
        full = cap_tiling_search(graph)
        single = cap_tiling_search(graph; all_optima=false)
        @test full.score == single.score
        @test full.complex == single.complex
        @test full.certificate.successor == single.certificate.successor
        @test !single.ties_complete && length(single.solutions) == 1
        @test verify_tiling(graph, single)
        corrupt = deepcopy(full)
        w = last(corrupt.solutions).certificate
        w.capped[1] ⊻= true
        @test !verify_tiling(graph, corrupt)
        w.capped[1] ⊻= true
        i = first(w.lift.tiles[1])
        x, z = w.lift.location[i]
        w.lift.location[i] = (x, z+SA[1,0,0])
        @test !verify_tiling(graph, corrupt)
        w.lift.location[i] = (x, z)
        if name == "cap-tie"
            push!(corrupt.solutions, first(corrupt.solutions))
            @test !verify_tiling(graph, corrupt)
            pop!(corrupt.solutions)
            bad = merge(w.torus, (; method=:permutation))
            corrupt.solutions[end] = pt._TilingSolution(last(corrupt.solutions).complex,
                                                       merge(w, (; torus=bad)))
            @test !verify_tiling(graph, corrupt)
        else
            @test !isnothing(w.ancestor)
            w.removed[1] ⊻= true
            @test !verify_tiling(graph, corrupt)
            w.removed[1] ⊻= true
            empty!(w.ancestor.torus.presentation.kernel)
            @test !verify_tiling(graph, corrupt)
        end
        failed = deepcopy(full)
        failed.certificate.ids[1] = 0
        @test !verify_tiling(graph, failed)
        wrong = CapTilingResult(full.status, full.scope, (F=1, C=1), full.upper_bound,
                             full.solutions, full.ties_complete, full.graph, full.supercell,
                             full.symmetries, full.enumeration, full.orbits)
        @test !verify_tiling(graph, wrong)
    end
end

@testset "Nested cooperative deadlines" begin
    pt = PeriodicTopology
    for stage in (:conflicts, :coarsening, :caps, :rotations, :ties, :verification)
        m = TilingMonitor()
        pt.tiling_stage!(m, :selection)
        pt._during(m, stage) do
            @test m.stage == stage
        end
        @test m.stage == :selection
        try
            pt._during(m, stage) do
                m.budget_ns = 0
                for _ in 1:256
                    pt._poll!(m)
                end
            end
            @test false
        catch err
            @test err isa TilingTimeout && err.stage == stage
            @test m.stage == :idle
        end
    end
end
