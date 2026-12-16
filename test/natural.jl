@testset "Blatov natural tilings" begin
    pt = PeriodicTopology
    graphs = Dict(name => PeriodicGraph(key) for (name,key) in
                  (split(line, '\t') for line in eachline(joinpath(@__DIR__, "fixtures", "natural.tsv"))))
    # Use a fixed catalogue for the larger examples. These are local rule
    # checks, not uniqueness claims beyond the enumerated lengths.
    @testset "$name" for name in sort!(setdiff(collect(keys(graphs)), ["USI"]))
        graph = graphs[name]
        exact = name in ("pcu", "bcu", "fcu", "dia", "fsg", "fsh", "srs", "qtz", "hcp", "mcf", "eci")
        limit = exact ? nothing : 10
        r = natural_tilings(graph; max_length=limit)
        @test r isa NaturalTilingResult
        @test r.complete == exact
        @test r.scope == (exact ? :global : :bounded)
        @test r.status == (exact ? :unique : :unresolved)
        @test r.reason == (exact ? :accepted : :ring_limit)
        @test r.completeness.comparisons
        @test verify_tiling(graph, r)
        @test r.statistics.outputs == length(r.solutions) == 1
        answer = only(r.solutions)
        w = answer.certificate
        tiles = w.geometry.lift.tiles
        signature = sort!([sort!(length.(w.faces.words[abs.(t)])) for t in tiles])
        @test PeriodicGraph(answer.complex, 1, 2, AdjacencyMode()) == r.graph
        @test all(t -> count(==(maximum(t)), t) >= 2, signature)
        if name == "pcu"
            @test signature == [fill(4,6)]
            @test length(r.orbits) == 2
            @test length(sprint(show, r)) < 100
        elseif name == "bcu"
            @test signature == fill(fill(4,4),3)
        elseif name == "fcu"
            @test signature == [fill(3,4), fill(3,4), fill(3,8)]
        elseif name == "tcj"
            @test sort(length.(signature)) == [fill(4,8); fill(8,4)]
            @test !isempty(only(w.history).inserted)
        elseif name == "mbc"
            @test count(==(fill(3,8)), signature) == 2
            @test [3,3,3,3,4] ∉ signature
        elseif name == "eci"
            # All three contained roots must be found, even when several
            # independent area pivots are needed to separate families.
            @test r.statistics.selection.roots == 6
            @test length(w.history) == 3
            @test all(t -> t == [4,5,5] || t == [3,3,4,4], signature)
            @test any(l.lengths == (5,4) for s in r.statistics.subdivisions for l in s.losses)
            damaged = deepcopy(r)
            pop!(only(damaged.solutions).certificate.history)
            @test !verify_tiling(graph, damaged)
        elseif name == "mcf"
            @test signature == [fill(6,4), fill(6,5), fill(6,5)]
            @test [l.lengths for l in only(r.statistics.subdivisions).losses] == [(6,6),(6,6)]
        elseif name == "fsh"
            # The 2019 RCSR key fsh has V=3, E=7. It differs from
            # Fig. 7(b), whose pictured [4^6.6^2] graph matches fsg.
            @test signature == fill([4,4,4,6,6,6], 2)
        elseif name in ("cdh","fsg")
            name == "fsg" && @test signature == [[4,4,4,4,4,4,6,6]]
            @test any(ids -> length(ids) == 2, w.faces.incident)
        elseif name == "UOZ"
            # Fig. 8. Count shared faces between the same two lifted tiles.
            @test signature == sort([[4,4,6,6,6,6], fill(4,6), fill(4,6), [fill(4,10);fill(6,20)]])
            shared = Dict{Tuple{Int,Int,pt._Offset},Int}()
            for i in eachindex(w.ids)
                length(w.faces.words[i]) == 6 || continue
                a,p = w.geometry.lift.location[i]
                b,q = w.geometry.lift.location[-i]
                pair = min((a,b,p-q), (b,a,q-p))
                shared[pair] = get(shared, pair, 0) + 1
            end
            @test maximum(values(shared)) >= 2
        elseif name == "uoz"
            @test length(only(w.history).inserted) == 8
            @test count(==([4,4,6,6,6,6]), signature) == 2
        end
        if name in ("pcu", "dia", "eci", "mcf")
            big = make_supercell(graph, [2,1,1])
            moved = random_map(MersenneTwister(44), big)(big)
            again = natural_tilings(moved; max_length=limit)
            @test again.status == r.status
            @test abs(det(again.supercell)) == 2
            @test verify_tiling(moved, again)
            @test dress_symbol(only(again.solutions).complex) == dress_symbol(answer.complex)
        end
    end

    @testset "USI competing twelve-rings" begin
        # The paper's §10 signature must be among the marked candidates.
        # A length-12 catalogue cannot establish uniqueness.
        g = graphs["USI"]
        result = natural_tilings(g; max_length=12)
        @test !result.complete && result.completeness.comparisons
        @test verify_tiling(g, result)
        @test (12,12) in [l.lengths for s in result.statistics.subdivisions for l in s.losses]
        target = [fill([6,6,6],4); fill([4,4,6,6],2)]
        push!(target, [4,4,6,6,6,6,10,10], [fill(4,8);6;6;10;10;12;12],
              [fill(4,12);6;6;12;12])
        @test any(result.solutions) do answer
            w = answer.certificate
            sort([sort(length.(w.faces.words[abs.(t)])) for t in w.geometry.lift.tiles]) == sort(target)
        end
    end

    @testset "Scope, deadlines and proof replay" begin
        g = graphs["pcu"]
        @test_throws ArgumentError natural_tilings(g; max_length=2)
        @test_throws ArgumentError natural_tilings(g; torus_limit=-1)
        bounded = TilingMonitor()
        empty_cat = natural_tilings(g; max_length=3, monitor=bounded)
        @test empty_cat.status == :unresolved && isempty(empty_cat.solutions)
        @test !haskey(tiling_profile(bounded), :cutoff)
        pending = natural_tilings(g; torus_limit=0)
        @test pending.status == :unresolved && pending.reason == :pending_group
        @test !pending.completeness.groups && !pending.completeness.comparisons
        @test !isempty(pending.statistics.selection.pending)
        expired = natural_tilings(g; monitor=TilingMonitor(timeout=1e-12))
        @test expired.status == :unresolved && expired.reason == :timeout
        @test !expired.complete && !expired.completeness.catalogue
        pendant = PeriodicGraph(string(g) * " 1 2 0 0 0")
        none = natural_tilings(pendant)
        @test none.complete && none.status == :none
        @test none.reason == :no_basic_support
        monitor = TilingMonitor()
        r = natural_tilings(g; monitor)
        profile = tiling_profile(monitor)
        @test all(stage -> profile[stage] > 0, (:cutoff, :distances, :rings))
        @test sum(values(monitor.elapsed)) == monitor.entered - monitor.start
        bad = deepcopy(r)
        succ = only(bad.solutions).certificate.geometry.successor
        succ .= eachindex(succ)
        @test !verify_tiling(g, bad)
        bad = deepcopy(r)
        empty!(only(bad.solutions).certificate.proof_ids)
        @test !verify_tiling(g, bad)
        bad = deepcopy(r)
        pop!(only(bad.solutions).complex.incidence[4][1][1])
        @test !verify_tiling(g, bad)
    end
end
