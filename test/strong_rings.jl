# Independent of the prefix search, SPQR traversal and small score matrix.
# Check every mask and every directed order before reducing to marked keys.
function exhaustive_strong(g)
    pt = PeriodicTopology
    data = pt._tiling_symmetry(g)
    net = pt._VoltageGraph(data.graph)
    words = pt._strong_rings(net, nothing).rings
    actions = pt._face_actions(pt._FaceSet(net, words), data.symmetries)
    orbits = pt._face_orbits(words, actions)
    d = length(net.edges) - length(net.out)
    witnesses = NamedTuple[]
    for bits in Iterators.product(fill((false, true), length(orbits))...)
        ids = sort!([i for j in eachindex(orbits) if bits[j] for i in orbits[j]])
        # Euler gives T = F - d. Every tile has at least three sides, so 3T ≤ 2F.
        d < length(ids) <= 3d || continue
        faces = pt._FaceSet(net, words[ids])
        RotationReference.possible_links(faces) || continue
        restricted = pt._face_actions(faces, data.symmetries)
        RotationReference.orders(faces, restricted) do succ, links
            cells = pt._reconstruct(faces, restricted, succ, links)
            isnothing(cells) && return
            proof = pt._torus_test(net, faces.words; limit=2000)
            @test proof.status != :unknown
            proof.status == :yes || return
            # Try each origin and keep the one placing the first marked face at zero.
            key = sort!(map(cells.lift.tiles) do sides
                disks = [(ids[abs(s)], last(cells.lift.location[s])) for s in sides]
                shifts = (sort([(f, z-o) for (f,z) in disks]) for (_,o) in disks)
                first(tile for tile in shifts if iszero(last(first(tile))))
            end)
            score = direct_resistance((; faces, cells.lift))
            push!(witnesses, (; key, ids, T=length(key), score...))
        end
    end
    return unique(w -> w.key, witnesses)
end

@testset "All maximal tilings and exact rankings" begin
    pt = PeriodicTopology
    nets = read_arc(joinpath(@__DIR__, "io", "fixtures", "nets.arc"))
    for file in ("selection.tsv", "rotation_ties.tsv")
        for line in eachline(joinpath(@__DIR__, "fixtures", file))
            name, key = split(line, '\t')
            nets[name] = PeriodicGraph(key)
        end
    end
    for name in ("pcu", "bcu", "dia", "fcu", "srs", "qtz", "hcp", "tcj", "vbe", "rht-x")
        @testset "$name" begin
            g = nets[name]
            all = exhaustive_strong(g)
            T = maximum(w -> w.T, all)
            primary = filter(w -> w.T == T, all)
            μ = minimum(w -> w.μ, primary)
            finalists = filter(w -> w.μ == μ, primary)
            ν = minimum(w -> w.ν, finalists)
            tied = filter(w -> w.ν == ν, finalists)

            monitor = TilingMonitor(trace=true)
            r = tiling_search(g; monitor)
            @test r.complete && verify_tiling(g, r)
            winners, counts = direct_moment_winners(tied, nv(r.graph) + 2)
            check_conflicts(r, monitor.trace, all)
            @test r.statistics.n_supports == length(unique(w.ids for w in primary))
            @test r.statistics.n_primary == length(primary)
            @test r.statistics.n_mean == length(finalists)
            @test r.statistics.n_variance == length(tied)
            @test r.statistics.n_found == length(winners)
            expected_order = length(tied) > 1 && length(winners) == 1 ? length(counts)+2 : nothing
            @test r.statistics.moment_order == expected_order
            @test Dict(t.key => t.μ for t in monitor.trace if t.event == :mean) ==
                  Dict(w.key => w.μ for w in primary)
            @test Dict(t.key => t.ν for t in monitor.trace if t.event == :variance) ==
                  Dict(w.key => w.ν for w in finalists)
            @test r.score == (; T, μ, ν)
            @test Set(pt._boundary_key(s.certificate) for s in r.solutions) ==
                  Set(w.key for w in winners)
        end
    end
end

@testset "Strong-ring handoff fixtures" begin
    for row in eachline(joinpath(@__DIR__, "fixtures", "strong_rings.tsv"))
        name, key = split(row, '\t')
        g = PeriodicGraph(key)
        m = TilingMonitor(trace=true)
        r = tiling_search(g; monitor=m)
        @test r isa TilingResult
        @test r.complete && r.status == :unique && verify_tiling(g, r)
        @test r.statistics.n_primary == 2 && r.statistics.n_found == 1
        @test r.statistics.n_variance == 1 && !haskey(tiling_profile(m), :moments)
        means = sort([t.μ for t in m.trace if t.event == :mean])
        if name == "vbe"
            @test r.statistics.n_supports == 1
            @test r.score.T == 4
            @test means == [5731//5400, 6931//5400]
        elseif name == "eci"
            @test r.score.T == 16
            @test means == [12823//59400, 2132//7425]
            # The longer choice must reach scoring even though it loses.
            function face_length(boundaries)
                ids = unique(i for tile in boundaries for (i, _) in tile)
                return sum(i -> length(r.enumeration.rings[i]), ids)
            end
            @test sort([face_length(t.key) for t in m.trace if t.event == :mean]) == [112,120]
        else
            @test name == "wkd"
            @test r.statistics.n_supports == r.statistics.n_mean == 2
            @test r.score == (T=36, μ=15187//84672, ν=83242679//14338695168)
            @test sort([t.ν for t in m.trace if t.event == :variance]) ==
                  [83242679//14338695168, 12318545//2048385024]
        end
    end
    # Equal scores both survive each individual minimum.
    entries = Symbol[]
    best = nothing
    for (key, x) in ((:old, 2//3), (:first, 1//3), (:second, 1//3), (:worse, 1//2))
        best = PeriodicTopology._keep_minimum!(entries, best, x, key)
    end
    @test entries == [:first, :second]
end

@testset "Search completeness and proof boundaries" begin
    g = make_pcu_graph()
    @test_throws ArgumentError tiling_search(g; max_length=2)
    @test_throws ArgumentError tiling_search(g; torus_limit=-1)
    r = tiling_search(g)
    @test r.score == (T=1, μ=0, ν=0) && r.upper_bound == 1
    @test tiling_search(g; max_length=4).complete
    only(r.solutions).certificate.successor .= 1
    @test !verify_tiling(g, r)

    leaf = PeriodicGraph(string(g) * " 1 2 0 0 0")
    pendant = tiling_search(leaf)
    @test pendant.complete && pendant.status == :infeasible && pendant.statistics.n_found == 0
    @test !verify_tiling(leaf, pendant)
    @test_throws ArgumentError natural_tiling(leaf)
    twins = PeriodicGraph(string(g) * " 1 2 0 0 0 1 3 0 0 0")
    @test tiling_search(twins).status == :unsupported
    @test_throws ArgumentError natural_tiling(twins)
    @test tiling_search(PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 2 0 0")).status == :unsupported
    expired = tiling_search(g; monitor=TilingMonitor(timeout=1e-12))
    limited = tiling_search(g; max_length=3)
    pending = tiling_search(g; torus_limit=0)
    @test_throws ErrorException natural_tiling(g; torus_limit=0)
    @test_throws ErrorException natural_tiling(g; max_length=3)
    @test_throws ErrorException natural_tiling(g; monitor=TilingMonitor(timeout=1e-12))
    @test expired.reason == :timeout
    @test limited.reason == :ring_limit && limited.scope == :bounded
    @test pending.reason == :pending_group && pending.upper_bound == 1
    for incomplete in (expired, limited, pending)
        @test incomplete.status == :unresolved && !incomplete.complete
        @test isempty(incomplete.solutions) && isnothing(incomplete.score)
        @test isnothing(incomplete.statistics.n_found)
        @test !verify_tiling(g, incomplete)
    end
end
