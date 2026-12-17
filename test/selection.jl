@testset "Disjoint conflict packing upper bound" begin
    pt = PeriodicTopology
    rng = MersenneTwister(44)
    for n in 2:8, _ in 1:40
        weights = rand(rng, 1:7, n)
        available = bitrand(rng, n)
        sel = pt._Selection(available, Int[], sum(weights[available]))
        edges = [sort!(findall(bitrand(rng, n)); by=i -> weights[i]) for _ in 1:4]
        filter!(!isempty, edges)
        j, upper = pt._unhit!(falses(n), edges, sel, weights, 0, nothing)
        @test j == something(findfirst(edge -> all(available[edge]), edges), 0)
        for bits in 0:(1<<n)-1
            candidate = [isodd(bits >> (i-1)) for i in 1:n]
            any(candidate[.!available]) && continue
            any(edge -> all(candidate[edge]), edges) && continue
            @test sum(weights[candidate]) <= upper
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

# Test P without the Euler bound. An incomplete planar subset passes, even
# when it has no spherical order on the full set of edge germs.
function local_conflict(result, members)
    pt = PeriodicTopology
    ids = sort!([i for j in members for i in result.orbits[j]])
    net = pt._VoltageGraph(result.graph)
    faces = pt._FaceSet(net, result.enumeration.rings[ids])
    covered = all(ids -> length(ids) >= 2, faces.incident)
    for (v, star) in enumerate(faces.net.out)
        index = Dict(germ => i for (i, germ) in enumerate(star))
        link = Graphs.SimpleGraph(length(star))
        for (a, b) in faces.corners[v]
            Graphs.add_edge!(link, index[pt._germ(faces, a)], index[pt._germ(faces, b)])
        end
        covered &= Graphs.is_connected(link) && isempty(Graphs.articulation(link))
        for components in Graphs.connected_components(link)
            length(components) <= 4 && continue
            sub, _ = Graphs.induced_subgraph(link, components)
            edges = Tuple.(collect(Graphs.edges(sub)))
            isnothing(pt._rigid_orders(length(components), edges)) && return true
        end
    end
    covered || return false
    found = false
    actions = pt._face_actions(faces, result.symmetries)
    RotationReference.orders(faces, actions) do _, _
        found = true
    end
    return !found
end

function check_conflicts(result, trace, witnesses)
    for event in trace
        event.event == :learn || continue
        faces = [i for j in event.members for i in result.orbits[j]]
        @test !any(w -> issubset(faces, w.ids), witnesses)
        @test local_conflict(result, event.members)
        for j in event.members
            @test !local_conflict(result, setdiff(event.members, (j,)))
        end
    end
end

@testset "Complete selection and deterministic representative" begin
    pt = PeriodicTopology
    for line in eachline(joinpath(@__DIR__, "fixtures", "selection.tsv"))
        name, key = split(line, '\t')
        graph = PeriodicGraph(key)
        monitor = TilingMonitor(trace=true)
        result = tiling_search(graph; monitor)
        @test result.complete && verify_tiling(graph, result)
        @test natural_tiling(graph) == first(result.solutions).complex
        if name == "three-way"
            @test result.status == :unique
            @test result.score == (T=20, μ=14591//5040, ν=1142479871//622339200)
            stats = result.statistics
            @test (stats.n_supports, stats.n_primary, stats.n_mean, stats.n_variance,
                   stats.n_found, stats.moment_order) == (1, 216, 6, 3, 1, 6)
            @test tiling_profile(monitor)[:moments] > 0
            @test length(stats.moment_coefficients) == nv(result.graph)

            # Recover the three different marked boundaries on this one
            # support, then compare the powers of their face covariances.
            keys = Set(t.key for t in monitor.trace if t.event == :variance && t.ν == result.score.ν)
            @test length(keys) == 3
            @test keys == Set(t.key for t in monitor.trace if t.event == :moments)
            w = only(result.solutions).certificate
            tied = NamedTuple[]
            pt._each_rotation(pt._rotation_state(w.faces, w.actions)) do succ, _
                lift = pt._lift_sides(pt._side_graph(w.faces, succ))
                candidate = (; w.ids, w.faces, lift)
                key = pt._boundary_key(candidate)
                if key in keys
                    score = direct_resistance(candidate)
                    @test (score.μ, score.ν) == (result.score.μ, result.score.ν)
                    push!(tied, (; key, score.K))
                end
                return false
            end
            @test length(tied) == 3
            winners, counts = direct_moment_winners(tied, nv(result.graph) + 2)
            @test counts == [3, 2, 2, 1]
            @test only(winners).key == pt._boundary_key(w)
            corrupt = deepcopy(result)
            corrupt.statistics.moment_coefficients[end] += 1
            @test !verify_tiling(graph, corrupt)
        else
            # The close-packed layers admit the entire triangle catalogue.
            @test length(only(result.solutions).certificate.ids) ==
                  length(result.enumeration.rings)
            @test result.score.T == (name == "hcp" ? 6 : 12)
        end

        # Replay must check the last winner as carefully as the first.
        corrupt = deepcopy(result)
        solution = last(corrupt.solutions)
        w = solution.certificate
        i = first(w.lift.tiles[1])
        x, z = w.lift.location[i]
        w.lift.location[i] = (x, z+SA[1,0,0])
        @test !verify_tiling(graph, corrupt)
        w.lift.location[i] = (x, z)
        bad = merge(w.torus, (; method=:permutation))
        corrupt.solutions[end] = pt._TilingSolution(solution.complex, merge(w, (; torus=bad)))
        @test !verify_tiling(graph, corrupt)
        corrupt.solutions[end] = solution
        w.ids[1] = 0
        @test !verify_tiling(graph, corrupt)
    end
end

@testset "Nested cooperative deadlines" begin
    pt = PeriodicTopology
    for stage in (:conflicts, :rotations, :mean, :variance, :moments, :verification)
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
