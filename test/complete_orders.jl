@testset "Complete synchronized rotation systems" begin
    pt = PeriodicTopology
    rng = MersenneTwister(249257)

    function enumerate_orders(state; kwargs...)
        found = Vector{Int}[]
        stopped = pt._each_rotation(state; kwargs...) do succ, links
            push!(found, succ)
            return false
        end
        @test !stopped
        @test first(found) == state.first.succ
        @test length(Set(min(s, invperm(s)) for s in found)) == length(found)
        return found
    end

    function compare(faces, actions)
        reference = Set{Vector{Int}}()
        RotationReference.orders(faces, actions) do succ, links
            push!(reference, succ)
        end
        state = pt._rotation_state(faces, actions)
        @test isnothing(state) == isempty(reference)
        isnothing(state) && return
        for edges in (eachindex(faces.incident), randperm(rng, length(faces.incident)))
            actual = enumerate_orders(state; edge_order=edges)
            @test union(Set(actual), invperm.(actual)) == reference
        end
    end

    # Synthetic link of a single quotient vertex. A cycle on 2n germs
    # carries alternating bundles of parallel corners. The two germs of
    # each edge share labels, independently shuffled at the negative end.
    function cycle_link(n, d, k)
        ids = [collect((i-1)*d+1:i*d) for i in 1:n]
        star = [collect(1:n); -randperm(rng, n)]
        ports = [e > 0 ? ids[e] : -shuffle(rng, ids[-e]) for e in star]
        corners = Tuple{Int,Int}[]
        for i in eachindex(star)
            m = isodd(i) ? k : d-k
            j = mod1(i+1, 2n)
            append!(corners, zip(ports[i][1:m], ports[j][d-m+1:d]))
        end
        occurrences = [(; edge=e) for e in 1:n for _ in 1:d]
        return (; net=(; out=[star]), incident=ids, corners=[corners], occurrences)
    end

    # Identity-only synchronizations, including degree two, shared bonds,
    # independent flips, and nested substitutions with incompatible orders.
    for n in 1:4, d in 2:4, k in 1:d-1, _ in 1:4
        faces = cycle_link(n, d, k)
        compare(faces, [(; edges=1:n, orientation=1, occurrences=1:n*d)])
    end

    # A single pair of poles leaves all circles available. Include both
    # types of reflection phase, and nontrivial orientation-preserving maps.
    for d in 3:7
        ids = collect(1:d)
        faces = (; net=(; out=[[1, -1]]), incident=[ids], corners=[[(i, -i) for i in ids]],
                 occurrences=fill((; edge=1), d))
        action(p, ε) = (; edges=[1], orientation=ε, occurrences=p)
        for shift in 0:1
            compare(faces, [action(ids, 1), action(circshift(reverse(ids), shift), -1)])
        end
        compare(faces, [action(circshift(ids, shift), 1) for shift in 0:d-1])
    end

    function problem(line)
        name, key = split(line, '\t')
        data = pt._tiling_symmetry(PeriodicGraph(key))
        net = pt._VoltageGraph(data.graph)
        faces = pt._FaceSet(net, pt._strong_rings(net, nothing).rings)
        return faces, pt._face_actions(faces, data.symmetries)
    end
    for line in eachline(joinpath(@__DIR__, "fixtures", "rotation_ties.tsv"))
        compare(problem(line)...)
    end

    @testset "Three independent order choices on cap-tie" begin
        lines = eachline(joinpath(@__DIR__, "fixtures", "caps.tsv"))
        faces, actions = problem(only(line for line in lines if startswith(line, "cap-tie\t")))
        state = pt._rotation_state(faces, actions)
        @test pt._each_rotation((s, l) -> s == state.first.succ, state)
        full = enumerate_orders(state)
        @test length(full) == 216
        # Reject one sector that occurs early in the product. Undetermined
        # successors are zero; stale sectors from siblings would lose results.
        first_group = pt._order_steps(state, eachindex(faces.incident), nothing)[2]
        ids = reduce(vcat, faces.incident[first_group.edges])
        r = first(i for i in ids if any(s -> s[i] != first(full)[i], full))
        q = first(s[r] for s in full if s[r] != first(full)[r])
        partial = Ref(false)
        function prune(s)
            s[r] == q || return false
            partial[] |= any(iszero, s)
            return true
        end
        @test enumerate_orders(state; prune) == filter(s -> s[r] != q, full)
        @test partial[]
    end
end
