@testset "Tile capacity" begin
    # Independently try every partition into groups of at least three sides.
    # Components can merge but cannot split.
    function packed(sizes, bins=Int[], i=1)
        if i > length(sizes)
            return all(>=(3), bins) ? length(bins) : 0
        end
        best = packed(sizes, [bins; sizes[i]], i+1)
        for j in eachindex(bins)
            bins[j] += sizes[i]
            best = max(best, packed(sizes, bins, i+1))
            bins[j] -= sizes[i]
        end
        return best
    end
    for a in 0:7, b in 0:(7-a), c in 0:(7-a-b)
        sizes = [fill(1, a); fill(2, b); fill(3, c)]
        @test PeriodicTopology._tile_capacity(a, b, c) == packed(sizes)
    end
end

@testset "Translation constraints and rollback" begin
    pt = PeriodicTopology
    t = SA[1, 0, -2]
    state = pt._TileConstraints(3, 2)
    start = pt._snapshot(state)
    @test pt._constrain!(state, 1, 1, zero(t))
    @test !pt._constrain!(state, 1, 1, t)
    @test pt._constrain!(state, 1, 2, t)
    @test pt._constrain!(state, 3, 2, -t)
    @test pt._constrain!(state, 1, 3, 2t)
    @test !pt._constrain!(state, 1, 3, -2t)
    @test pt._capacity(state) == 2
    @test pt._constrain!(state, 3, 4, t)
    @test pt._capacity(state) == 1
    pt._rollback!(state, start)
    @test pt._capacity(state) == 2
    @test pt._constrain!(state, 1, 3, -2t)

    # Compare all relative offsets and the size counters to a fresh traversal
    # of the side graph after both additions and backtracking.
    function agrees(state, arcs)
        lift = pt._lift_sides(arcs)
        sizes = min.(length.(lift.tiles), 3)
        counts = ntuple(k -> count(==(k), sizes), 3)
        pt._capacity(state) == pt._tile_capacity(counts...) || return false
        for a in keys(arcs), b in keys(arcs)
            i, u = lift.location[a]
            j, v = lift.location[b]
            r, x = pt._root_offset(state, a)
            s, y = pt._root_offset(state, b)
            (i == j) == (r == s) || return false
            i == j && v - u != y - x && return false
        end
        return true
    end

    rng = MersenneTwister(3287)
    for _ in 1:25
        state = pt._TileConstraints(6, 1)
        nodes = 1:12
        arcs = Dict(i => Tuple{Int,pt._Offset}[] for i in nodes)
        history = Tuple{typeof(pt._snapshot(state)),Int,Int}[]
        for _ in 1:40
            if !isempty(history) && rand(rng) < 0.35
                checkpoint, a, b = pop!(history)
                pt._rollback!(state, checkpoint)
                pop!(arcs[a])
                pop!(arcs[b])
            else
                a, b = rand(rng, nodes), rand(rng, nodes)
                offset = pt._Offset(rand(rng, -2:2, 3))
                checkpoint = pt._snapshot(state)
                push!(arcs[a], (b, offset))
                push!(arcs[b], (a, -offset))
                consistent = !isnothing(pt._lift_sides(arcs))
                @test pt._constrain!(state, a, b, offset) == consistent
                if consistent
                    push!(history, (checkpoint, a, b))
                else
                    pop!(arcs[a])
                    pop!(arcs[b])
                end
            end
            @test agrees(state, arcs)
        end
    end
end

@testset "All reconstruction-valid rotations survive pruning" begin
    pt = PeriodicTopology
    # Enumerate with only the original symmetry and subcycle checks. Copying
    # each branch also makes the reference independent of the undo logic.
    function reference(visit, faces, actions)
        function extend(succ, pred)
            r = findfirst(iszero, succ)
            if isnothing(r)
                links = pt._spherical_links(faces, succ, pred)
                isnothing(links) || visit(succ, links)
                return
            end
            for q in faces.incident[abs(faces.occurrences[r].edge)]
                (r == q || !iszero(pred[q])) && continue
                s, p = copy(succ), copy(pred)
                pt._force_sector!(s, p, Int[], faces, actions, r, q) && extend(s, p)
            end
        end
        succ = zeros(Int, length(faces.occurrences))
        extend(succ, copy(succ))
    end

    function witnesses(search, faces, actions)
        found = Set{Tuple}()
        search(faces, actions) do succ, links
            cells = pt._reconstruct(faces, actions, succ, links)
            isnothing(cells) || push!(found, Tuple(succ))
            return false # Continue even after a valid reconstruction.
        end
        return found
    end

    graphs = read_arc(joinpath(@__DIR__, "io", "fixtures", "nets.arc"))
    @testset "$name" for name in ("pcu", "bcu", "dia", "fcu", "srs", "qtz")
        data = pt._tiling_symmetry(graphs[name])
        net = pt._VoltageGraph(data.graph)
        rings = pt._strong_rings(net, nothing).rings
        actions = pt._face_actions(pt._FaceSet(net, rings), data.symmetries)
        orbits = pt._face_orbits(rings, actions)
        d = length(net.edges) - length(net.out)
        counts = Int[]
        for chosen in Iterators.product(fill((false, true), length(orbits))...)
            ids = sort([f for i in eachindex(orbits) if chosen[i] for f in orbits[i]])
            d < length(ids) <= 3d || continue
            faces = pt._FaceSet(net, rings[ids])
            pt._possible_links(faces; require_planar=true) || continue
            actions = pt._face_actions(faces, data.symmetries)
            expected = witnesses(reference, faces, actions)
            @test witnesses(pt._rotations, faces, actions) == expected
            if !isempty(expected)
                @test pt._admissible_links(faces; selected=true)
                @test pt._admissible_links(faces; selected=false)
            end
            push!(counts, length(expected))
        end
        # qtz includes all seven choices, even those dominated by the optimum.
        @test sort(counts) == (name == "qtz" ? [0, 0, 0, 0, 0, 0, 2] : [2])
    end
end
