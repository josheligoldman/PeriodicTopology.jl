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
        @test RotationReference._tile_capacity(a, b, c) == packed(sizes)
    end
end

@testset "Translation constraints and rollback" begin
    ref = RotationReference
    t = SA[1, 0, -2]
    state = ref._TileConstraints(3, 2)
    start = ref._snapshot(state)
    @test ref._constrain!(state, 1, 1, zero(t))
    @test !ref._constrain!(state, 1, 1, t)
    @test ref._constrain!(state, 1, 2, t)
    @test ref._constrain!(state, 3, 2, -t)
    @test ref._constrain!(state, 1, 3, 2t)
    @test !ref._constrain!(state, 1, 3, -2t)
    @test ref._capacity(state) == 2
    @test ref._constrain!(state, 3, 4, t)
    @test ref._capacity(state) == 1
    ref._rollback!(state, start)
    @test ref._capacity(state) == 2
    @test ref._constrain!(state, 1, 3, -2t)

    # Compare all relative offsets and the size counters to a fresh traversal
    # of the side graph after both additions and backtracking.
    function agrees(state, arcs)
        lift = PeriodicTopology._lift_sides(arcs)
        sizes = min.(length.(lift.tiles), 3)
        counts = ntuple(k -> count(==(k), sizes), 3)
        ref._capacity(state) == ref._tile_capacity(counts...) || return false
        for a in keys(arcs), b in keys(arcs)
            i, u = lift.location[a]
            j, v = lift.location[b]
            r, x = ref._root_offset(state, a)
            s, y = ref._root_offset(state, b)
            (i == j) == (r == s) || return false
            i == j && v - u != y - x && return false
        end
        return true
    end

    rng = MersenneTwister(3287)
    for _ in 1:25
        state = ref._TileConstraints(6, 1)
        nodes = 1:12
        arcs = Dict(i => Tuple{Int,PeriodicTopology._Offset}[] for i in nodes)
        history = Tuple{typeof(ref._snapshot(state)),Int,Int}[]
        for _ in 1:40
            if !isempty(history) && rand(rng) < 0.35
                checkpoint, a, b = pop!(history)
                ref._rollback!(state, checkpoint)
                pop!(arcs[a])
                pop!(arcs[b])
            else
                a, b = rand(rng, nodes), rand(rng, nodes)
                offset = PeriodicTopology._Offset(rand(rng, -2:2, 3))
                checkpoint = ref._snapshot(state)
                push!(arcs[a], (b, offset))
                push!(arcs[b], (a, -offset))
                consistent = !isnothing(PeriodicTopology._lift_sides(arcs))
                @test ref._constrain!(state, a, b, offset) == consistent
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

@testset "Rotation feasibility and fixed-mask reconstruction" begin
    pt = PeriodicTopology
    function witnesses(search, faces, actions)
        found = Set{Tuple}()
        search(faces, actions) do succ, links
            cells = pt._reconstruct(faces, actions, succ, links)
            isnothing(cells) || push!(found, Tuple(succ))
            return false # Continue even after a valid reconstruction.
        end
        return found
    end

    # A rotation can reconstruct even if the marked torus test later
    # rejects it. Compare spherical feasibility and reconstruction separately.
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
            expected = witnesses(RotationReference.orders, faces, actions)
            @test witnesses(RotationReference._rotations, faces, actions) == expected
            if pt._admissible_links(faces; selected=true)
                spherical = Set{Tuple}()
                RotationReference.orders(faces, actions) do succ, links
                    push!(spherical, Tuple(succ))
                end
                result = pt._rotation(faces, actions)
                @test isnothing(result) == isempty(spherical)
                if !isnothing(result)
                    @test Tuple(result.succ) in spherical
                    @test isempty(expected) || Tuple(result.succ) in expected
                    # Undo the iterator's simultaneous-reversal quotient
                    # before comparing to the directed sector oracle.
                    actual = Set{Tuple}()
                    state = pt._rotation_state(faces, actions)
                    pt._each_rotation(state) do succ, _
                        push!(actual, Tuple(succ), Tuple(invperm(succ)))
                        return false
                    end
                    @test actual == spherical
                end
            end
            if !isempty(expected)
                @test pt._admissible_links(faces; selected=true)
                @test pt._admissible_links(faces; selected=false)
            end
            push!(counts, length(expected))
        end
        # qtz includes all seven choices, even those dominated by the optimum.
        @test sort(counts) == (name == "qtz" ? [0, 0, 0, 0, 0, 0, 2] : [2])
    end

    # Both historical masks use the whole catalogue. These are fixed-mask
    # rotation regressions, independent of whether either order passes caps.
    for line in eachline(joinpath(@__DIR__, "fixtures", "rotation_ties.tsv"))
        name, key = split(line, '\t')
        @testset "Tied rotations on $name" begin
            g = PeriodicGraph(key)
            data = pt._tiling_symmetry(g)
            net = pt._VoltageGraph(data.graph)
            faces = pt._FaceSet(net, pt._strong_rings(net, nothing).rings)
            actions = pt._face_actions(faces, data.symmetries)
            @test length(faces.words) == (name == "vbe" ? 16 : 32)
            orders = Set{Tuple}()
            symbols = Set{DressSymbol}()
            RotationReference.orders(faces, actions) do succ, links
                push!(orders, Tuple(succ))
                cells = pt._reconstruct(faces, actions, succ, links)
                @test !isnothing(cells)
                complex = pt._tiling_complex(faces, cells.lift)
                @test length(cells.lift.tiles) == (name == "vbe" ? 4 : 11)
                push!(symbols, dress_symbol(complex))
            end
            @test length(orders) == 4
            @test length(symbols) == 2
            @test witnesses(RotationReference._rotations, faces, actions) == orders
            @test Tuple(pt._rotation(faces, actions).succ) in orders
        end
    end
end
