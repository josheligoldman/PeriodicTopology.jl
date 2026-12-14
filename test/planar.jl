@testset "Planar skeleton rotations" begin
    rng = MersenneTwister(61985)

    # Independently count faces by tracing directed darts. This checks
    # incident edge IDs, cyclic orders, and consistency across vertices.
    function spherical(orders, pairs)
        step = Dict{Int,Int}()
        for (v, order) in enumerate(orders)
            all(e -> v in pairs[e], order) || return false
            darts = [pairs[e][1] == v ? e : -e for e in order]
            for (i, dart) in enumerate(darts)
                step[-dart] = darts[mod1(i+1, length(darts))]
            end
        end
        length(step) == 2length(pairs) || return false
        faces = 0
        while !isempty(step)
            start = first(keys(step))
            e = pop!(step, start)
            while e != start
                e = pop!(step, e)
            end
            faces += 1
        end
        return length(orders) - length(pairs) + faces == 2
    end

    function check(g)
        labels = randperm(rng, nv(g))
        pairs = [(labels[src(e)], labels[dst(e)]) for e in edges(g)]
        shuffle!(rng, pairs)
        orders = PeriodicTopology._rigid_orders(nv(g), pairs)
        @test !isnothing(orders) == Graphs.is_planar(g)
        if !isnothing(orders)
            @test length(orders) == nv(g) && spherical(orders, pairs)
        end
    end

    for g in (complete_graph(5), complete_bipartite_graph(3, 3), complete_graph(4),
              cycle_graph(8), wheel_graph(64), complete_bipartite_graph(2, 50))
        check(g)
    end

    # A spanning cycle guarantees biconnectivity as we add random chords.
    for n in 4:30, _ in 1:40
        g = cycle_graph(n)
        for _ in 1:rand(rng, 0:2n)
            u, v = rand(rng, 1:n), rand(rng, 1:n)
            u == v || add_edge!(g, u, v)
        end
        check(g)
    end

    # Dense planar examples with long chains of nested return edges.
    for n in (8, 24, 96, 256), _ in 1:10
        g = complete_graph(3)
        triangles = [(1, 2, 3)]
        for v in 4:n
            i = rand(rng, eachindex(triangles))
            a, b, c = triangles[i]
            add_vertex!(g)
            for u in (a, b, c)
                add_edge!(g, v, u)
            end
            triangles[i] = (a, b, v)
            push!(triangles, (b, c, v), (c, a, v))
        end
        check(g)
    end
end
