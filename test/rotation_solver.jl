@testset "Synchronized link embeddings" begin
    pt = PeriodicTopology
    rng = MersenneTwister(47244)
    # The test graphs are biconnected multigraphs. Controls are signed
    # vertex IDs, with shared dart labels given by positions in ports.
    function spherical(edges, ports, orders)
        next = zeros(Int, 2length(edges))
        for (v, ids) in enumerate(ports)
            order = orders[v]
            darts = [2e - (edges[e][1] == v) for e in ids[order]]
            for (i, dart) in enumerate(darts)
                next[isodd(dart) ? dart+1 : dart-1] = darts[mod1(i+1, length(darts))]
            end
        end
        regions = 0
        for start in eachindex(next)
            next[start] == 0 && continue
            regions += 1
            u = start
            while next[u] != 0
                v = next[u]
                next[u] = 0
                u = v
            end
            u == start || return false
        end
        return length(ports) - length(edges) + regions == 2
    end
    function equivalent(a, b)
        length(a) == length(b) || return false
        i = findfirst(==(first(a)), b)
        return !isnothing(i) && circshift(b, 1-i) == a
    end
    allowed(order, stabilizer) = all(stabilizer) do (perm, ε)
        equivalent(perm[order], ε == 1 ? order : reverse(order))
    end
    function brute(edges, ports, classes, stabilizers)
        orders = [collect(eachindex(p)) for p in ports]
        function search(i)
            i > length(classes) && return spherical(edges, ports, orders)
            group = classes[i]
            order = collect(eachindex(ports[abs(first(group))]))
            function extend(j)
                if j > length(order)
                    allowed(order, stabilizers[i]) || return false
                    for x in group
                        orders[abs(x)] = x < 0 ? reverse(order) : copy(order)
                    end
                    return search(i+1)
                end
                for k in j:length(order)
                    order[j], order[k] = order[k], order[j]
                    extend(j+1) && return true
                    order[j], order[k] = order[k], order[j]
                end
                return false
            end
            return extend(2)
        end
        return search(1)
    end

    function dynamic(edges, ports, classes, stabilizers)
        s = pt._EmbeddingChoices()
        projections = pt._project!(s, edges, ports)
        isnothing(projections) && return false
        orbits = pt._SyncOrbit[]
        for (group, stab) in zip(classes, stabilizers)
            members = [pt._Projection(projections[abs(x)].tree, sign(x) .* projections[abs(x)].refs)
                       for x in group]
            pt._schedule!(s, orbits, pt._SyncOrbit(members, stab))
        end
        solution = pt._synchronize!(s, orbits)
        isnothing(solution) && return false
        orders = [length(ports[i]) == 2 ? [1,2] :
                  pt._read_order(projections[i], solution.flips, solution.orders)
                  for i in eachindex(ports)]
        @test spherical(edges, ports, orders)
        for (group, stab) in zip(classes, stabilizers)
            oriented = [x > 0 ? orders[x] : reverse(orders[-x]) for x in group]
            @test all(o -> equivalent(o, first(oriented)), oriented)
            @test allowed(first(oriented), stab)
        end
        return true
    end

    for trial in 1:300
        n = rand(rng, 3:10)
        edges = [(i, mod1(i+1, n)) for i in 1:n]
        for _ in 1:rand(rng, 1:7)
            u = rand(rng, 1:n)
            push!(edges, (u, mod1(u+rand(rng, 1:n-1), n)))
        end
        ports = [shuffle!(rng, findall(e -> v in e, edges)) for v in 1:n]
        classes = Vector{Int}[]
        for d in 3:maximum(length, ports)
            vs = shuffle!(rng, findall(p -> length(p) == d, ports))
            while !isempty(vs)
                group = splice!(vs, 1:rand(rng, 1:min(3, length(vs))))
                push!(classes, group .* rand(rng, (-1, 1), length(group)))
            end
        end
        degrees = [length(ports[abs(first(g))]) for g in classes]
        stabilizers = [[(collect(1:d), 1)] for d in degrees]
        expected = StaticRotations.feasible(edges, ports, classes)
        @test dynamic(edges, ports, classes, stabilizers) == expected
        if prod(d -> factorial(big(d-1)), degrees; init=1) <= 3000
            @test brute(edges, ports, classes, stabilizers) == expected
            g = rand(rng, eachindex(classes))
            d = degrees[g]
            perm = collect(1:d)
            labels = randperm(rng, d)
            for i in 1:2:2rand(rng, 1:d÷2)
                a, b = labels[i], labels[i+1]
                perm[a], perm[b] = b, a
            end
            push!(stabilizers[g], (perm, rand(rng, (-1, 1))))
            @test dynamic(edges, ports, classes, stabilizers) ==
                  brute(edges, ports, classes, stabilizers)
        end
    end
end
