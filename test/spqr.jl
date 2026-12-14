# Independent characterization of the unique normalized decomposition:
# the skeletons form a tree glued exactly at their virtual poles, no S-S
# or P-P edge remains, and no R skeleton admits a further split.
function check_spqr(n, edges)
    parts = PeriodicTopology._spqr(n, edges)
    m = length(edges)
    tree = SimpleGraph(length(parts))
    occurrences = [Int[] for _ in 1:m+length(parts)-1]
    poles = fill((0, 0), length(occurrences))
    copies = zeros(Int, n)
    for (i, part) in enumerate(parts)
        labels = Int[]
        for (a, b, e) in part.edges
            append!(labels, (a, b))
            if isempty(occurrences[e])
                poles[e] = (a, b)
            else
                (a, b) == poles[e] || return false
            end
            push!(occurrences[e], i)
        end
        unique!(labels)
        copies[labels] .+= 1
        index = Dict(v => j for (j, v) in enumerate(labels))
        g = SimpleGraph(length(labels))
        for (a, b, _) in part.edges
            add_edge!(g, index[a], index[b])
        end
        is_connected(g) || return false
        if part.kind == :P
            nv(g) == 2 && length(part.edges) >= 3 || return false
        elseif part.kind == :S && n == 2
            length(part.edges) == 2 || return false
        elseif part.kind == :S
            ne(g) == length(part.edges) && all(==(2), degree(g)) || return false
        else
            part.kind == :R && nv(g) >= 4 && ne(g) == length(part.edges) || return false
            # Test every possible pair of poles by deleting each vertex
            # in turn and checking for a cut vertex in the remaining graph.
            for v in vertices(g)
                h = copy(g)
                rem_vertex!(h, v)
                is_connected(h) && isempty(articulation(h)) || return false
            end
        end
    end
    for e in 1:m
        length(occurrences[e]) == 1 && poles[e] == edges[e] || return false
    end
    for e in m+1:length(occurrences)
        length(occurrences[e]) == 2 || return false
        i, j = occurrences[e]
        i != j && add_edge!(tree, i, j) || return false
        parts[i].kind == parts[j].kind != :R && return false
        a, b = poles[e]
        copies[a] -= 1
        copies[b] -= 1
    end
    return is_connected(tree) && all(==(1), copies)
end

@testset "SPQR decomposition of biconnected links" begin
    rng = MersenneTwister(757)
    for k in (2, 3, 8)
        @test check_spqr(2, fill((1, 2), k))
    end

    # All labelled biconnected simple graphs on up to five vertices.
    for n in 3:5
        pairs = [(u, v) for u in 1:n for v in u+1:n]
        for mask in 0:(1 << length(pairs))-1
            count_ones(mask) >= n || continue
            g = SimpleGraph(n)
            es = [p for (i, p) in enumerate(pairs) if isodd(mask >> (i - 1))]
            for (a, b) in es
                add_edge!(g, a, b)
            end
            is_connected(g) && isempty(articulation(g)) || continue
            @test check_spqr(n, es)
        end
    end

    # Adding open ears guarantees biconnectivity. Ears of length one
    # exercise multiple edges and merging a pre-split bond into another.
    for _ in 1:250
        n = 3
        es = [(1, 2), (2, 3), (3, 1)]
        for _ in 1:rand(rng, 2:20)
            a = rand(rng, 1:n)
            b = mod1(a + rand(rng, 1:n-1), n)
            path = [a; n+1:n+rand(rng, 0:3); b]
            n += length(path)-2
            append!(es, zip(path, path[2:end]))
        end
        perm = randperm(rng, n)
        @test check_spqr(n, [(perm[u], perm[v]) for (u, v) in shuffle!(rng, es)])
    end
end
