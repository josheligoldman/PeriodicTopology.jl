@testset "PC trees" begin
    pt = PeriodicTopology

    # Independent oracle: root at leaf 1 and concatenate child words in
    # every legal order, ignoring the embedding and SPQR implementation.
    function permutations(xs)
        isempty(xs) && return [Int[]]
        return [[x; tail] for x in xs for tail in permutations(filter(!=(x), xs))]
    end

    function words(t, u, parent)
        u <= t.d && return [[u]]
        adj = t.adj[u]
        p = findfirst(==(parent), adj)
        children = [adj[p+1:end]; adj[1:p-1]]
        orders = t.fixed[u] ? [children, reverse(children)] : permutations(children)
        sub = Dict(v => words(t, v, u) for v in children)
        return [reduce(vcat, w) for order in orders for w in Iterators.product((sub[v] for v in order)...)]
    end

    function family(t)
        isnothing(t) && return Set{Vector{Int}}()
        return Set([[1; w] for w in words(t, only(t.adj[1]), 1)])
    end

    function relabel(orders, p)
        return Set(circshift(w, 1-findfirst(==(1), w)) for w in (p[o] for o in orders))
    end

    function random_tree(rng, d)
        adj = [Int[] for _ in 1:d]
        fixed = falses(d)
        children = collect(2:d)
        while length(children) > 1
            shuffle!(rng, children)
            k = rand(rng, 2:length(children))
            group = splice!(children, 1:k)
            push!(adj, group)
            push!(fixed, k == 2 || rand(rng, Bool))
            for v in group
                push!(adj[v], length(adj))
            end
            push!(children, length(adj))
        end
        push!(adj[1], only(children))
        push!(adj[end], 1)
        return pt._PCTree(adj, fixed, d)
    end

    @testset "Transport and invariant intersection" begin
        split = pt._PCTree([[5], [5], [6], [6], [1,2,6], [3,4,5]],
                           BitVector([0,0,0,0,1,1]), 4)
        @test pt._tree_action(split, [3,4,1,2]) == [3,4,1,2,6,5]
        @test isnothing(pt._tree_action(split, [1,3,2,4]))
        @test isnothing(pt._tree_action(split, [1,2,3]))
        @test isnothing(pt._tree_action(split, [1,2,3,3]))
        @test family(pt._invariant_tree(split, [[1,3,2,4]])) == Set([[1,2,4,3], [1,3,4,2]])
        @test isnothing(pt._invariant_tree(split, [[1,3,2,4], [1,4,3,2]]))

        rng = MersenneTwister(8706)
        for d in 3:7, _ in 1:14
            a, b = random_tree(rng, d), random_tree(rng, d)
            A, B = family(a), family(b)
            @test family(pt._pc_intersection(a, b)) == intersect(A, B)
            maps = d <= 5 ? permutations(collect(1:d)) : [randperm(rng, d) for _ in 1:8]
            for p in maps
                image = pt._tree_action(a, p)
                @test !isnothing(image) == (relabel(A, p) == A)
                if !isnothing(image)
                    @test image[1:d] == p
                    @test isperm(image)
                    @test all(u -> issetequal(image[a.adj[u]], a.adj[image[u]]), eachindex(image))
                end
            end
            p = randperm(rng, d)
            group = [collect(1:d)]
            while p[group[end]] != first(group)
                push!(group, p[group[end]])
            end
            invariant = pt._invariant_tree(a, group)
            expected = reduce(intersect, (relabel(A, q) for q in group))
            @test family(invariant) == expected
            if !isnothing(invariant)
                @test all(q -> !isnothing(pt._tree_action(invariant, q)), group)
            end
        end
    end

    @testset "High-degree fixed and unrestricted stars" begin
        d = 1000
        adj = [[d+1] for _ in 1:d]
        push!(adj, collect(1:d))
        star = pt._PCTree(adj, falses(d+1), d)
        swap = collect(1:d)
        swap[1:2] = [2,1]
        @test pt._tree_action(star, swap) == [swap; d+1]
        star.fixed[end] = true
        @test isnothing(pt._tree_action(star, swap))
        for p in (circshift(collect(1:d), 37), collect(d:-1:1))
            @test pt._tree_action(star, p) == [p; d+1]
        end
    end
end
