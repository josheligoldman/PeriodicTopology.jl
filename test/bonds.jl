@testset "Signed bond orders" begin
    pt = PeriodicTopology
    rng = MersenneTwister(831754)

    function permutations(xs)
        isempty(xs) && return [Int[]]
        return [[x; rest] for x in xs for rest in permutations(filter(!=(x), xs))]
    end
    circles(d) = [[1; tail] for tail in permutations(2:d)]

    function agrees(src, dst, p, ε)
        image = p[src]
        ε == -1 && reverse!(image)
        return any(i -> circshift(image, i) == dst, 0:length(src)-1)
    end

    function generator(order, shift, ε)
        p = similar(order)
        for (i, x) in enumerate(order)
            p[x] = order[mod1(1 + shift + ε*(i-1), length(order))]
        end
        return p, ε
    end

    # Independent exhaustive oracle. Record every order realizing each
    # signed permutation, then intersect the supports of the generators.
    @testset "Circle on $d darts" for d in 3:8
        supports = Dict{Tuple{Vector{Int},Int},BitSet}()
        for (i, order) in enumerate(circles(d)), shift in 0:d-1, ε in (-1, 1)
            push!(get!(BitSet, supports, generator(order, shift, ε)), i)
        end
        function check(gs)
            expected = isempty(gs) || !isempty(reduce(intersect, (get(supports, g, BitSet()) for g in gs)))
            order = pt._circle_order(d, gs)
            @test !isnothing(order) == expected
            if !isnothing(order)
                @test isperm(order) && length(order) == d
                @test all(g -> agrees(order, order, g...), gs)
            end
        end
        check(Tuple{Vector{Int},Int}[])
        if d <= 7
            signed = [(p, ε) for p in permutations(1:d) for ε in (-1, 1)]
            for g in signed
                check([g])
                if d <= 5
                    for h in signed
                        check([g, h])
                    end
                end
            end
        end
        for _ in 1:500
            check([(randperm(rng, d), rand(rng, (-1, 1))) for _ in 1:rand(rng, 1:8)])
            order = randperm(rng, d)
            gs = [generator(order, rand(rng, 0:d-1), rand(rng, (-1, 1))) for _ in 1:rand(rng, 1:8)]
            check(gs)
            p, ε = last(gs)
            gs[end] = p, -ε
            check(gs)
        end
    end

    @testset "Transport through the bond graph" begin
        Relation = pt._OrderRelation
        @test pt._bond_orders(Int[], Relation[]) == Vector{Int}[]
        @test pt._bond_orders([1, 2], [Relation(2, 2, [1, 2], -1)]) == [[1], [1, 2]]
        @test_throws ArgumentError pt._bond_orders([3, 4], [Relation(1, 2, [1, 2, 3], 1)])
        @test_throws ArgumentError pt._circle_order(4, [([2, 3, 1, 2], -1)])
        @test_throws ArgumentError pt._circle_order(4, [([2, 3, 1, 4], 0)])

        # Compare against the product of three independent order sets.
        # Include loops, reverse traversals, repeated and isolated variables.
        valid(orders, rs) = all(r -> agrees(orders[r.src], orders[r.dst], r.perm, r.sign), rs)
        for d in 3:4
            choices = circles(d)
            for _ in 1:300
                rs = [Relation(rand(rng, 1:3), rand(rng, 1:3), randperm(rng, d), rand(rng, (-1, 1)))
                      for _ in 1:rand(rng, 1:6)]
                expected = any(x -> valid(x, rs), Iterators.product(choices, choices, choices))
                orders = pt._bond_orders(fill(d, 3), rs)
                @test !isnothing(orders) == expected
                if !isnothing(orders)
                    @test valid(orders, rs)
                end
            end
        end

        # Many bonds can become synchronized after identifying the poles.
        # This class exceeds the original group bound and has 48 darts.
        d, n = 48, 137
        p = collect(1:d)
        rs = [Relation(i+1, i, p, -1) for i in 1:n-1]
        push!(rs, Relation(1, n, circshift(p, 1), 1), Relation(n, n, reverse(p), -1))
        orders = pt._bond_orders(fill(d, n), rs)
        @test !isnothing(orders) && valid(orders, rs)
        @test orders == pt._bond_orders(fill(d, n), rs)
        push!(rs, Relation(n, 1, p, -1))
        @test isnothing(pt._bond_orders(fill(d, n), rs))
    end
end
