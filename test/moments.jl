@testset "Exact higher moments" begin
    Q = Rational{BigInt}
    coefficients(A) = PeriodicTopology._moment_coefficients!(copy(A))
    traces(A) = [tr(A^r) for r in axes(A, 1)]

    for (left, right, order) in (([1,1,4], [0,3,3], 3),
                                 ([0,4,7,11], [1,2,9,10], 4),
                                 ([1,2,3], [3,1,2], nothing))
        A, B = Matrix{Q}(Diagonal(left)), Matrix{Q}(Diagonal(right))
        s, t = traces(A), traces(B)
        a, b = coefficients(A), coefficients(B)
        @test findfirst(s .!= t) == order
        result = PeriodicTopology._moment_winners([a, b])
        @test result.order == order
        @test result.indices == (isnothing(order) ? [1, 2] : [2])
        if isnothing(order)
            @test a == b == [-6]
        else
            @test findfirst(a .!= b) == order - 2
            @test t < s && b > a
            @test s[order] - t[order] == order * (b[order-2] - a[order-2])
        end
    end

    # A discarded candidate cannot re-enter by winning a later coefficient.
    @test PeriodicTopology._moment_winners([[0, 9], [1, 1], [1, 2]]) ==
          (indices=[3], order=4)
    @test PeriodicTopology._moment_winners([[0, 9], [1, 1], [1, 1]]) ==
          (indices=[2,3], order=nothing)

    # Recover every coefficient independently from traces of matrix powers.
    # Include a forced pivot swap, a zero subcolumn and dense rational inputs.
    function check(A)
        s = traces(A)
        c = Q[1]
        for r in eachindex(s)
            push!(c, -sum(c[r+1-i]*s[i] for i in 1:r) / r)
        end
        @test coefficients(A) == c[4:end]
    end
    check(Q[1 3 2 1; 0 1 5 2; 2 3 1 6; 1 2 4 1])
    check(Q[1 3 2 1; 0 1 5 2; 0 3 1 6; 0 2 4 1])
    rng = MersenneTwister(53)
    for p in 3:8
        check(big.(rand(rng, -8:8, p, p)) .// rand(rng, 1:5, p, p))
    end
end
