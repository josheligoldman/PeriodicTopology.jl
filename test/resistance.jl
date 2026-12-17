# Independent construction of the full covariance from physical walks. Pin
# the last vertex and assemble each tile afresh in the frame of its window.
function direct_resistance(w)
    net, words = w.faces.net, w.faces.words
    n = length(net.out)
    Q = Rational{BigInt}
    B = zeros(Q, length(net.edges), n+2)
    for (i, e) in enumerate(net.edges)
        e.src != n && (B[i,e.src] -= 1)
        e.dst.v != n && (B[i,e.dst.v] += 1)
        B[i,n:end] = e.dst.ofs
    end
    function rim(f, z)
        vertices = Set{Tuple{Int,typeof(z)}}()
        for id in words[f]
            e = net.edges[abs(id)]
            push!(vertices, (id > 0 ? e.src : e.dst.v, z))
            z += sign(id)*e.dst.ofs
        end
        return vertices
    end
    function tile(side)
        t, z = w.lift.location[side]
        return union((rim(abs(s), last(w.lift.location[s]) - z)
                      for s in w.lift.tiles[t])...)
    end
    function center(vertices)
        c = zeros(Q, n+2)
        for (i, z) in vertices
            i != n && (c[i] += 1)
            c[n:end] += z
        end
        return c ./ length(vertices)
    end
    H = zeros(Q, length(words), n+2)
    for f in eachindex(words)
        H[f,:] = center(rim(f, SA[0,0,0])) - (center(tile(f)) + center(tile(-f))) ./ 2
    end
    K = H * inv(B' * B) * H'
    @test eltype(K) == Q
    return (; μ=tr(K), ν=2sum(abs2, K), K)
end

# By cyclicity, the face covariance K and the smaller variable-space
# matrix A have the same traces of positive powers. Compare each power
# directly, independently of the production characteristic polynomial.
function direct_moment_winners(tied, p)
    counts = Int[]
    length(tied) == 1 && return tied, counts
    powers = [w.K^2 for w in tied]
    survivors = collect(eachindex(tied))
    for _ in 3:p
        for i in survivors
            powers[i] = powers[i] * tied[i].K
        end
        best = minimum(i -> tr(powers[i]), survivors)
        filter!(i -> tr(powers[i]) == best, survivors)
        push!(counts, length(survivors))
        length(survivors) == 1 && break
    end
    return tied[survivors], counts
end

# Move the origin of every tile, start each rim one edge later and reverse
# it. Every copied face must be restored to its old position in its tile.
function moved_representatives(w)
    pt = PeriodicTopology
    net = w.faces.net
    words = [-reverse(circshift(word, -1)) for word in w.faces.words]
    shifts = [SA[t,-3t,2t] for t in eachindex(w.spheres)]
    spheres = [(; corners=[(v, z+shifts[t]) for (v,z) in s.corners])
               for (t,s) in enumerate(w.spheres)]
    location = copy(w.lift.location)
    for (side, (t, z)) in w.lift.location
        step = first(w.faces.words[abs(side)])
        location[-side] = (t, z + shifts[t] + last(pt._step(net, step)))
    end
    return (; faces=pt._FaceSet(net, words), spheres, lift=(; location))
end

@testset "Exact generalized resistance" begin
    pt = PeriodicTopology
    fixtures = joinpath(@__DIR__, "fixtures", "rotation_ties.tsv")
    names = Dict(split(row, '\t') for row in eachline(fixtures))
    vbe = PeriodicGraph(names["vbe"])
    function checked_score(g)
        result = tiling_search(g)
        @test result.complete && !isempty(result.solutions)
        for solution in result.solutions
            w = solution.certificate
            net = w.faces.net
            (; μ, ν, K) = direct_resistance(w)
            @test (result.score.μ, result.score.ν) == (μ, ν)
            s₃ = tr(K^3)
            moved = moved_representatives(w)
            for pin in eachindex(net.out)
                model = pt._resistance_model(net; pin)
                @test pt._mean_resistance(model, w) == μ
                for candidate in (w, moved)
                    scores = pt._resistance_scores(model, candidate)
                    @test (scores.μ, scores.ν) == (μ, ν)
                    @test tr(scores.A^3) == s₃
                end
            end
        end
        return result.score
    end

    @test checked_score(make_pcu_graph()) == (T=1, μ=0, ν=0)
    checked_score(PeriodicGraph(names["rht-x"]))
    offsets = [SA[i,2i,-i] for i in 1:8]
    change = PeriodicGraphTransformation(offsets, collect(8:-1:1),
                                         SA[1 2 -1; 0 1 1; 0 0 -1])
    score = checked_score(vbe)
    @test checked_score(change(vbe)) == score
    @test checked_score(make_supercell(vbe, [2,1,1])) == score
end
