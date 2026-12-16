@testset "Basic support certificates" begin
    pt = PeriodicTopology
    graphs = read_arc(joinpath(@__DIR__, "io", "fixtures", "nets.arc"))

    # Small bounded catalogues from the independent, prefix-distance walker.
    function catalogue(graph, limit; translations=false)
        data = pt._tiling_symmetry(graph)
        net = pt._VoltageGraph(data.graph)
        distances = pt._ring_distances(net, limit ÷ 2)
        words = [w for n in 3:limit for w in pt._isometric_rings(net, n, distances)]
        faces = pt._FaceSet(net, words)
        actions = pt._face_actions(faces, data.symmetries)
        translations && (actions = pt._ordinary_actions(actions))
        return pt._Catalogue(faces, actions, pt._face_orbits(words, actions), nothing)
    end

    # Independent §5.1 construction in tree gauge. These small presentations
    # have a unimodular triple of chord gains, so the other chord exponents
    # give integral coordinates on the gain kernel.
    function explicit_columns(faces)
        net = faces.net
        gains = pt._chord_voltages(net)
        chords = findall(!, net.tree)
        frame = first((a, b, c) for a in chords for b in chords for c in chords
                      if abs(det(hcat(gains[a], gains[b], gains[c]))) == 1)
        free = setdiff(chords, frame)
        cross_terms(u, v) = SA[u[1]*v[2], u[1]*v[3], u[2]*v[3]]
        return map(faces.words) do word
            u = b = SA[0, 0, 0]
            exponents = zeros(Int, length(net.edges))
            for edge in word
                i = abs(edge)
                x = gains[i]
                v = sign(edge) * x
                b += cross_terms(u, v)
                edge < 0 && (b += cross_terms(x, x))
                u += v
                exponents[i] += sign(edge)
            end
            @test iszero(u)
            return sum(isodd(x) << (i-1) for (i, x) in enumerate([exponents[free]; b]))
        end
    end
    function span(columns, ids)
        values = Set([0])
        for f in ids
            union!(values, [x ⊻ columns[f] for x in values])
        end
        return values
    end

    @testset "Augmented binary rank and separating requirements" begin
        for name in ("pcu", "dia", "bcu", "fcu", "qtz")
            g = graphs[name]
            change = PeriodicGraphTransformation([SA[i, 2, -i] for i in vertices(g)],
                                                  reverse(collect(vertices(g))),
                                                  SA[1 1 -1; 0 1 1; 0 0 -1])
            for graph in (g, change(g))
                cat = catalogue(graph, 6)
                columns = explicit_columns(cat.universe)
                target = 1 << count(!, cat.universe.net.tree)
                for mask in Iterators.product(fill((false, true), length(cat.orbits))...)
                    ids = pt._face_ids(cat, mask)
                    members = pt._rank_requirement(cat, ids, nothing)
                    @test isnothing(members) == (length(span(columns, ids)) == target)
                    isnothing(members) && continue
                    @test !any(i -> mask[i], members)
                    retained = findall(o -> o ∉ members, cat.family)
                    @test length(span(columns, retained)) < target
                end
            end
        end
    end

    @testset "Integral abelianization" begin
        for (columns, expected) in (([[2,0], [3,0], [0,1]], true),
                                    ([[2,1], [1,2]], false),  # determinant 3
                                    ([[1,2], [2,4]], false))
            @test pt._spans_integer_lattice!([BigInt.(c) for c in columns], nothing) == expected
        end
        # bcu's four generators have one primitive integral dependence.
        cat = catalogue(graphs["bcu"], 4)
        net = cat.universe.net
        w = first(filter(w -> allunique(abs.(w)), cat.universe.words))
        @test pt._marked_abelianization(net, [w], nothing)
        @test !pt._marked_abelianization(net, [repeat(w, 3)], nothing)
    end

    @testset "Decisions and conservative shrinking" begin
        decide(cat, mask; limit=nothing) = pt._classify_support(cat, BitVector(mask), limit, nothing)
        pcu = catalogue(graphs["pcu"], 6)
        coverage = decide(pcu, [0,0])
        @test (coverage.reason, coverage.members) == (:coverage, [1,2])
        @test pt._shrink_requirement(pcu, coverage.members, nothing) == [1]
        rank = decide(pcu, [0,1])
        @test (rank.reason, rank.members) == (:rank, [1])
        @test decide(pcu, [1,1]).reason == :capacity
        @test decide(pcu, [1,0]; limit=0).decision == :pending
        root = decide(pcu, [1,0])
        @test root.decision == :accept
        @test length(root.witness.geometry.tile_maps) == 1
        @test length(root.witness.actions) == 48
        @test pt._verify_torus_certificate(pcu.universe.net, root.witness.faces.words,
                                           root.witness.torus)
        qtz = catalogue(graphs["qtz"], 6)
        missing = decide(qtz, [1])
        @test missing.decision == :require && isempty(missing.members)

        bcu = catalogue(graphs["bcu"], 6)
        @test decide(bcu, [0,1,0]).reason == :nonplanar
        disconnected = decide(bcu, [0,0,1])
        @test (disconnected.reason, disconnected.members) == (:disconnected, [1,2])

        # Under translations each face is its own family. Incompatibility
        # excludes extensions but cannot on its own exclude subsets.
        p = catalogue(graphs["pcu"], 6; translations=true)
        incompatible = BitVector([1,1,0,1,1,0,0])
        closed = decide(p, incompatible)
        @test (closed.decision, closed.reason) == (:close, :orders)
        @test !pt._no_basic_subset(p, incompatible, nothing)
        f = catalogue(graphs["fcu"], 4; translations=true)
        partial = BitVector([1,0,1,0,1,0,1,0,1,0,0])
        cut = decide(f, partial)
        @test cut.reason == :articulation
        @test !isempty(cut.members) && !any(partial[cut.members])
        all_but_cut = trues(length(partial))
        all_but_cut[cut.members] .= false
        @test pt._no_basic_subset(f, all_but_cut, nothing)
    end
end
