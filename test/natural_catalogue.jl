@testset "Certified isometric ring catalogue" begin
    pt = PeriodicTopology
    keys = Dict(split(line, '\t') for line in eachline(joinpath(@__DIR__, "fixtures", "natural.tsv")))
    net(name) = pt._VoltageGraph(PeriodicGraph(keys[name]))

    # Full-lift distance tests along a single path are independent of the
    # antipodal traversal. Compare the words, including repeated edge IDs.
    function reference(g, bound)
        distances = pt._ring_distances(g, bound ÷ 2)
        return reduce(vcat, [sort!(pt._isometric_rings(g, n, distances)) for n in 3:bound])
    end

    for name in ("pcu", "bcu", "dia", "fcu")
        g = net(name)
        r = pt._natural_rings(g, nothing)
        @test r.complete && r.bound == max(r.certificate.even, r.certificate.odd)
        @test r.rings == reference(g, 8)
        @test all(pt._ring_key(-reverse(w)) == w for w in r.rings)
        @test iszero(r.certificate.odd) == (name != "fcu")
    end

    cube = pt._natural_rings(net("pcu"), nothing)
    @test cube.certificate == (; diameter=0, slack=0//1, even=6, odd=0)
    @test length.(cube.rings) == [4,4,4,6,6,6,6]
    @test length.(pt._natural_rings(net("bcu"), nothing).rings) == [fill(4,12); fill(6,4)]
    @test length.(pt._natural_rings(net("fcu"), nothing).rings) == [fill(3,8); fill(4,3)]

    # The generating set spans Z³ but has no unimodular triple. Its dual
    # bound needs nonzero residual walks, with different odd/even cutoffs.
    mixed = pt._VoltageGraph(PeriodicGraph("3 1 1 2 0 0 1 1 3 0 0 1 1 0 1 0 1 1 0 0 1"))
    r = pt._natural_rings(mixed, nothing)
    @test r.certificate == (; diameter=0, slack=5//3, even=14, odd=23)
    @test r.rings == reference(mixed, 9)
    @test count(w -> length(w) == 5, r.rings) == 2

    sheared = pt._VoltageGraph(PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 10000 0"))
    @test pt._natural_rings(sheared, nothing).certificate == cube.certificate
    @test length.(pt._natural_rings(sheared, nothing).rings) == length.(cube.rings)

    for name in ("pcu", "fcu", "qtz", "srs", "cdh", "mcf", "eci", "uoz")
        g = net(name)
        r = pt._natural_rings(g, 7)
        @test !r.complete && r.bound == 7 && isnothing(r.certificate)
        @test r.rings == reference(g, 7)
    end
    @test_throws ArgumentError pt._natural_rings(net("pcu"), 2)
end
