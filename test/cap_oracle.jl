# Exhaustive small examples. No production selection, order iterator, dual
# forest, or cap predicate contributes to the reference set of solutions.
module CapOracle

using Test, PeriodicGraphs, PeriodicTopology
import Graphs
using ..RotationReference
const PT = PeriodicTopology

# Walk a lifted polygon from its own origin instead of reading link regions.
function rim(faces, side, z)
    vertices = Set{Tuple{Int,PT._Offset}}()
    for edge in faces.words[abs(side)]
        v, _, t = PT._step(faces.net, edge)
        push!(vertices, (v, z))
        z += t
    end
    return vertices
end

function caps(ids, faces, lift)
    result = Set{Int}()
    for sides in lift.tiles
        rims = Dict(s => rim(faces, s, last(lift.location[s])) for s in sides)
        for s in sides
            # Exact angles measured in half-turns, including the strict boundary.
            passes = all(rims[s]) do v
                sum(1 - 2//length(rims[t]) for t in sides if t != s && v in rims[t]) < 1
            end
            passes && push!(result, sign(s) * ids[abs(s)])
        end
    end
    return result
end

function boundary(w)
    tiles = map(w.lift.tiles) do sides
        disks = sort!([(w.ids[abs(s)], last(w.lift.location[s])) for s in sides])
        origin = last(first(disks))
        [(f, z-origin) for (f, z) in disks]
    end
    return sort!(tiles)
end

function catalogue(g)
    data = PT._tiling_symmetry(g)
    net = PT._VoltageGraph(data.graph)
    words = PT._strong_rings(net, nothing).rings
    actions = PT._face_actions(PT._FaceSet(net, words), data.symmetries)
    orbits = PT._face_orbits(words, actions)
    family = zeros(Int, length(words))
    for (o, orbit) in enumerate(orbits)
        family[orbit] .= o
    end
    return (; net, words, orbits, family, data.symmetries)
end

function selection(cat, mask)
    ids = findall(mask[cat.family])
    faces = PT._FaceSet(cat.net, cat.words[ids])
    actions = PT._face_actions(faces, cat.symmetries)
    return (; ids, mask, faces, actions)
end

# Glue the surviving disks and test the marking afresh. This also applies
# when the surviving order came from skipping a deleted family's sectors.
function realize(s, succ, links)
    isnothing(links) && return nothing
    cells = PT._reconstruct(s.faces, s.actions, succ, links)
    isnothing(cells) && return nothing
    proof = PT._torus_test(s.faces.net, s.faces.words; limit=2000)
    @test proof.status != :unknown
    proof.status == :yes || return nothing
    return (; s..., cells..., caps=caps(s.ids, s.faces, cells.lift))
end

function delete_to(w, child)
    PT._possible_links(child.faces; require_planar=true) || return nothing
    kept = findall(r -> w.ids[r.face] in child.ids, w.faces.occurrences)
    index = zeros(Int, length(w.successor))
    index[kept] = eachindex(kept)
    succ = map(kept) do i
        j = w.successor[i]
        while iszero(index[j])
            j = w.successor[j]
        end
        index[j]
    end
    return realize(child, succ, PT._spherical_links(child.faces, succ, invperm(succ)))
end

function enumerate_masks(cat)
    # Every tile has at least three sides, so C > 0 and 3C ≤ 2F.
    d = length(cat.net.edges) - length(cat.net.out)
    cases = NamedTuple[]
    for bits in Iterators.product(fill((false, true), length(cat.orbits))...)
        s = selection(cat, BitVector(bits))
        valid = NamedTuple[]
        spherical = 0
        if d < length(s.ids) <= 3d && PT._possible_links(s.faces; require_planar=true)
            RotationReference.orders(s.faces, s.actions) do succ, links
                spherical += 1
                w = realize(s, succ, links)
                isnothing(w) || push!(valid, w)
            end
        end
        push!(cases, (; selection=s, spherical, valid))
    end
    return cases
end

function check_restrictions(cat, cases, w)
    cache = PT._coarsening(w, cat.family)
    removable = falses(length(cat.orbits))
    for (; selection, valid) in cases
        issubset(selection.ids, w.ids) || continue
        removed = w.mask .& .!selection.mask
        any(removed) || continue
        child = delete_to(w, selection)
        legal = !isnothing(child)
        @test legal == !isempty(valid)
        @test PT._deletable(cache, removed) == legal
        legal || continue
        @test any(other -> other.successor == child.successor, valid)
        @test issubset(child.caps, w.caps)
        count(removed) == 1 && (removable .|= removed)
        for middle in cases
            ids = middle.selection.ids
            if issubset(selection.ids, ids) && issubset(ids, w.ids)
                @test !isempty(middle.valid)
            end
        end
    end
    @test PT._removable(cache, w.mask) == removable
    return removable
end

function exhaustive(cat)
    cases = enumerate_masks(cat)
    eligible = NamedTuple[]
    for case in cases
        for w in case.valid
            # Every compatible superset of a valid mask must reconstruct.
            for larger in cases
                issubset(w.ids, larger.selection.ids) || continue
                @test larger.spherical == length(larger.valid)
            end
            removable = check_restrictions(cat, cases, w)
            any(f -> removable[cat.family[abs(f)]], w.caps) || push!(eligible, w)
        end
    end
    best = maximum(w -> length(w.ids), eligible)
    winners = [w for w in eligible if length(w.ids) == best]
    return (; winners, cases, eligible)
end

# Test P without the Euler bound. An incomplete planar subset passes, even
# when it has no spherical order on the full set of edge germs.
function local_conflict(s)
    faces = s.faces
    covered = all(ids -> length(ids) >= 2, faces.incident)
    for (v, star) in enumerate(faces.net.out)
        index = Dict(germ => i for (i, germ) in enumerate(star))
        link = Graphs.SimpleGraph(length(star))
        for (a, b) in faces.corners[v]
            Graphs.add_edge!(link, index[PT._germ(faces, a)], index[PT._germ(faces, b)])
        end
        covered &= Graphs.is_connected(link) && isempty(Graphs.articulation(link))
        for components in Graphs.connected_components(link)
            length(components) <= 4 && continue
            sub, _ = Graphs.induced_subgraph(link, components)
            edges = Tuple.(collect(Graphs.edges(sub)))
            isnothing(PT._rigid_orders(length(components), edges)) && return true
        end
    end
    covered || return false
    found = false
    RotationReference.orders(s.faces, s.actions) do _, _
        found = true
    end
    return !found
end

function check_conflicts(trace, cases, eligible)
    for event in trace
        event.event == :learn || continue
        @test !any(w -> all(w.mask[event.members]), eligible)
        function fails(members)
            case = only(c for c in cases if findall(c.selection.mask) == sort(members))
            event.kind == :local && return local_conflict(case.selection)
            @test event.kind == :cap
            return !isempty(case.valid) && !any(w -> w.mask == case.selection.mask, eligible)
        end
        @test fails(event.members)
        for o in event.members
            @test !fails(setdiff(event.members, (o,)))
        end
    end
end

function compare(g, cat, oracle)
    (; winners, cases, eligible) = oracle
    monitor = TilingMonitor(trace=true)
    full = cap_tiling_search(g; monitor)
    check_conflicts(monitor.trace, cases, eligible)
    @test full.status == :global_optimum
    @test full.ties_complete
    @test verify_tiling(g, full)
    w = first(winners)
    @test full.score == full.upper_bound == (F=length(w.ids), C=length(w.lift.tiles))
    expected = Set((x.ids, boundary(x)) for x in winners)
    actual = [s.certificate for s in full.solutions]
    @test length(actual) == length(expected)
    @test Set((x.ids, boundary(x)) for x in actual) == expected
    for x in actual
        @test cat.words[x.ids] == x.faces.words
        sides = caps(x.ids, x.faces, x.lift)
        @test x.capped == [f in sides || -f in sides for f in x.ids]
    end
    return full
end

function check_tcj(cat, winner)
    allfaces = selection(cat, trues(length(cat.orbits)))
    RotationReference.orders(allfaces.faces, allfaces.actions) do succ, links
        w = realize(allfaces, succ, links)
        tiles(f) = w.spheres[first(w.lift.location[f])].F
        # The horizontal triangles in this fixture stay within one layer.
        horizontal(f) = allequal(first(PT._step(cat.net, e)) for e in cat.words[f])
        removed = setdiff(w.ids, winner.ids)
        @test length(removed) == 6
        @test all(horizontal, removed)
        @test sort([minmax(tiles(f), tiles(-f)) for f in removed]) ==
              [(4, 4), (4, 4), (4, 8), (4, 8), (4, 8), (4, 8)]
    end
end

function graphs()
    nets = read_arc(joinpath(@__DIR__, "io", "fixtures", "nets.arc"))
    extra = Dict{String,PeriodicGraph{3}}()
    for file in ("caps.tsv", "rotation_ties.tsv")
        for line in eachline(joinpath(@__DIR__, "fixtures", file))
            name, key = split(line, '\t')
            extra[name] = PeriodicGraph{3}(key)
        end
    end
    return merge(nets, extra)
end

@testset "Exhaustive cap tilings" begin
    nets = graphs()
    for name in ("pcu", "bcu", "dia", "fcu", "srs", "qtz", "hcp", "tcj", "vbe", "rht-x")
        @testset "$name" begin
            cat = catalogue(nets[name])
            oracle = exhaustive(cat)
            result = compare(nets[name], cat, oracle)
            if name == "fcu"
                @test any(result.certificate.capped)
            elseif name == "hcp"
                @test result.score == (F=14, C=4)
                @test sort(length.(result.certificate.lift.tiles)) == [6, 6, 8, 8]
            elseif name == "tcj"
                @test result.score == (F=26, C=6)
                @test sort(length.(result.certificate.lift.tiles)) == [6, 6, 10, 10, 10, 10]
                check_tcj(cat, first(oracle.winners))
            end
        end
    end
end

@testset "Eight cap-tie winners on one mask" begin
    g = graphs()["cap-tie"]
    cat = catalogue(g)
    @test length(cat.orbits) == 33
    full = cap_tiling_search(g)
    @test full.status == :global_optimum && full.ties_complete
    @test full.score == (F=65, C=20)
    @test verify_tiling(g, full)
    witnesses = [s.certificate for s in full.solutions]
    @test all(w -> w.ids == eachindex(cat.words), witnesses)
    @test length(witnesses) == length(unique(boundary.(witnesses))) == 8
    # One deletion probe per family, rebuilding the inherited orders literally.
    removable = map(eachindex(cat.orbits)) do o
        mask = trues(length(cat.orbits))
        mask[o] = false
        !isnothing(delete_to(first(witnesses), selection(cat, mask)))
    end
    @test count(removable) == 14
    for w in witnesses
        @test !any(f -> removable[cat.family[abs(f)]], caps(w.ids, w.faces, w.lift))
    end
    one = cap_tiling_search(g; all_optima=false)
    @test one.status == :global_optimum && !one.ties_complete
    @test only(one.solutions).complex == full.complex == first(full.solutions).complex
    @test one.score == full.score && verify_tiling(g, one)
end

end # module
