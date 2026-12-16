# Exhaustive §12 check. Work backwards from actual marked orders on every
# support. A legal placement orbit at Y is witnessed by a proper, locally
# strong one-family extension whose orders restrict to Y. This avoids both
# requirement traversals, the production subdivision code and root reduction.
module NaturalOracle
using Test, Graphs, PeriodicTopology
using ..RotationReference
const PT = PeriodicTopology

function all_orders(cat)
    net = cat.universe.net
    q = count(!, net.tree)
    basic = Set{Vector{Int}}()
    proper = NamedTuple[]
    for mask in Iterators.product(fill((false, true), length(cat.orbits))...)
        ids = findall(o -> mask[o], cat.family)
        q <= length(ids) <= 3*(q-1) || continue
        faces = PT._FaceSet(net, cat.universe.words[ids])
        PT._possible_links(faces; require_planar=true) || continue
        # Independent graph planarity check before any orders. In hcp a
        # nonplanar link otherwise generates over 10^17 cyclic tuples.
        index = zeros(Int, 2 * length(net.edges))
        valid = all(eachindex(net.out)) do v
            link = PT._simple_link(faces, v, index)
            isempty(Graphs.articulation(link)) && Graphs.is_planar(link)
        end
        valid || continue
        actions = PT._face_actions(faces, [a.symmetry for a in cat.actions])
        ordinary = PT._ordinary_actions(actions)
        # Even dia has 207 million cyclic tuples. On larger products use
        # the test-only exhaustive iterator with early rejection of nonzero
        # shell offsets and impossibility of the required number of tiles.
        total = prod(v -> factorial(big(length(v)-1)), faces.incident)
        enumerate_orders = total <= 1_000 ? RotationReference.orders : RotationReference._rotations
        enumerate_orders(faces, ordinary) do succ, links
            cells = PT._reconstruct(faces, ordinary, succ, links)
            isnothing(cells) && return false
            proof = PT._torus_test(net, faces.words)
            proof.status == :yes || return false
            push!(basic, ids)
            all(a -> PT._preserves_sectors(a, faces.occurrences, succ), actions) || return false
            all(a -> !isnothing(PT._tile_images(a, cells.lift)), actions) || return false
            strong = all(cells.lift.tiles) do tile
                lengths = [length(faces.words[abs(s)]) for s in tile]
                count(==(maximum(lengths)), lengths) >= 2
            end
            push!(proper, (; ids, faces, geometry=cells, strong))
            return false
        end
    end
    minimal = filter(ids -> !any(s -> s ⊊ ids, basic), basic)
    return minimal, proper
end

# Compare each directed order after deleting missing occurrences. Keep both
# global orientations throughout. An inserted disk lies in the sector just
# before its next retained occurrence, which fixes its carrier and offset.
function restriction(fine, coarse)
    fine.ids == coarse.ids && return nothing
    issubset(coarse.ids, fine.ids) || return nothing
    renumber = zeros(Int, length(fine.geometry.successor))
    for (i, f) in enumerate(coarse.ids)
        j = findfirst(==(f), fine.ids)
        renumber[fine.faces.ranges[j]] = coarse.faces.ranges[i]
    end
    function following(i)
        j = fine.geometry.successor[i]
        while iszero(renumber[j])
            j = fine.geometry.successor[j]
        end
        return renumber[j]
    end
    for (i, a) in enumerate(renumber)
        iszero(a) && continue
        following(i) == coarse.geometry.successor[a] || return nothing
    end
    return map(setdiff(fine.ids, coarse.ids)) do f
        # All edge occurrences of this inserted rim must identify the
        # same lifted parent when traced around their own cyclic orders.
        j = findfirst(==(f), fine.ids)
        locations = map(fine.faces.ranges[j]) do i
            p = fine.faces.occurrences[i]
            r = coarse.faces.occurrences[following(i)]
            tile, z = coarse.geometry.lift.location[-sign(r.edge)*r.face]
            return (f, tile, z + r.anchor - p.anchor)
        end
        return only(unique(locations))
    end
end

# Explicit physical edge sets, including translated copies of the same
# edge. Join boundary faces wherever they meet off the cut.
function patches(cat, parent, placement)
    function edges_at(faces, f, z)
        return Set((abs(r.edge), z + r.anchor)
                   for r in faces.occurrences[faces.ranges[f]])
    end
    f, t, shift = placement
    rim = edges_at(cat.universe, f, shift)
    lift = parent.geometry.lift
    faces = map(lift.tiles[t]) do side
        border = edges_at(parent.faces, abs(side), last(lift.location[side]))
        return setdiff(border, rim)
    end
    graph = SimpleGraph(length(faces))
    for i in eachindex(faces), j in 1:i-1
        isdisjoint(faces[i], faces[j]) || add_edge!(graph, i, j)
    end
    parts = connected_components(graph)
    @test length(parts) == 2
    return parts
end

function survivors(cat, parent, extensions)
    single = unique(filter(extensions) do inserted
        all(x -> cat.family[x[1]] == cat.family[first(inserted)[1]], inserted)
    end)
    sides = Dict(p => patches(cat, parent, p) for orbit in single for p in orbit)
    function beats(p, q)
        p[2] == q[2] || return false
        length(cat.universe.words[p[1]]) <= length(cat.universe.words[q[1]]) || return false
        return all(!isdisjoint(x, y) for x in sides[p], y in sides[q])
    end
    surviving = filter(single) do orbit
        !any(beats(p, q) for rival in single if rival != orbit for p in rival for q in orbit)
    end
    return Set(Iterators.flatten(surviving))
end

# Check every proper strict coarsening of each strong realization, including
# intermediate coarsenings that still contain removable interfaces.
function accepted(cat, proper)
    terminal = [w.strong for w in proper]
    history = trues(length(proper))
    comparisons = 0
    for (i, coarse) in enumerate(proper)
        extensions = Dict{Int,Vector}()
        for (j, fine) in enumerate(proper)
            fine.strong || continue
            inserted = restriction(fine, coarse)
            isnothing(inserted) && continue
            @test coarse.strong
            extensions[j] = inserted
        end
        isempty(extensions) && continue
        alive = survivors(cat, coarse, collect(values(extensions)))
        terminal[i] = isempty(alive)
        for (j, inserted) in extensions
            comparisons += 1
            history[j] &= issubset(inserted, alive)
        end
    end
    return proper[terminal .& history], comparisons
end

# Marked labels and relative offsets, with one translation per whole tile.
function boundaries(w)
    lift = w.geometry.lift
    cells = map(lift.tiles) do tile
        labels = [(w.ids[abs(s)], last(lift.location[s])) for s in tile]
        origin = last(minimum(labels))
        return sort!([(id, z-origin) for (id, z) in labels])
    end
    return sort!(cells)
end

@testset "Exhaustive marked orders and all actual coarsenings" begin
    inputs = Dict(split(line, '\t')[1] => PeriodicGraph(split(line, '\t')[2])
                  for line in eachline(joinpath(@__DIR__, "fixtures", "natural.tsv")))
    @testset "$name" for name in ("pcu", "dia", "bcu", "fcu", "fsh", "hcp", "mcf")
        result = natural_tilings(inputs[name]; max_length=6)
        @test result.completeness.comparisons
        cat = PT._natural_catalogue(result.graph, result.symmetries, result.enumeration, nothing)
        minimal, proper = all_orders(cat)
        roots, stats = PT._basic_roots(cat, nothing, nothing)
        @test isempty(stats.pending)
        @test Set(w.ids for w in roots) == minimal
        for root in roots
            expected = Set(boundaries(w) for w in proper if w.strong && w.ids == root.ids)
            actual = Set()
            PT._proper_orders(root, nothing) do w
                push!(actual, boundaries(w))
            end
            @test actual == expected
        end
        answers, comparisons = accepted(cat, proper)
        expected = Set(boundaries(w) for w in answers)
        actual = [boundaries(s.certificate) for s in result.solutions]
        @test allunique(actual)
        @test Set(actual) == expected
        name == "mcf" && @test comparisons > 0
    end
end
end
