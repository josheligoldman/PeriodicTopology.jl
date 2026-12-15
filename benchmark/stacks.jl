# julia --project=. benchmark/stacks.jl [seconds-per-selection] [repetitions]
using Graphs: add_edge!
using PeriodicGraphs: PeriodicEdge, directedge
using PeriodicTopology
using StaticArrays: SA

const PT = PeriodicTopology
const STAGES = (:selection, :coarsening, :reconstruction, :rotations, :caps, :conflicts)

# One quotient site per triangular layer. Step indices are zero based.
function stack(p)
    g = PeriodicGraph{3}(p)
    for i in 1:p
        for t in (SA[1,0,0], SA[0,1,0], SA[1,-1,0])
            add_edge!(g, directedge(PeriodicEdge{3}(i, i, t)))
        end
        s = i-1 in (0, 2, 5) ? -1 : 1
        z = Int(i == p)
        for t in (SA[0,0,z], SA[-s,0,z], SA[0,-s,z])
            add_edge!(g, directedge(PeriodicEdge{3}(i, mod1(i+1, p), t)))
        end
    end
    return g
end

# All triangles are strong. A certified ordinary tiling on these triangles
# establishes completeness: every finite cycle in its lift bounds a finite
# binary sum of triangles. No raw-net ring-generation time is being measured.
function prepare(p, budget)
    m = TilingMonitor(; timeout=budget)
    PT.tiling_stage!(m, :symmetry)
    data = PT._tiling_symmetry(stack(p), m)
    net = PT._VoltageGraph(data.graph)
    PT.tiling_stage!(m, :rings)
    rings = PT._isometric_rings(net, 3, PT._ring_distances(net, 1, m), m)
    PT.tiling_stage!(m, :orbits)
    faces = PT._FaceSet(net, rings)
    actions = PT._face_actions(faces, data.symmetries, m)
    orbits = PT._face_orbits(rings, actions)
    length(net.out) == p && length(rings) == 8p && length(orbits) == 4p ||
        error("Unexpected close-packed catalogue at p=$p")
    cat = PT._Catalogue(faces, actions, orbits, m)
    PT.tiling_stage!(m, :validation)
    w = PT._direct(PT._CapSearch(cat, 64, m, false), trues(4p))
    w isa Symbol && error("Full stack failed validation at p=$p ($w)")
    return cat, (; witness=w, cache=PT._coarsening(w, cat.family, m))
end

function check_winner(ctx, p)
    ctx.best >= ctx.pending && !isempty(ctx.winners) || error("Unresolved stack p=$p")
    w = first(ctx.winners)
    ctx.best == length(w.ids) == 6p+6 && length(w.lift.tiles) == p+6 ||
        error("Expected C=$(p+6) for p=$p")
    # Replay once per measurement outside the timer, reusing the prevalidated
    # catalogue and checking every potentially violating family by the forest test.
    cat = ctx.cat
    PT._replay_cells(cat, w, nothing) && PT._replay_marking(cat, w, IdDict(), nothing) ||
        error("Invalid stack witness at p=$p")
    capped = PT._replay_caps(w.faces, w.lift, nothing)
    capped == w.capped || error("Incorrect cap flags at p=$p")
    cache = PT._coarsening(w, cat.family, nothing)
    removed = falses(length(cat.orbits))
    for o in unique(cat.family[w.ids[capped]])
        removed[o] = true
        PT._deletable(cache, removed) && error("Removable capped family at p=$p")
        removed[o] = false
    end
    return length(w.lift.tiles)
end

function measure(p, cat, parent, budget)
    # Each repetition starts with empty search caches. Enter through the
    # ordinary inheritance path, initially restricting by an empty deletion.
    m = TilingMonitor(; timeout=budget)
    ctx = PT._CapSearch(cat, nothing, m, false)
    PT.tiling_stage!(m, :selection)
    elapsed = @timed PT._visit!(ctx, PT._Selection(cat), parent)
    PT.tiling_stage!(m, :idle)
    times = tiling_profile(m)
    c = m.counts
    tiles = check_winner(ctx, p)
    optional = c.nodes == 1 ? length(cat.orbits) - c.pinned - c.forced : missing
    return (tiles, c.nodes, c.pinned, c.forced, optional, elapsed.time, elapsed.bytes,
            (get(times, stage, 0.0) for stage in STAGES)...)
end

function benchmark(budget, repetitions)
    repetitions > 0 || error("Expected a positive number of repetitions")
    measure(12, prepare(12, 300)..., 300)
    println(stderr, "Julia $VERSION, prevalidated stack selection only, all_optima=false")
    println(join(("p", "run", "families", "C", "nodes", "pinned", "forced",
                  "root_optional", "seconds", "allocated_bytes", string.(STAGES, "_s")...), '\t'))
    for p in (12, 24, 48, 96)
        cat, parent = prepare(p, 30)
        for run in 1:repetitions
            row = measure(p, cat, parent, budget)
            println(join((p, run, length(cat.orbits), row...), '\t'))
            flush(stdout)
        end
    end
end

length(ARGS) <= 2 || error("Expected [seconds-per-selection] [repetitions]")
benchmark(parse(Float64, get(ARGS, 1, "10")), parse(Int, get(ARGS, 2, "3")))
