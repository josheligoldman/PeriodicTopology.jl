# julia --project=. benchmark/stacks.jl [seconds-per-selection] [repetitions]
using Graphs: add_edge!
using PeriodicGraphs: PeriodicEdge, directedge
using PeriodicTopology
using StaticArrays: SA

const PT = PeriodicTopology
const STAGES = (:selection, :rotations, :reconstruction, :torus)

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
    return PT._Catalogue(faces, actions, orbits, m)
end

function check_winner(ctx, p)
    PT._primary_reason(ctx) == :ready || error("Unresolved stack p=$p")
    w = only(ctx.winners)
    ctx.best == length(w.ids) == 8p && length(w.lift.tiles) == 3p ||
        error("Expected T=$(3p) for p=$p")
    # Replay the selected support and the marking proof outside the timer.
    cat = ctx.cat
    PT._replay_cells(cat, w, nothing) && PT._positive_proof(w, cat.universe.net, nothing) ||
        error("Invalid stack witness at p=$p")
    return length(w.lift.tiles)
end

function measure(p, cat, budget)
    m = TilingMonitor(; timeout=budget)
    ctx = PT._PrimarySearch(cat, nothing, m)
    PT.tiling_stage!(m, :selection)
    elapsed = @timed PT._select!(ctx)
    PT.tiling_stage!(m, :idle)
    times = tiling_profile(m)
    tiles = check_winner(ctx, p)
    return (tiles, m.counts.nodes, elapsed.time, elapsed.bytes,
            (get(times, stage, 0.0) for stage in STAGES)...)
end

function benchmark(budget, repetitions)
    repetitions > 0 || error("Expected a positive number of repetitions")
    measure(12, prepare(12, 300), 300)
    println(stderr, "Julia $VERSION, primary stack selection only")
    println(join(("p", "run", "families", "T", "nodes", "seconds",
                  "allocated_bytes", string.(STAGES, "_s")...), '\t'))
    for p in (12, 24, 48, 96)
        cat = prepare(p, 30)
        for run in 1:repetitions
            row = measure(p, cat, budget)
            println(join((p, run, length(cat.orbits), row...), '\t'))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 2 || error("Expected [seconds-per-selection] [repetitions]")
    benchmark(parse(Float64, get(ARGS, 1, "10")), parse(Int, get(ARGS, 2, "3")))
end
