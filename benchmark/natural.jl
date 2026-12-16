# julia --project=. benchmark/natural.jl [seconds] [name-key.tsv] [ring-limit]
using PeriodicTopology

function run_search(graph, monitor, max_length)
    try
        return natural_tilings(graph; monitor, max_length)
    catch err
        # Keep the unsupported nets in a mixed sample's denominator.
        err isa ArgumentError &&
            err.msg == "a nontrivial finite symmetry commutes with translations" || rethrow()
        return nothing
    end
end

function benchmark(seconds, path, max_length)
    cube = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
    verify_tiling(cube, run_search(cube, TilingMonitor(), nothing)) || error("failed warmup")
    # Compile the bounded code path too when requested.
    isnothing(max_length) || run_search(cube, TilingMonitor(), 6)
    stages = (:input, :symmetry, :cutoff, :distances, :rings, :orbits, :supports, :shrinking,
              :rotations, :torus, :realizations, :reconstruction, :placements, :subdivisions,
              :terminal, :history, :complex)
    println(join(("net", "status", "reason", "stage", "scope", "solutions", "bound", "rings",
                  "n", "k", "h", "m", "nodes", "roots", "seconds", string.(stages, "_s")...), '\t'))
    for line in eachline(path)
        name, key = split(line, '\t')
        graph = PeriodicGraph(key)
        monitor = TilingMonitor(timeout=seconds)
        elapsed = @elapsed result = run_search(graph, monitor, max_length)
        if isnothing(result)
            scope = isnothing(max_length) ? :global : :bounded
            println(join((name, :unresolved, :unsupported_symmetry, :symmetry, scope, 0,
                          fill("-", 8)..., elapsed, fill("-", length(stages))...), '\t'))
            flush(stdout)
            continue
        end
        isempty(result.solutions) || verify_tiling(graph, result) || error("failed replay on $name")
        times = tiling_profile(monitor)
        stats = result.statistics
        sel = get(stats, :selection, (;))
        cat = result.enumeration
        println(join((name, result.status, result.reason, get(stats, :timeout_stage, "-"),
                      result.scope, length(result.solutions), isnothing(cat) ? "-" : cat.bound,
                      isnothing(cat) ? "-" : length(cat.rings),
                      (get(sel, k, "-") for k in (:n,:k,:h,:m,:nodes,:roots))...,
                      elapsed, (get(times, stage, 0.0) for stage in stages)...), '\t'))
        flush(stdout)
    end
end

benchmark(parse(Float64, get(ARGS, 1, "2")), get(ARGS, 2, joinpath(@__DIR__, "nets.tsv")),
          length(ARGS) >= 3 ? parse(Int, ARGS[3]) : nothing)
