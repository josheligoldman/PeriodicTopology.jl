# julia --project=. benchmark/tilings.jl [seconds-per-net] [name-key.tsv]
using PeriodicTopology

const STAGES = (:symmetry, :rings, :orbits, :selection, :rotations,
                :reconstruction, :torus, :complex)

function measure(g, timeout)
    monitor = TilingMonitor(; timeout)
    status, stage, score = :timeout, "-", nothing
    result = try
        tiling_search(g; monitor)
    catch err
        err isa TilingTimeout || rethrow()
        stage = err.stage
        nothing
    end
    times = tiling_profile(monitor)
    if !isnothing(result)
        status, score = result.status, result.score
        if !isnothing(result.certificate)
            verify_tiling(g, result) || error("Invalid tiling certificate")
        end
    end
    return (; status, stage, score, times, counts=monitor.counts)
end

function benchmark(timeout, path)
    cube = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
    warm = measure(cube, 300.0) # warm up the search and verifier outside the budget
    warm.status == :global_optimum || error("Warmup failed")
    counters = fieldnames(typeof(warm.counts))
    println(join(("net", "status", "timeout_stage", "F", "C", "L", "seconds",
                  string.(STAGES, "_s")..., counters...), '\t'))
    totals = Dict{Symbol,Int}()
    for line in eachline(path)
        name, key = split(line, '\t')
        row = measure(PeriodicGraph(key), timeout)
        score = isnothing(row.score) ? ("-", "-", "-") : Tuple(row.score)
        seconds = sum(values(row.times))
        times = (get(row.times, k, 0.0) for k in STAGES)
        counts = (getfield(row.counts, k) for k in counters)
        println(join((name, row.status, row.stage, score..., seconds, times..., counts...), '\t'))
        flush(stdout)
        totals[row.status] = get(totals, row.status, 0) + 1
    end
    println(stderr, "Julia $VERSION, $(timeout)s per search, ", totals)
end

length(ARGS) <= 2 || error("Expected [seconds-per-net] [name-key.tsv]")
benchmark(parse(Float64, get(ARGS, 1, "2")), get(ARGS, 2, joinpath(@__DIR__, "nets.tsv")))
