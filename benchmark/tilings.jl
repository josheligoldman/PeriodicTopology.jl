# julia --project=. benchmark/tilings.jl [seconds-per-net] [name-key.tsv] [repeats]
using PeriodicTopology

const STAGES = (:symmetry, :rings, :orbits, :selection, :conflicts, :rotations,
                :reconstruction, :torus, :coarsening, :caps, :ties, :complex)

function measure(g, timeout, all_optima)
    monitor = TilingMonitor(; timeout)
    status, stage, score = :timeout, "-", nothing
    measured = @timed try
        cap_tiling_search(g; monitor, all_optima)
    catch err
        err isa TilingTimeout || rethrow()
        stage = err.stage
        nothing
    end
    result = measured.value
    times = tiling_profile(monitor)
    if !isnothing(result)
        status, score = result.status, result.score
        if !isempty(result.solutions)
            verify_tiling(g, result) || error("Invalid tiling certificate")
        end
    end
    ties = !isnothing(result) && result.ties_complete
    return (; status, stage, score, times, counts=monitor.counts, ties, bytes=measured.bytes)
end

function benchmark(timeout, path, repeats)
    cube = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
    fixtures = joinpath(@__DIR__, "..", "test", "fixtures")
    warmup = [cube]
    for file in ("caps.tsv", "rotation_ties.tsv"), line in eachline(joinpath(fixtures, file))
        push!(warmup, PeriodicGraph(last(split(line, '\t'))))
    end
    push!(warmup, read_arc(joinpath(fixtures, "..", "io", "fixtures", "nets.arc"))["bcu"])
    for g in warmup
        for all_optima in (false, true)
            measure(g, 300.0, all_optima).status == :global_optimum || error("Warmup failed")
        end
    end
    counters = fieldnames(PeriodicTopology._SearchCounts)
    println(join(("net", "run", "mode", "status", "timeout_stage", "F", "C",
                  "ties_complete", "seconds", "allocated_bytes", string.(STAGES, "_s")...,
                  counters...), '\t'))
    for run in 1:repeats, all_optima in (false, true)
        mode = all_optima ? "all" : "one"
        totals = Dict{Symbol,Int}()
        for line in eachline(path)
            name, key = split(line, '\t')
            graph = PeriodicGraph(key)
            row = measure(graph, timeout, all_optima)
            score = isnothing(row.score) ? ("-", "-") : Tuple(row.score)
            seconds = sum(values(row.times))
            times = (get(row.times, k, 0.0) for k in STAGES)
            counts = (getfield(row.counts, k) for k in counters)
            println(join((name, run, mode, row.status, row.stage, score..., row.ties, seconds,
                          row.bytes, times..., counts...), '\t'))
            flush(stdout)
            totals[row.status] = get(totals, row.status, 0) + 1
        end
        println(stderr, "Julia $VERSION, $(Sys.MACHINE), $(timeout)s per search, run $run, $mode ", totals)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 3 || error("Expected [seconds-per-net] [name-key.tsv] [repeats]")
    benchmark(parse(Float64, get(ARGS, 1, "2")), get(ARGS, 2, joinpath(@__DIR__, "nets.tsv")),
              parse(Int, get(ARGS, 3, "1")))
end
