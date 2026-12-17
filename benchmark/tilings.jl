# julia --project=. benchmark/tilings.jl [seconds-per-net] [name-key.tsv] [repeats]
using PeriodicTopology

const STAGES = (:input, :symmetry, :rings, :orbits, :selection, :conflicts, :rotations,
                :reconstruction, :torus, :factorization, :realizations, :mean, :variance,
                :moments, :complex)

function measure(g, timeout)
    monitor = TilingMonitor(; timeout)
    measured = @timed tiling_search(g; monitor)
    result = measured.value
    if !isempty(result.solutions)
        verify_tiling(g, result) || error("Invalid tiling certificate")
    end
    return (; result, times=tiling_profile(monitor), counts=monitor.counts, bytes=measured.bytes)
end

function benchmark(timeout, path, repeats)
    repeats > 0 || error("Expected a positive number of repetitions")
    fixtures = joinpath(@__DIR__, "..", "test", "fixtures")
    graphs = read_arc(joinpath(fixtures, "..", "io", "fixtures", "nets.arc"))
    warmup = [graphs["pcu"], graphs["bcu"]]
    for line in eachline(joinpath(fixtures, "strong_rings.tsv"))
        push!(warmup, PeriodicGraph(last(split(line, '\t'))))
    end
    for g in warmup
        measure(g, 300.0).result.status == :unique || error("Warmup failed")
    end

    counters = fieldnames(PeriodicTopology._SearchCounts)
    println(join(("net", "run", "status", "reason", "timeout_stage", "T", "mean", "variance",
                  "n_supports", "n_primary", "n_mean", "n_variance", "n_found", "moment_order",
                  "seconds", "allocated_bytes",
                  string.(STAGES, "_s")..., counters...), '\t'))
    for run in 1:repeats
        totals = Dict{Symbol,Int}()
        for line in eachline(path)
            name, key = split(line, '\t')
            row = measure(PeriodicGraph(key), timeout)
            result = row.result
            stats = result.statistics
            score = isnothing(result.score) ? ("-", "-", "-") : Tuple(result.score)
            multiplicity = result.complete ?
                (stats.n_supports, stats.n_primary, stats.n_mean, stats.n_variance,
                 stats.n_found, something(stats.moment_order, "-")) :
                ("-", "-", "-", "-", "-", "-")
            seconds = sum(values(row.times))
            times = (get(row.times, k, 0.0) for k in STAGES)
            counts = (getfield(row.counts, k) for k in counters)
            println(join((name, run, result.status, result.reason, something(stats.timeout_stage, "-"),
                          score..., multiplicity..., seconds, row.bytes, times..., counts...), '\t'))
            flush(stdout)
            status = result.reason == :timeout ? :timeout : result.status
            totals[status] = get(totals, status, 0) + 1
        end
        println(stderr, "Julia $VERSION, $(Sys.MACHINE), $(timeout)s per search, run $run ", totals)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 3 || error("Expected [seconds-per-net] [name-key.tsv] [repeats]")
    benchmark(parse(Float64, get(ARGS, 1, "2")), get(ARGS, 2, joinpath(@__DIR__, "nets.tsv")),
              parse(Int, get(ARGS, 3, "1")))
end
