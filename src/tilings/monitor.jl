"""A cooperative tiling deadline expired during `stage`."""
struct TilingTimeout <: Exception
    stage::Symbol
end
Base.showerror(io::IO, e::TilingTimeout) = print(io, "Tiling deadline exceeded during ", e.stage)

# Search counters are independent of the stage clock and survive a timeout.
Base.@kwdef mutable struct _SearchCounts
    nodes::Int = 0
    local_conflicts::Int = 0
    cap_conflicts::Int = 0
    shrink_probes::Int = 0
    pinned::Int = 0
    forced::Int = 0
    bound_prunes::Int = 0
    inherited_deletions::Int = 0
    forest_queries::Int = 0
    star_queries::Int = 0
    batch_queries::Int = 0
    cap_rejections::Int = 0
    group_calls::Int = 0
    cache_hits::Int = 0
    winners::Int = 0
    rank_rejections::Int = 0
    rotation_states::Int = 0
    complete_rotations::Int = 0
    rotation_rejections::Int = 0
    coverage_rejections::Int = 0
    disconnected_rejections::Int = 0
    articulation_rejections::Int = 0
    planarity_rejections::Int = 0
    reconstruction_rejections::Int = 0
end

"""
    TilingMonitor(; timeout=nothing)

Track exclusive wall times for one tiling search. An optional positive timeout
in seconds starts at construction and is shared by all monitored operations.
Use a fresh monitor per graph. Expiry raises [`TilingTimeout`](@ref).
"""
mutable struct TilingMonitor
    start::UInt64
    budget_ns::Float64
    stage::Symbol
    entered::UInt64
    elapsed::Dict{Symbol,UInt64}
    polls::UInt32
    counts::_SearchCounts
    trace::Union{Nothing,Vector{NamedTuple}}
end

function TilingMonitor(; timeout=nothing, trace=false)
    if !isnothing(timeout)
        isfinite(timeout) && timeout > 0 || throw(ArgumentError("timeout must be positive and finite"))
    end
    now = time_ns()
    return TilingMonitor(now, isnothing(timeout) ? Inf : 1e9 * timeout, :input, now,
                         Dict{Symbol,UInt64}(), 0, _SearchCounts(), trace ? NamedTuple[] : nothing)
end

@inline _count!(::Nothing, field) = nothing
@inline function _count!(m::TilingMonitor, field::Symbol)
    setfield!(m.counts, field, getfield(m.counts, field) + 1)
    return nothing
end

function _record_stage!(m, now)
    if m.stage != :idle
        m.elapsed[m.stage] = get(m.elapsed, m.stage, UInt64(0)) + (now - m.entered)
    end
    m.entered = now
end

@noinline function _expire!(m, now)
    _record_stage!(m, now)
    stage = m.stage
    m.stage = :idle
    throw(TilingTimeout(stage))
end

# Amortize clock reads in recursive searches. Stage boundaries always check.
@inline _poll!(::Nothing) = nothing
@inline function _poll!(m::TilingMonitor)
    m.polls += 0x00000001
    if iszero(m.polls & 0xff)
        now = time_ns()
        now - m.start >= m.budget_ns && _expire!(m, now)
    end
    return nothing
end

tiling_stage!(::Nothing, stage) = nothing

"""Check the deadline and start a named stage. Use `:idle` to stop timing."""
function tiling_stage!(m::TilingMonitor, stage::Symbol)
    now = time_ns()
    now - m.start >= m.budget_ns && _expire!(m, now)
    _record_stage!(m, now)
    m.stage = stage
    return nothing
end

"""Return exclusive seconds per stage, including an interrupted stage."""
function tiling_profile(m::TilingMonitor)
    seconds = Dict(k => v / 1e9 for (k, v) in m.elapsed)
    if m.stage != :idle
        seconds[m.stage] = get(seconds, m.stage, 0.0) + (time_ns() - m.entered) / 1e9
    end
    return seconds
end


# Nest exclusive clocks. Expiry has already charged its interrupted stage and
# set the clock to idle; never overwrite it with the caller's stage.
@inline _during(f, ::Nothing, stage) = f()
function _during(f, m::TilingMonitor, stage)
    previous = m.stage
    tiling_stage!(m, stage)
    try
        return f()
    finally
        m.stage == :idle || tiling_stage!(m, previous)
    end
end

_trace!(::Nothing, event) = nothing
function _trace!(m::TilingMonitor, event)
    isnothing(m.trace) || push!(m.trace, event)
    return nothing
end
