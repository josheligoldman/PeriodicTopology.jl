"""A cooperative tiling deadline expired during `stage`."""
struct TilingTimeout <: Exception
    stage::Symbol
end
Base.showerror(io::IO, e::TilingTimeout) = print(io, "Tiling deadline exceeded during ", e.stage)

# Search counters are independent of the stage clock and survive a timeout.
Base.@kwdef mutable struct _SearchCounts
    rotation_states::Int = 0
    complete_rotations::Int = 0
    sector_rejections::Int = 0
    translation_rejections::Int = 0
    capacity_rejections::Int = 0
    coverage_rejections::Int = 0
    disconnected_rejections::Int = 0
    articulation_rejections::Int = 0
    planarity_rejections::Int = 0
    nonspherical_rejections::Int = 0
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
end

function TilingMonitor(; timeout=nothing)
    if !isnothing(timeout)
        isfinite(timeout) && timeout > 0 || throw(ArgumentError("timeout must be positive and finite"))
    end
    now = time_ns()
    return TilingMonitor(now, isnothing(timeout) ? Inf : 1e9 * timeout, :input, now,
                         Dict{Symbol,UInt64}(), 0, _SearchCounts())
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
