"""
    DressSymbol(s, m)

A three-dimensional Delaney–Dress symbol with one row per chamber. Columns
of `s` give the one-based neighbors across a vertex, edge, face or tile change
(in that order). Columns of `m` give the orders for consecutive pairs of
changes, conventionally called m₀₁, m₁₂ and m₂₃.

Use `isvalid` to check raw tables. Use [`dress_symbol`](@ref) to obtain a
minimal, canonically numbered symbol from a periodic tiling.
"""
struct DressSymbol
    s::Matrix{Int}
    m::Matrix{Int}
end

Base.length(ds::DressSymbol) = size(ds.s, 1)
Base.:(==)(a::DressSymbol, b::DressSymbol) = a.s == b.s && a.m == b.m
Base.hash(ds::DressSymbol, h::UInt) = hash(ds.m, hash(ds.s, h))

"""
    dress_symbol(tiling::PeriodicComplex{3}) -> DressSymbol

Compute the minimal Delaney–Dress symbol of a connected 3D tiling in
WebGavrog's canonical chamber order. Only downward incidences from tiles to
faces to edges to vertices (ranks 4 through 1) are required.
"""
function dress_symbol(tiling::PeriodicComplex{3})
    s = _chamber_neighbors(tiling)
    _connected(eachrow(s)) || throw(ArgumentError("disconnected tiling chambers"))
    # Translations act freely on flags, so the orbit periods in this cover
    # already give the full m values. Keep these when taking the quotient.
    cover = DressSymbol(s, _chamber_periods(s))
    return _canonical_symbol(_minimal_symbol(cover))
end
