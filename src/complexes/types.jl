abstract type AbstractPeriodicComplex{N} end

abstract type AbstractPeriodicGraphMode end
struct IncidenceMode    <: AbstractPeriodicGraphMode end
struct AdjacencyMode    <: AbstractPeriodicGraphMode end
struct SubdivMode       <: AbstractPeriodicGraphMode end
struct FullMode         <: AbstractPeriodicGraphMode end

struct PeriodicCell{N}
    rank::Int
    index::Int
    ofs::SVector{N,Int}
end
PeriodicCell{N}(rk::Int, idx::Int) where {N} = PeriodicCell{N}(rk, idx, zero(SVector{N,Int}))

struct PeriodicIncidenceRelation{N}
    src_rank::Int
    src_index::Int
    dst::PeriodicCell{N}
end
PeriodicIncidenceRelation(src_rk::Int, src_idx::Int, dst_rk::Int, dst_idx::Int, ofs::SVector{N,Int}) where {N} =
    PeriodicIncidenceRelation{N}(src_rk, src_idx, PeriodicCell{N}(dst_rk, dst_idx, ofs))

struct PeriodicAdjacencyRelation{N}
    src_rank::Int
    src_index::Int
    through::PeriodicCell{N}
    dst::PeriodicCell{N}
end
function PeriodicAdjacencyRelation(r::Int, i::Int, t::Int, k::Int, via::SVector{D,Int},
                                   s::Int, j::Int, offset::SVector{D,Int}) where D
    return PeriodicAdjacencyRelation(r, i, PeriodicCell(t, k, via), PeriodicCell(s, j, offset))
end

# Relations and their geometric counterparts use the same nested keys:
# source rank, related rank, source index. Feature rows follow cell order.
const RelationTable{R} = Dict{Int,Dict{Int,Dict{Int,Vector{R}}}}
const Features{T} = Dict{Int,Dict{String,T}}

"""
    PeriodicComplex{D}(rank_sizes)

A D-periodic collection of cells with integer rank labels and one-based indices.
Pass a dictionary of counts, a vector of empty ranks, or a number of empty ranks.
"""
struct PeriodicComplex{D} <: AbstractPeriodicComplex{D}
    rank_sizes::Dict{Int,Int}
    incidence::RelationTable{PeriodicIncidenceRelation{D}}
    adjacency::RelationTable{PeriodicAdjacencyRelation{D}}
    categorical_features::Features{Vector{Int}}
    continuous_features::Features{Matrix{Float64}}
end
const PeriodicComplex2D = PeriodicComplex{2}
const PeriodicComplex3D = PeriodicComplex{3}

function PeriodicComplex{D}(sizes::Dict{Int,Int},
                            incidence=RelationTable{PeriodicIncidenceRelation{D}}(),
                            adjacency=RelationTable{PeriodicAdjacencyRelation{D}}()) where D
    all(>=(0), values(sizes)) || throw(ArgumentError("negative rank size"))
    categorical = Features{Vector{Int}}(r => Dict() for r in keys(sizes))
    continuous = Features{Matrix{Float64}}(r => Dict() for r in keys(sizes))
    return PeriodicComplex{D}(copy(sizes), incidence, adjacency, categorical, continuous)
end

PeriodicComplex{D}(ranks::AbstractVector{Int}) where D =
    PeriodicComplex{D}(Dict{Int,Int}(r => 0 for r in ranks))
PeriodicComplex{D}(n::Int) where D = PeriodicComplex{D}(1:n)

function Base.:(==)(a::PeriodicComplex, b::PeriodicComplex)
    return typeof(a) == typeof(b) && a.rank_sizes == b.rank_sizes &&
           a.incidence == b.incidence && a.adjacency == b.adjacency &&
           a.categorical_features == b.categorical_features &&
           a.continuous_features == b.continuous_features
end

function add_rank!(complex::PeriodicComplex{N}, rank::Int)::Nothing where {N}
    if haskey(complex.rank_sizes, rank)
        throw(ArgumentError("Rank $rank already exists in this PeriodicComplex."))
    end
    complex.rank_sizes[rank] = 0
    complex.categorical_features[rank] = Dict{String, Vector{Int}}()
    complex.continuous_features[rank] = Dict{String, Matrix{Float64}}()
    return nothing
end

has_cell(c::PeriodicComplex, r::Int, i::Int) = 1 <= i <= get(c.rank_sizes, r, 0)

function add_cells!(complex::PeriodicComplex{N}, rank::Int, count::Int)::Int where {N}
    if !haskey(complex.rank_sizes, rank)
        throw(ArgumentError("Rank $rank does not exist in this PeriodicComplex."))
    end
    count >= 0 || throw(ArgumentError("negative cell count"))
    complex.rank_sizes[rank] += count
    return complex.rank_sizes[rank]
end

function add_cell!(complex::PeriodicComplex{N}, rank::Int)::Int where {N}
    return add_cells!(complex, rank, 1)
end

Base.show(io::IO, c::PeriodicComplex{N}) where {N} = print(io, "PeriodicComplex{$N}(...)")
function Base.show(io::IO, ::MIME"text/plain", complex::PeriodicComplex{N}) where {N}
    println(io, "PeriodicComplex{$N} with $(length(complex.rank_sizes)) ranks:")
    for (rank, count) in sort(collect(complex.rank_sizes))
        println(io, "  Rank $rank: $count cells")
    end
end

"""
    PeriodicComplexTransformation{N, L}

Encodes an equivalence mapping between two `PeriodicComplex{N}` structures.
Stores a per-rank cell permutation, per-rank integer lattice offsets (applied
before permutation), and an integer basis change (applied last). Computed by
`equiv_mapping`; applied to a `PeriodicComplexEmbedding` via function-call syntax.
"""
struct PeriodicComplexTransformation{N, L}
    rank_permutations::Dict{Int,Vector{Int}}
    rank_offsets::Dict{Int,Vector{SVector{N,Int}}}
    basis_change::SMatrix{N, N, Int, L}
end

function _require_cell(c, r, i)
    has_cell(c, r, i) || throw(ArgumentError("no cell $i at rank $r"))
end

function _insert!(table::RelationTable{R}, r, s, i, relation) where R
    targets = get!(Dict{Int,Dict{Int,Vector{R}}}, table, r)
    sources = get!(Dict{Int,Vector{R}}, targets, s)
    push!(get!(Vector{R}, sources, i), relation)
    return nothing
end
