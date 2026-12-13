"""
    PeriodicComplexEmbedding(complex, coords[, unit_cell]; wrap=true)

Embed cells in fractional coordinates. Each supplied rank has one coordinate
per cell. The columns of the unit cell are Cartesian lattice vectors.
Geometry follows the storage order of each relation. Missing ranks are
permitted and produce no geometry for relations involving those ranks.
"""
struct PeriodicComplexEmbedding{D,T,L} <: AbstractPeriodicComplex{D}
    complex::PeriodicComplex{D}
    cell_coords::Dict{Int,Vector{SVector{D,T}}}
    incidence_geo::RelationTable{SVector{D,T}}
    adjacency_geo::RelationTable{NTuple{3,SVector{D,T}}}
    unit_cell::SMatrix{D,D,T,L}
end

const PeriodicComplexEmbedding2D{T} = PeriodicComplexEmbedding{2,T,4}
const PeriodicComplexEmbedding3D{T} = PeriodicComplexEmbedding{3,T,9}
_ranks(p::PeriodicComplexEmbedding) = _ranks(p.complex)

_position(coords, cell) = coords[cell.rank][cell.index] + cell.ofs

function _displacement(link::PeriodicIncidenceRelation, coords, cell)
    source = coords[link.src_rank][link.src_index]
    return cell * (_position(coords, link.dst) - source)
end

function _displacement(link::PeriodicAdjacencyRelation, coords, cell)
    source = coords[link.src_rank][link.src_index]
    via = _position(coords, link.through)
    dest = _position(coords, link.dst)
    return (cell * (source - via), cell * (dest - via), cell * (dest - source))
end

function _geometry(::Type{V}, relations, coords, cell) where V
    result = RelationTable{V}()
    for (r, targets) in relations
        result[r] = Dict{Int,Dict{Int,Vector{V}}}()
        for (s, sources) in targets
            vectors = result[r][s] = Dict{Int,Vector{V}}()
            haskey(coords, r) && haskey(coords, s) || continue
            for (i, links) in sources
                vectors[i] = [_displacement(link, coords, cell) for link in links]
            end
        end
    end
    return result
end

function _embed(c, coords, cell::SMatrix{D,D,T}) where {D,T}
    V = SVector{D,T}
    inc = _geometry(V, c.incidence, coords, cell)
    adj = _geometry(NTuple{3,V}, c.adjacency, coords, cell)
    return PeriodicComplexEmbedding(c, coords, inc, adj, cell)
end

function PeriodicComplexEmbedding(
    c::PeriodicComplex{D}, coords::AbstractDict{Int,<:AbstractVector{SVector{D,T}}},
    cell::SMatrix{D,D,T}=SMatrix{D,D,T}(I); wrap::Bool=true,
) where {D,T}
    points = Dict{Int,Vector{SVector{D,T}}}()
    shifts = Dict{Int,Vector{SVector{D,Int}}}()
    for (r, xs) in coords
        length(xs) == c.rank_sizes[r] || throw(DimensionMismatch("wrong coordinate count for rank $r"))
        points[r] = collect(xs)
        if wrap
            shifts[r] = [-floor.(Int, x) for x in xs]
            points[r] .+= shifts[r]
        end
    end
    wrapped = wrap ? _transformation(c; offsets=shifts)(c) : deepcopy(c)
    return _embed(wrapped, points, cell)
end

function PeriodicComplexEmbedding(
    coords::AbstractDict{Int,<:AbstractVector{SVector{D,T}}},
    cell::SMatrix{D,D,T}=SMatrix{D,D,T}(I); wrap::Bool=true,
) where {D,T}
    sizes = Dict{Int,Int}(r => length(xs) for (r, xs) in coords)
    return PeriodicComplexEmbedding(PeriodicComplex{D}(sizes), coords, cell; wrap)
end

PeriodicComplexEmbedding(p::PeriodicComplexEmbedding; wrap=true) =
    PeriodicComplexEmbedding(p.complex, p.cell_coords, p.unit_cell; wrap)

function _select(p::PeriodicComplexEmbedding{D,T}, ranks) where {D,T}
    coords = Dict{Int,Vector{SVector{D,T}}}(ranks[r] => copy(xs)
        for (r, xs) in p.cell_coords if haskey(ranks, r))
    return _embed(_select(p.complex, ranks), coords, p.unit_cell)
end

function (f::PeriodicComplexTransformation{D})(p::PeriodicComplexEmbedding{D,T}) where {D,T}
    c = f(p.complex)
    M = f.basis_change
    coords = empty(p.cell_coords)
    for (r, xs) in p.cell_coords
        shifted = haskey(f.rank_offsets, r) ? xs + f.rank_offsets[r] : xs
        order = get(f.rank_permutations, r, eachindex(xs))
        coords[r] = [M * shifted[i] for i in order]
    end
    return _embed(c, coords, M * p.unit_cell * _inverse(M))
end

function add_rank!(p::PeriodicComplexEmbedding{D,T}, rank::Int) where {D,T}
    add_rank!(p.complex, rank)
    p.cell_coords[rank] = SVector{D,T}[]
    p.incidence_geo[rank] = Dict()
    p.adjacency_geo[rank] = Dict()
    return nothing
end

function add_cell!(p::PeriodicComplexEmbedding{D,T}, r::Int, x::SVector{D,T}) where {D,T}
    points = p.cell_coords[r]
    i = add_cell!(p.complex, r)
    push!(points, x)
    return i
end

function compose_incidence!(p::PeriodicComplexEmbedding{D,T}, child, parent, mid) where {D,T}
    compose_incidence!(p.complex, child, parent, mid)
    merge!(p.incidence_geo, _geometry(SVector{D,T}, p.complex.incidence, p.cell_coords, p.unit_cell))
    return nothing
end

add_degree_features!(p::PeriodicComplexEmbedding, args...; kwargs...) =
    add_degree_features!(p.complex, args...; kwargs...)
