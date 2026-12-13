function _relations(c, table, r, s)
    haskey(c.rank_sizes, r) && haskey(c.rank_sizes, s) ||
        throw(ArgumentError("unknown rank pair ($r, $s)"))
    haskey(table, r) && haskey(table[r], s) ||
        throw(ArgumentError("no relations for ranks ($r, $s)"))
    return table[r][s]
end

"""Build the bipartite graph on two ranks. The source rank is numbered first."""
function PeriodicGraphs.PeriodicGraph(c::PeriodicComplex{D}, r::Int, s::Int, ::IncidenceMode) where D
    links = _relations(c, c.incidence, r, s)
    n = c.rank_sizes[r]
    graph = PeriodicGraph{D}(n + c.rank_sizes[s])
    for (i, relations) in links, rel in relations
        add_edge!(graph, directedge(PeriodicEdge(i, n + rel.dst.index, rel.dst.ofs)))
    end
    return graph
end

"""Project adjacency at rank r through rank s onto a periodic graph."""
function PeriodicGraphs.PeriodicGraph(c::PeriodicComplex{D}, r::Int, s::Int, ::AdjacencyMode) where D
    links = _relations(c, c.adjacency, r, s)
    graph = PeriodicGraph{D}(c.rank_sizes[r])
    for (i, relations) in links, rel in relations
        add_edge!(graph, directedge(PeriodicEdge(i, rel.dst.index, rel.dst.ofs)))
    end
    return graph
end

const GraphMode = Union{FullMode,SubdivMode}

"""
    PeriodicGraph(c, mode) -> (graph, node_map)

Number cells by rank then index. SubdivMode includes incidence only.
FullMode also connects adjacent cells. Both return the (rank, index) lookup.
"""
function PeriodicGraphs.PeriodicGraph(c::PeriodicComplex{D}, mode::GraphMode) where D
    nodes = Dict{Tuple{Int,Int},Int}()
    for r in sort!(collect(_ranks(c))), i in 1:c.rank_sizes[r]
        nodes[(r, i)] = length(nodes) + 1
    end
    graph = PeriodicGraph{D}(length(nodes))
    tables = mode isa FullMode ? (c.incidence, c.adjacency) : (c.incidence,)
    for table in tables, (r, targets) in table, sources in values(targets)
        for (i, links) in sources, link in links
            x = link.dst
            edge = PeriodicEdge(nodes[(r, i)], nodes[(x.rank, x.index)], x.ofs)
            add_edge!(graph, directedge(edge))
        end
    end
    return graph, nodes
end

function PeriodicGraphEmbeddings.PeriodicGraphEmbedding(p::PeriodicComplexEmbedding{D,T},
                                                        mode::GraphMode) where {D,T}
    graph, nodes = PeriodicGraph(p.complex, mode)
    points = Vector{SVector{D,T}}(undef, nv(graph))
    for ((r, i), node) in nodes
        points[node] = p.cell_coords[r][i]
    end
    return PeriodicGraphEmbedding{D,T}(graph, points, Cell(_cell_matrix(p.unit_cell)))
end

function PeriodicGraphEmbeddings.PeriodicGraphEmbedding(
    p::PeriodicComplexEmbedding{D,T}, r::Int, s::Int, mode::AdjacencyMode,
) where {D,T}
    graph = PeriodicGraph(p.complex, r, s, mode)
    return PeriodicGraphEmbedding{D,T}(graph, copy(p.cell_coords[r]), Cell(_cell_matrix(p.unit_cell)))
end

"""Canonical key of the graph at the specified vertex and edge ranks."""
canonical_key(c::PeriodicComplex; vertex_rank=1, edge_rank=2, minimize=true) =
    canonical_key(PeriodicGraph(c, vertex_rank, edge_rank, AdjacencyMode()); minimize)

_rank_pairs(table) = Set((r, s) for (r, targets) in table for s in keys(targets))

"""
    equiv_mapping(source, target; mode=FullMode())

Find a rank-preserving map between the graph projections of two complexes.
Cell features are ignored. Use SubdivMode to compare just the incidence graph.
"""
function equiv_mapping(a::PeriodicComplex{D}, b::PeriodicComplex{D}; mode::GraphMode=FullMode()) where D
    a.rank_sizes == b.rank_sizes || return nothing
    _rank_pairs(a.incidence) == _rank_pairs(b.incidence) || return nothing
    mode isa FullMode && _rank_pairs(a.adjacency) != _rank_pairs(b.adjacency) && return nothing
    g, nodes = PeriodicGraph(a, mode)
    h, _ = PeriodicGraph(b, mode)
    colors = Vector{Int}(undef, nv(g))
    for ((r, _), i) in nodes
        colors[i] = r
    end
    f = _mapping(g, h, colors)
    isnothing(f) && return nothing
    perms = Dict{Int,Vector{Int}}()
    shifts = Dict{Int,Vector{SVector{D,Int}}}()
    start = 0
    for r in sort!(collect(_ranks(a)))
        indices = start .+ (1:a.rank_sizes[r])
        perms[r] = f.vertex_permutation[indices] .- start
        shifts[r] = f.vertex_offsets[indices]
        start += a.rank_sizes[r]
    end
    return PeriodicComplexTransformation(perms, shifts, f.basis_change)
end

isequiv(a::PeriodicComplex, b::PeriodicComplex; mode=FullMode()) =
    !isnothing(equiv_mapping(a, b; mode))

function isequiv(a::PeriodicComplexEmbedding, b::PeriodicComplexEmbedding; mode=FullMode())
    f = equiv_mapping(a.complex, b.complex; mode)
    isnothing(f) && return false
    mapped = f(a)
    return mapped.unit_cell ≈ b.unit_cell && keys(mapped.cell_coords) == keys(b.cell_coords) &&
           all(xs ≈ b.cell_coords[r] for (r, xs) in mapped.cell_coords)
end
