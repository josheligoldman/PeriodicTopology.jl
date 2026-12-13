const I2 = SA[1.0 0.0; 0.0 1.0]
const I3 = SA[1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]

# Shared fixtures

# Single edge between two vertex cells in 2D.
function make_single_edge_complex()
    c = PeriodicComplex{2}(2)
    add_cells!(c, 1, 2); add_cell!(c, 2)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0])
    add_incidence!(c, 2, 1, 1, 2, SA[1, 0])
    return c
end

# pcu net (primitive cubic): 1 vertex + 3 bond cells, 3 periodic edges.
function make_pcu_complex()
    c = PeriodicComplex{3}(Dict(1 => 1, 2 => 3))
    add_adjacency!(c, 1, 2, 1, SA[0,0,0], 1, SA[1,0,0], 1)
    add_adjacency!(c, 1, 2, 1, SA[0,0,0], 1, SA[0,1,0], 2)
    add_adjacency!(c, 1, 2, 1, SA[0,0,0], 1, SA[0,0,1], 3)
    add_incidence!(c, 2, 1, 1, 1, SA[0,0,0]); add_incidence!(c, 2, 1, 1, 1, SA[1,0,0])
    add_incidence!(c, 2, 2, 1, 1, SA[0,0,0]); add_incidence!(c, 2, 2, 1, 1, SA[0,1,0])
    add_incidence!(c, 2, 3, 1, 1, SA[0,0,0]); add_incidence!(c, 2, 3, 1, 1, SA[0,0,1])
    return c
end

# pcu as a raw PeriodicGraph{3}: 1 vertex with 3 periodic self-loops.
function make_pcu_graph()
    pg = PeriodicGraph{3}(1)
    add_edge!(pg, directedge(PeriodicEdge{3}(1, 1, SA[1, 0, 0])))
    add_edge!(pg, directedge(PeriodicEdge{3}(1, 1, SA[0, 1, 0])))
    add_edge!(pg, directedge(PeriodicEdge{3}(1, 1, SA[0, 0, 1])))
    return pg
end

# A small 2D complex covering all three layers (vertices/edges/faces).
function make_face_complex()
    c = PeriodicComplex{2}(3)
    add_cells!(c, 1, 1); add_cells!(c, 2, 2); add_cells!(c, 3, 1)
    add_incidence!(c, 2, 1, 1, 1, SA[0, 0]); add_incidence!(c, 2, 1, 1, 1, SA[1, 0])
    add_incidence!(c, 2, 2, 1, 1, SA[0, 0]); add_incidence!(c, 2, 2, 1, 1, SA[0, 1])
    add_incidence!(c, 3, 1, 2, 1, SA[0, 0]); add_incidence!(c, 3, 1, 2, 2, SA[0, 0])
    return c
end

# True when two PeriodicComplexEmbeddings agree field-wise (exact or ≈ on coords/geo).
function embedding_fields_match(a::PeriodicComplexEmbedding, b::PeriodicComplexEmbedding)
    a.complex == b.complex || return false
    keys(a.cell_coords) == keys(b.cell_coords) || return false
    all(a.cell_coords[r] ≈ b.cell_coords[r] for r in keys(a.cell_coords)) || return false
    a.unit_cell ≈ b.unit_cell || return false
    return true
end
