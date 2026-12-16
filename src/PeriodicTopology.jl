"""Periodic graphs, cap and natural tilings, and embedded complexes."""
module PeriodicTopology

using Graphs: nv, ne, vertices, edges, neighbors, degree, add_edge!, has_edge
using LinearAlgebra: I, Diagonal, det
using MD5: md5
using PeriodicGraphEmbeddings: PeriodicGraphEmbedding, Cell
using PeriodicGraphEquilibriumPlacement: equilibrium
using PeriodicGraphs: PeriodicGraph, PeriodicEdge, directedge, dimensionality,
                      coordination_sequence, make_supercell
using StaticArrays
import PeriodicGraphs
import PeriodicGraphEmbeddings

export PeriodicGraph, PeriodicGraphEmbedding, make_supercell
export PeriodicGraphTransformation, PeriodicGraphTransformation2D, PeriodicGraphTransformation3D
export canonicalize, canonical_key, primitive_cell, equiv_mapping, isequiv
export AbstractPeriodicComplex, PeriodicComplex, PeriodicComplex2D, PeriodicComplex3D
export PeriodicCell, PeriodicIncidenceRelation, PeriodicAdjacencyRelation
export PeriodicComplexEmbedding, PeriodicComplexEmbedding2D, PeriodicComplexEmbedding3D
export PeriodicComplexTransformation
export AbstractPeriodicGraphMode, IncidenceMode, AdjacencyMode, SubdivMode, FullMode
export add_rank!, has_cell, add_cells!, add_cell!, add_incidence!, add_di_incidence!
export add_adjacency!, add_di_adjacency!, add_degree_features!, compose_incidence!
export reindex_ranks, shift_ranks, subcomplex, translate_cells, permute_rank, change_basis
export align_complexes, merge_complexes
export natural_tiling, tiling_search, verify_tiling, TilingResult
export natural_tilings, NaturalTilingResult
export TilingMonitor, TilingTimeout, tiling_profile
export DressSymbol, dress_symbol
export read_cgd, read_arc, write_cgd, write_3dt

include("graphs/transformations.jl")
include("graphs/lattices.jl")
include("graphs/minimization.jl")
include("graphs/candidates.jl")
include("graphs/canonicalization.jl")
include("graphs/equivalence.jl")

include("complexes/types.jl")
include("complexes/incidence.jl")
include("complexes/adjacency.jl")
include("complexes/transformations.jl")
include("complexes/embeddings.jl")
include("complexes/supercells.jl")
include("complexes/graphs.jl")
include("complexes/alignment.jl")
include("complexes/merge.jl")

include("tilings/monitor.jl")
include("tilings/voltage.jl")
include("tilings/symmetry.jl")
include("tilings/rings.jl")
include("tilings/faces.jl")
include("tilings/planar.jl")
include("tilings/spqr.jl")
include("tilings/pctrees.jl")
include("tilings/bonds.jl")
include("tilings/projections.jl")
include("tilings/refinements.jl")
include("tilings/rotations.jl")
include("tilings/links.jl")
include("tilings/tiles.jl")
include("tilings/torus.jl")
include("tilings/coarsening.jl")
include("tilings/caps.jl")
include("tilings/conflicts.jl")
include("tilings/search.jl")
include("tilings/verify.jl")

include("tilings/natural/catalogue.jl")
include("tilings/natural/requirements.jl")
include("tilings/natural/supports.jl")
include("tilings/natural/realizations.jl")
include("tilings/natural/placements.jl")
include("tilings/natural/subdivisions.jl")
include("tilings/natural/history.jl")
include("tilings/natural/search.jl")
include("tilings/natural/verify.jl")

include("tiling_incidence.jl")
include("symbols/types.jl")
include("symbols/validation.jl")
include("symbols/chambers.jl")
include("symbols/minimization.jl")
include("symbols/canonicalization.jl")

include("io/cgd.jl")
include("io/archive.jl")
include("io/tiling.jl")

end
