using Test
using Random
using LinearAlgebra
using StaticArrays
using Graphs
using PeriodicGraphs
using PeriodicGraphEmbeddings
using PeriodicTopology

include("fixtures.jl")
include("rotation_reference.jl")
include("static_rotations.jl")

@testset "PeriodicTopology" begin
    include("transformations.jl")
    include("complexes.jl")
    include("embeddings.jl")
    include("projections.jl")
    include("supercells.jl")
    include("canonicalization.jl")
    include("alignment.jl")
    include("tiling_symmetry.jl")
    include("tiling_rings.jl")
    include("tiling_torus.jl")
    include("planar.jl")
    include("spqr.jl")
    include("pctrees.jl")
    include("bonds.jl")
    include("rotation_solver.jl")
    include("tiling_links.jl")
    include("tiling_pruning.jl")
    include("complete_orders.jl")
    include("caps.jl")
    include("cap_oracle.jl")
    include("selection.jl")
    include("tilings.jl")
    include("natural_catalogue.jl")
    include("natural_requirements.jl")
    include("natural_supports.jl")
    include("natural_cuts.jl")
    include("natural_oracle.jl")
    include("natural.jl")
    include("symbols.jl")
    include("dress_reference.jl")
    include("io/cgd.jl")
    include("io/archive.jl")
    include("io/tiling.jl")
end

@testset "Public dispatch" begin
    @test isempty(detect_ambiguities(PeriodicTopology; recursive=true))
end
