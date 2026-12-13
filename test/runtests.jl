using Test
using Random
using LinearAlgebra
using StaticArrays
using Graphs
using PeriodicGraphs
using PeriodicGraphEmbeddings
using PeriodicTopology

include("fixtures.jl")

@testset "PeriodicTopology" begin
    include("transformations.jl")
    include("complexes.jl")
    include("embeddings.jl")
    include("projections.jl")
    include("supercells.jl")
    include("canonicalization.jl")
    include("alignment.jl")
end

@testset "Public dispatch" begin
    @test isempty(detect_ambiguities(PeriodicTopology; recursive=true))
end
