# PeriodicTopology.jl

PeriodicTopology works with periodic graphs and ranked complexes. It finds
canonical representatives, reduces supercells, and aligns an embedded
complex with an extension of its vertex and edge skeleton.

## Start here

From the package directory, run the local test suite with Julia.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

The tests use small in-memory examples. They require no crystal files, training
datasets, private repositories or cluster jobs.

## Which graph operation do I need?

| Question | Operation |
| --- | --- |
| What is the graph's identity across different supercells? | `canonical_key(g)` |
| Which primitive graph and lattice describe this cell? | `primitive_cell(g)` |
| How do I map my exact input to a canonical labeling? | `canonicalize(g)` |
| How do I relabel one cell to match another? | `equiv_mapping(g, h)` |

```julia
using PeriodicTopology

g = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
h = make_supercell(g, [2, 1, 1])

@assert canonical_key(g) == canonical_key(h)
@assert isnothing(equiv_mapping(g, h))

reduced, S = primitive_cell(h)
f = equiv_mapping(g, reduced)
@assert f(g) == reduced

canonical, t = canonicalize(h)
@assert t(h) == canonical
@assert inv(t)(canonical) == h
```

The canonicalizer accepts one connected, full-dimensional periodic graph in
one, two or three dimensions. It works with integer edge offsets and rational
equilibrium positions. For coincident sites it searches the unresolved
permutations, which can be expensive in large degenerate graphs.

A transformation first shifts representatives, then permutes vertices, then
changes lattice coordinates. Offsets use input indices. The permutation lists
the input index at each output position. The basis maps input offsets into
output coordinates. A reduction can change vertex count, so its matrix
instead expresses the **input cell vectors in primitive coordinates**.

## Build a periodic complex

Rank labels are integers. Here rank 1 holds a single square-lattice vertex
and rank 2 holds two edges. Each edge touches two images of the vertex.

```julia
using PeriodicTopology, StaticArrays

c = PeriodicComplex{2}(Dict(1 => 1, 2 => 2))
for (i, offset) in enumerate((SA[1,0], SA[0,1]))
    add_incidence!(c, 2, i, 1, 1, SA[0,0])
    add_incidence!(c, 2, i, 1, 1, offset)
end
add_adjacency!(c, 1, 2)
net = PeriodicGraph(c, 1, 2, AdjacencyMode())
@assert canonical_key(net) == canonical_key(c)

points = Dict(1 => [SA[0.0,0.0]], 2 => [SA[0.5,0.0], SA[0.0,0.5]])
p = PeriodicComplexEmbedding(c, points)
large = make_supercell(p, SA[2 1; 0 2])
@assert large.complex.rank_sizes == Dict(1 => 4, 2 => 8)
```

Build relations before embedding. Geometry follows the order of the stored
relations and uses Cartesian displacements. If you edit a complex directly,
rebuild its embedding to refresh that geometry. A basis change acts on both
fractional and Cartesian vectors, following the original transformation
library. Supercell expansion preserves the physical geometry.

For comparison, `SubdivMode()` represents all cells as vertices and incidences
as edges. `FullMode()` adds adjacency edges. Equivalence compares these graph
projections with rank labels. It ignores features and does not distinguish
multiple adjacency paths that project to the same edge. For embeddings,
`isequiv` checks the geometry of one canonical mapping. Symmetric graphs may
admit other mappings with different geometric effects.

## Attach higher ranks

Call `align_complexes(lower, upper)` with an embedding and a complex that
share two consecutive ranks. The highest two ranks of the lower object and
the lowest two of the upper object represent vertices and edges. The labels
may differ. The function reduces both skeletons, computes the intersection
of their lattices, expands both inputs, and aligns the actual incidences.

`merge_complexes(lower, upper)` also attaches the higher ranks, using the
mean position of each cell's incident children in their specified periodic
images. See [the cubic example](test/alignment.jl) for a complete construction.

## Origins

The graph algorithm follows Lionel Zoubritzky's CrystalNets.jl and Josh
Goldman's transformation work. The library combines code and tests from
PeriodicGraphTransformations.jl, PeriodicComplexes.jl and the alignment and
merge routines of CrystalTilingComplexes.jl. See [source notes](NOTICE.md)
for the source revisions and MIT notices.
