# PeriodicTopology.jl

PeriodicTopology works with periodic graphs and ranked complexes. It finds
canonical representatives, reduces supercells, constructs optimal strong-ring
tilings, computes Delaney–Dress symbols and aligns embedded complexes along a
common skeleton.

## Start here

From the package directory, run the local test suite with Julia.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

The tests use small examples and a bundled Systre archive. They require no
crystal files, training datasets, private repositories or cluster jobs.

## Read graphs and export tilings

`read_cgd` reads CGD `PERIODIC_GRAPH` blocks and `read_arc` reads Systre
archives. Both return a `Dict{String,PeriodicGraph}` even for a single graph.
All four I/O functions accept either a file path or an open `IO` stream.

```julia
using PeriodicTopology

graphs = read_arc("RCSRnets.arc")
write_cgd("nets.cgd", graphs)
write_cgd("dia.cgd", graphs["dia"]; name="dia")
g = only(values(read_cgd("dia.cgd")))
write_3dt("dia_3dt.cgd", natural_tiling(g); name="dia")

tilings = Dict(id => natural_tiling(graphs[id]) for id in ("dia", "pcu", "qtz"))
write_3dt("nets_3dt.cgd", tilings)
```

Writers emit one block for a single object or one per dictionary key in
sorted name order. A single object defaults to `name="unnamed_1"`. The
readers assign `unnamed_1`, `unnamed_2`, etc. to anonymous entries and
reject duplicate names. Graphs may be 2D or 3D. CGD integer vertex labels
are renumbered from one in increasing order. Edge lists cannot encode
isolated vertices. `read_cgd` rejects `CRYSTAL` and `TILING` blocks.

For archive metadata, use `entry = read_arc(path; metadata=true)["pcu"]`.
The fields `graph`, `key`, `version`, `id`, `checksum`, `ref`, `desc` and
`attributes` retain the graph and archive data. Both modes verify any
supplied checksum using the original Systre key. `string(entry.graph)` can
differ from `entry.key` because Julia normalizes edge directions and order.

Open the `_3dt.cgd` output in WebGavrog. The writer emits explicit `TILE`
and `FACE` records in `P1` using a unit cubic cell. It follows each polygon
across cell boundaries using the stored incidence offsets. The default
equilibrium placement is for visualization and may be geometrically
degenerate. If WebGavrog would identify distinct vertices, the writer
raises an error. Use `write_3dt(path, tiling; positions=points)` to supply
one fractional coordinate triple per vertex in the tiling's indexing
and choice of cell representatives. For a reduced supercell, these are
the vertices of the primitive graph.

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

## Find an optimal tiling

Use `natural_tiling(g)` for one `PeriodicComplex{3}`. Use `tiling_search(g)`
for all optimal marked tilings, their exact scores and certificates. Both
run the [same search](docs/tilings.md). It maximizes the number of tiles
per primitive cell, then minimizes the mean and variance of the total
squared displacement error at the faces. If several tilings still tie,
it minimizes successive moments of that total from order 3 through
n+2, where n is the number of primitive vertex classes.

```julia
using PeriodicTopology

g = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
cube = natural_tiling(g)
@assert cube.rank_sizes == Dict(1=>1, 2=>3, 3=>3, 4=>1)

result = tiling_search(g)
@assert result.status == :unique
@assert result.score == (T=1, μ=0, ν=0)
@assert only(result.solutions).complex == cube
@assert verify_tiling(g, result)
```

The input must have a connected, simple three-periodic lift and a faithful
crystallographic automorphism group. The solver reduces supercells and
uses graph incidence and integer translations. It needs no coordinates
and makes no claim about a geometric realization. The output has ranks
1 through 4 for vertices, edges, faces and tiles. `result.graph` gives the
primitive skeleton and `result.supercell` expresses the input lattice in
primitive coordinates.

| `result.status` | Interpretation |
| --- | --- |
| `:unique` | One marked tiling attains the optimal score. |
| `:multiple` | Several marked tilings tie through order n+2. |
| `:infeasible` | A complete search ruled out all admissible tilings. |
| `:unresolved` | Pending work could change the answer. See `result.reason`. |
| `:unsupported` | The input violates the assumptions of the search. |

For `:unique` and `:multiple`, each entry of `result.solutions` contains
a `complex` and a `certificate`. Distinct tilings can share a set of faces
and still have different Delaney–Dress symbols. `natural_tiling` returns
the first winning complex in a deterministic order for fixed labels.
Relabeling can change which tied winner comes first. For other statuses
`natural_tiling` throws and `tiling_search` leaves `solutions` empty.

On a completed search, `result.statistics` gives the survivor counts
`n_primary`, `n_mean`, `n_variance` and `n_found`. If a higher moment
breaks a variance tie, `moment_order` gives the first order with one
survivor. Otherwise it is `nothing`. The score remains `(T, μ, ν)`.
The [algorithm notes](docs/tilings.md#reading-a-result) explain how to
interpret incomplete results and replay certificates.

### Limits and profiling

The default search has no cutoff. Both entry points accept the same limits.

- `max_length=B` considers rings up to length B. A completeness proof can
  still establish a global result within that bound.
- `torus_limit=N` allows N proof rounds per candidate two-skeleton. If
  an open proof could affect the optimum or its multiplicity, the search
  returns `:unresolved`.
- `monitor=TilingMonitor(timeout=30)` gives the search a cooperative
  deadline in seconds. A timeout yields `:unresolved` from `tiling_search`
  with `result.reason == :timeout` and `result.statistics.timeout_stage`.

Use a fresh monitor per graph. The clock starts at construction and includes
compilation, so warm up the search first for comparable measurements.

```julia
monitor = TilingMonitor(timeout=30)
result = tiling_search(g; monitor)
times = tiling_profile(monitor)
```

`times` holds exclusive seconds by stage, including any interrupted stage.
Passing the same monitor to `verify_tiling(g, result; monitor)` shares the
remaining budget. Expiry during verification raises `TilingTimeout`.
A long call between polling points can overrun the deadline. Use an
external watchdog for a hard limit. To time a search without a deadline,
use `TilingMonitor()`. Inspect `monitor.counts` for search counters or use
`TilingMonitor(trace=true)` to record decisions in `monitor.trace`.
See the [benchmarks](benchmark/README.md) for reproducible comparisons.

## Compute a Delaney–Dress symbol

```julia
using PeriodicTopology

g = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
c = natural_tiling(g)
symbol = dress_symbol(c)
@assert isvalid(symbol) && length(symbol) == 1
@assert symbol.s == [1 1 1 1]
@assert symbol.m == [4 3 4]
@assert dress_symbol(make_supercell(c, (2, 1, 1))) == symbol
```

Each row represents a chamber of the minimal symbol. The four columns of
`s` give one-based chamber indices in order of changing vertex, edge, face
and tile. The three columns of `m` give the orders for consecutive pairs
of changes. The cubic example has one chamber, with four edges per face,
three faces at a corner of a tile and four tiles around each edge.

`dress_symbol` uses only the downward incidences between consecutive ranks.
It pairs flags in the periodic complex, refines the partition of chambers
until their orders and neighboring classes agree, and numbers the quotient
by WebGavrog's canonical traversal. It needs no embedding or external
program. This makes direct comparison of both tables possible even when
the input tilings use different cell representatives or supercells.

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
