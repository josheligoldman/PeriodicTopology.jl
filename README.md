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

## Find all optimal strong-ring tilings

```julia
using PeriodicTopology

g = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
result = tiling_search(g)
@assert result.status == :unique
@assert result.score == (T=1, μ=0, ν=0)
@assert verify_tiling(g, result)
cube = only(result.solutions).complex
```

[Strong-ring search](docs/strong-rings.md) maximizes the primitive tile count
and then minimizes the mean and variance of a shared scalar displacement
error, in that order. It returns all marked optima with exact rational scores.
Check for `:unique`, `:multiple`, `:infeasible`, `:unresolved` or `:unsupported`
before using a result. For a deadline pass `monitor=TilingMonitor(timeout=30)`.

The previous cap-specific `tiling_search` and `TilingResult` are now
`cap_tiling_search` and `CapTilingResult`. The `natural_tiling` convenience
function still uses the cap rule.

## Construct an optimal cap tiling

```julia
using PeriodicTopology

g = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
c = natural_tiling(g)
@assert c.rank_sizes == Dict(1=>1, 2=>3, 3=>3, 4=>1)
@assert PeriodicGraph(c, 1, 2, AdjacencyMode()) == g

result = cap_tiling_search(g)
@assert result.status == :global_optimum
@assert result.score == (F=3, C=1)
@assert result.ties_complete && length(result.solutions) == 1
@assert verify_tiling(g, result)
```

`natural_tiling(g)` returns one **cap tiling**. It maximizes tile count among
fully symmetric strong-ring tilings whose removable families have no capped
face on either side. A family is removable if skipping it in the current
cyclic orders still gives a valid tiling. A side is capped if, at every rim
vertex, the other polygons of that tile have total regular angle strictly
below 180°. Protected families may have caps.

`cap_tiling_search(g)` enumerates all inequivalent optimal boundaries by default.
Each entry of `result.solutions` has a `complex` and a `certificate`.
`result.complex` and `result.certificate` refer to the first entry. For one
representative use `cap_tiling_search(g; all_optima=false)`. Both modes choose
the same first winner for fixed labels. Relabeling can change which tied
winner comes first. Distinct orders can produce different Dress symbols.

The input must have a connected, simple three-periodic lift and a faithful
crystallographic automorphism group, with the supplied lattice acting by
translations. The algorithm uses integer translations and graph incidence.
It makes no claim about a spatial realization. A supercell is reduced first.
The result has vertex, edge, face and tile ranks 1 through 4 in the primitive
presentation. `result.graph` gives that skeleton and `result.supercell` gives
the input lattice in primitive coordinates.

Use `cap_tiling_search` for the certificate, bounds, or a search that might have
no solution. Both entry points accept the same optional limits.

- `max_length=B` considers faces of length at most B. Strongness still holds
  in the infinite lift. The search can certify global completeness before B.
- `torus_limit=N` allows N proof rounds per candidate two-skeleton. Reaching
  the limit leaves the decision open. Neither limit bounds wall time.
- The default search has no cutoff. Ring enumeration, Gröbner completion,
  face selection and group recognition can be expensive on large nets.
  For each fixed set of faces, a native Julia solver synchronizes planar
  vertex links and explores further orders as needed for eligibility or ties.

For a cooperative wall-time deadline and exclusive stage timings, use a
fresh monitor per graph. The deadline starts at construction and includes
compilation, so warm up the search first for comparable measurements.

```julia
monitor = TilingMonitor(timeout=30)
try
    result = cap_tiling_search(g; monitor)
    if result.status == :global_optimum
        @assert verify_tiling(g, result; monitor)
    end
catch err
    err isa TilingTimeout || rethrow()
    @info "Deadline reached" stage=err.stage
end
times = tiling_profile(monitor)
```

Timeouts unwind the search at polling points and leave the worker usable.
Calls into external routines can overrun the budget before control returns.
Use an external watchdog for a hard limit. Omitting the timeout collects
timings without a deadline. Omitting the monitor disables instrumentation.
Inspect `monitor.counts` for node, conflict, order and rejection counts.
Use `TilingMonitor(trace=true)` to record the search decisions in `monitor.trace`. To [benchmark the search](benchmark/README.md) on 18 fixed nets
and verify the returned witnesses, run the following from the package root.

```bash
julia --project=. benchmark/tilings.jl > results.tsv
```

| `result.status` | Interpretation |
| --- | --- |
| `:global_optimum` | Complete ring universe and certified optimal score |
| `:bounded_optimum` | Optimal within the declared length bound |
| `:feasible_incumbent` | Verified solution with a potentially better unresolved score |
| `:infeasible` | No solution in `result.scope` (`:global` or `:bounded`) |
| `:unresolved` | No certified solution yet and at least one open decision |

`result.complex` and `result.score` are present for certified solutions.
`result.upper_bound` bounds the face count F and corresponding tile
count C in scope. An open bound equal to the best score leaves the score
certified but `ties_complete=false`. A larger bound leaves optimality open.
`natural_tiling` throws unless the requested search certifies an optimum. See [the algorithm notes](docs/tilings.md) for
the proof strategy and how to read the certificate.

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
