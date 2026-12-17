# Strong-ring tilings

`tiling_search(g)` finds every optimal marked tiling of a connected
three-periodic net with a faithful crystallographic action. Its faces are
globally strong rings in complete symmetry families. For each primitive
cell, compare the following quantities in order.

1. Maximize the number of tiles T.
2. Minimize the expected total squared window displacement error μ.
3. Minimize the variance ν of the same total.
4. While several candidates remain, minimize the next moment of the total,
   starting at order 3 and stopping at n+2 for n primitive vertex classes.

Keep every distinct marked tiling tied through the final order. Each tile
must be an embedded ball with spherical boundary. Each face has two sides,
and the marked quotient must be a three-torus. Closed cells may intersect
in a disconnected subcomplex. These are topological conditions. The score
needs no geometric placement and total rim length has no role in ranking.

The solver sorts the winners by their
[marked boundary keys](#enumerate-the-marked-realizations).
For one result, `natural_tiling(g)` returns the first winning complex.
See the [usage examples](../README.md#find-an-optimal-tiling) for limits,
profiling and status codes.

## Primitive graph and signed symmetries

Reduce the input to the intrinsic primitive cell. All certificates refer
to that presentation.

The equilibrium equations are equivariant under a normalizing automorphism.
Its linear part permutes the directed equilibrium steps. Images of three
independent steps determine it, and the code verifies every discrete edge
equation after enumerating the possible images. A nonidentity finite kernel
commuting with translations violates the input hypothesis.

The optimizer computes the point action on all candidate faces once and
restricts it to the selected incidence occurrences. An automorphism
of a marked three-torus has degree det(A) for its induced matrix A on the
lattice. Reversing the oriented edge also reverses its order. Together these
signs determine how the symmetry must transport each sector.

## Finite search in the infinite graph

A signed edge number is an index into `collect(edges(result.graph))`, negated
for reverse traversal. A word starts at translation zero. A backwards step
uses the positive edge's source in the next cell as its anchor. Rotation,
translation and reversal define one boundary class. Revisiting a vertex
orbit at a new translation is allowed.

A ring is strong if no binary sum of strictly shorter cycles in the
infinite lift gives its boundary. The search eliminates any polygon with
a shortcut, since the shortcut splits it into shorter cycles. For the
remaining isometric polygons, the module test keeps the translations.
Contracting all translates of the quotient spanning tree preserves finite
cycles injectively because the contracted edges form a forest. Reduce
chains over the binary Laurent polynomial ring on three variables.
Buchberger completion includes critical pairs with the inverse relations.
Classify each length batch before inserting any of its generators.

### Certifying catalogue completeness

In the contracted graph choose three words whose voltages are a basis of the
translation lattice. There are finitely many relators expressing each chord
as a product of powers of these words, together with the three pairwise
commutators. Imposing these relations gives exactly the free abelian group of
rank three. The three words commute and generate, and their voltages rule out
any further relations among them.

Thus any closed lifted walk is a product of conjugates of these relators
and their inverses. On binary chains each conjugating path cancels with its
reverse, leaving a translate of a relator chain. Once the ring module contains
all these chains, it contains every finite cycle. No longer ring can be
strong. Conversely, each finite relator walk splits into finitely many simple
cycles, so this test eventually succeeds.

## Select face families

A support selects whole ring families. Its weight F is the number of
selected face translation classes, so each family contributes its full
cardinality. For n primitive vertices and e edges, Euler gives
T = n − e + F. Every strict deletion from a feasible support loses tiles.
A tile needs at least three faces because two disks forming a sphere
would have the same boundary. Thus 3T ≤ 2F. Setting q = e − n + 1 gives
the feasible bounds q ≤ F ≤ 3(q − 1).

### Necessary conditions

Every edge needs at least two incident face occurrences. At each vertex,
the outgoing signed edges are the vertices of its link and the face corners
are its edges. A spherical link must be connected. Each tile meets the
vertex in a simple cycle of germs, so consecutive neighbors of any germ
are connected around a region even after that germ is removed. Thus a
link with a cut vertex cannot work. Removing optional corners cannot
repair either failure while keeping all germs.

A further test uses one binary column per face. Augment the quotient edge
parities by the xy, xz and yz areas along the voltage paths. Their rank
must reach at least q. The edge part has rank e − n − 2 for a marked
torus, and the two-cycles supply the three independent coordinate areas.
Deleting further faces cannot fix a rank deficiency.

### Learning and hitting conflicts

The search starts with the whole catalogue and deletes families. Failures
of coverage, connectivity, biconnectivity or rank exclude all subsets.
Planarity and compatible rotations work in the opposite direction.
Deleting a corner can restore a planar link. To detect a conflict, test

```text
P = L ∧ (¬B ∨ R)
L = all link components are planar
B = every edge is covered at least twice and every link is connected without a cut vertex
R = synchronized spherical orders exist
```

P is hereditary. Planarity restricts to subsets, and a subset satisfying B
can inherit the synchronized orders of a superset satisfying P, since B
persists under additions. Thus if P fails, delete each family whose
removal preserves failure. The resulting inclusion-minimal conflict must
lose at least one member in every valid tiling. The search appends this
conflict to a shared ordered list.

An omission hits a conflict when it removes a member of that conflict.
At each split, take the earliest unhit conflict j. Try omitting each member
in turn. Each older omission must still be the sole hit of some conflict
before j. Descendants may append conflicts while a sibling is waiting.
That sibling uses the original prefix to justify its omissions, then scans
the extended list. For disjoint unhit conflicts, sum the lightest
deletion cost in each to bound the remaining loss from below. Prune by
weight only when a branch cannot even tie the best face count.

When a support satisfies B and P, reconstruct the shells from one order
and check the marked three-torus. A valid support dominates all its proper
subsets by tile count. A conclusive failure excludes its subsets by the
[insertion argument](#the-insertion-argument-for-supersets). An unfinished
group proof keeps its weight as a pending bound. Retain one verified
witness on each support attaining the highest feasible tile count.

With m learned conflicts and k distinct participating families, the number
of deletion sets visited is bounded by the smaller of 2^k and the sum of
the numbers of minimal hitting sets of all m+1 prefixes. This accounts
for support traversal alone. Shrink probes, rotation decisions, group
tests and enumerating all winning orders have separate costs.

## Synchronized link rotations

The graph tests for planarity and connectivity collapse parallel corners.
The rotations and their verification use the full multigraph, including
both germs of each quotient loop.

The solver seeks one planar embedding of each vertex link. The two germs
of an edge have opposite orders on the same occurrence IDs. Point operations
act on the orders with sign det(A). Exchanging the germs commutes with the
point action, so the synchronization group has at most 96 elements. The
solver expresses each member's dart labels and orientation in the root's
coordinates. All members must then agree, and the signed stabilizer must
preserve their common order.

Each biconnected multigraph is decomposed into SPQR skeletons. A polygon
(S) introduces no choice. A bond (P) has one arbitrary order read in
opposite directions at its poles. A rigid (R) has two orientations, found
from a [left-right embedding](https://www.uni-konstanz.de/algo/publications/b-lrpt-sub.pdf)
and its reverse. A three-edge bond also has just two orientations.
Projecting the skeletons onto a vertex gives a PC-tree on its darts.
Every C node refers to a shared flip and every P node to a shared bond.
These references preserve correlations between different vertex orders.

### Local updates

The implementation maintains the **projections** of the dynamic SPQR
decomposition. This specializes the [node expansion approach of Fink and
Rutter](https://www.cgt-journal.org/index.php/cgt/article/download/44/34/363)
to full dart bijections. It only needs to preserve the embedding choices.
There is no physical whole-link SPQR tree to rebuild after an insertion.

1. Queue a synchronization orbit as soon as any member's tree is more
   restrictive than a single P star. A free star watches its bond. A fixed
   star needs only an orientation equation once all members are fixed.
2. Intersect a nontrivial tree with its stabilizer images. To intersect
   two trees, glue equally labeled leaves, turning every C node into a
   wheel. A common order lets the two trees embed in complementary disks.
   Conversely, the two connected sides of this graph have opposite orders
   around their cut. Projecting the mixed skeletons onto the cut gives
   precisely the intersection, which is closed under reversal.
3. Impose this invariant tree on each member in turn. The same two-disk
   construction gives the joint embedding choices of the old and new
   internal nodes. Keep the first side's orders and reverse the second
   side's orders. At a wheel, the hub's rigid flip records the permanent
   constraint on the spokes. Relate old flips by signed equalities. For
   an old bond, store its new projection as the definition of its order.
   This substitutes the new tree at its opposite pole and wakes any
   affected orbit. Unrelated projections are untouched.
4. Each stabilizer permutation extends to the internal nodes of the
   normalized tree. Mapping parents from corresponding leaves inward gives
   the branch bijections. Schedule the new internal orbits, retaining the
   inherited signs. Degree-two orders are unique and need no variable.

The substitution is exact because the old link's remaining choices interact
with the replaced vertex only through shared skeleton variables. The local
disk construction describes every realization of those variables at this
vertex. Old flips may occur many times, but they need only parity equations.
An unrestricted bond occurs at most once in each of two projections. In the
glued graph two unrestricted nodes on the same tree side cannot be poles
of a new bond. Removing both leaves the opposite side connected, and at
most one intervening path on their own tree side can give a second bridge.
A wheel rim has only one external attachment and cannot be a free pole.
Consequently a substitution can travel only to the remaining pole. We
splice deferred definitions into the tree when its orbit is processed.

### Final orders and cost

At queue exhaustion solve the flip equations by traversal. The remaining
free stars give signed full-order relations between bonds. In each connected
class, transport labels to a root and close its signed permutation group.
A circle symmetry is determined by its sign and the image of a single
label. A collision in one of these 2d slots rejects the class. A positive
generator must have cycles of equal length equal to the positive subgroup
size. Interleave those cycles, matching the reflection phases against the
two possible positional reflections when needed. Finally replay the stored
bond definitions in reverse creation order to recover the original rotations.

The design target is O(MΔ) combinatorial work for fixed faces of total
length M and maximum edge multiplicity Δ. A degree-d refinement uses
linear-size graphs, linear SPQR passes and a bounded stabilizer. For a
normalized tree the internal weights degree minus two sum to d−2. Each
retained P weight is at most d−3, so the potential Σ(degree−2)² over
unrestricted vertices drops by at least d−2. This pays for all local
updates, including eventual replay and the single remaining use of each
deferred definition. The total final incidence size is O(M). With g
relations on d labels, signed closure costs O((g+1)d²), which sums to
O(MΔ). Storing the expansion history also fits O(MΔ) space. This analysis
excludes symmetry discovery, face subset selection, reconstruction and
marked-torus recognition. The latter stages can still dominate a search.

The implementation is tested against a static solver that physically
expands the graph and recomputes all skeletons, exhaustive circular orders
on small examples, and the previous backtracking solver. These comparisons
provide regression coverage for the projection update argument.

## Verify the structure of a support

For a complete order, reconstruction checks spherical multigraph links,
then solves for the integer translation of every signed face side in each
connected shell. A nonzero residual around a cycle would identify the
shell with a translate, so the shell would be infinite.

Each region of a vertex link gives a cycle of abstract polygon corners.
Each edge sector pairs two traversals in opposite directions. Check that
distinct abstract vertices, edges and disks in each shell stay distinct
in the lift. Two translates of the same vertex are allowed, but identifying
two corners at the same lifted vertex would pinch the shell. A connected
oriented shell must have Euler characteristic two. Finally every symmetry
must transport all sides of each tile to the same translated tile.

### The marked three-torus

The quotient has already passed the closed, connected, orientable manifold
checks. The voltage marking maps its fundamental group onto the translation
lattice. The quotient is a three-torus exactly when this map is injective.
This uses the classification for fundamental group ℤ³ and residual finiteness
of compact three-manifold groups, as described in
[Aschenbrenner, Friedl and Wilton, *3-Manifold Groups*](https://arxiv.org/pdf/1205.0202).

The presentation contracts the same tree and uses the selected face words
as relations. Three-cells cannot change the fundamental group. First check
the integral abelianization. The face exponent vectors together with
three words lifting a lattice basis must span the full integer chord
lattice. Integral column operations detect torsion that a binary rank
test could miss. After this filter, interleave two proof searches.

1. Extend a partial Cayley graph and enforce each face relator at successive
   vertices. A positive proof identifies the endpoints of every voltage-kernel
   relator with the root. Every identification follows from a relation or
   determinism. In the limit the group acts on the completed graph, so any
   trivial word returns to the root after finitely many steps.
2. Enumerate finite permutation actions. An action satisfying the face
   relations where any kernel relator survives proves noninjectivity.
   Residual finiteness guarantees such an action if the kernel is nontrivial.

This tests the group itself. First homology alone cannot certify the torus.

### Why one witness suffices for ordinary validity

If a valid tiling exists, the marked fundamental group of its
two-skeleton is ℤ³. Any compatible spherical rotation then gives a
three-thickening with this same group, hence a three-torus with open balls
removed. In the marked cover, the finite boundary spheres generate the
second homology of the two-skeleton over the binary field.

At a lifted vertex, mapping each finite two-cycle to its link corners is
independent of rotation. If t distinct boundary spheres visit the vertex,
the rank of this map is t−1. Indeed, sum the region boundaries for each
sphere. On the spherical link the only relation among all region boundaries
is their total sum. A valid tiling has one sphere visit per region. Both
the rank and the Euler count of regions are fixed, so this holds for every
compatible rotation. Biconnectivity makes each region boundary simple.
Together these conditions exclude repeated attachments in a lifted tile.

This argument concerns a fixed two-skeleton. A conclusive reconstruction
failure excludes it. Exhausting a proof budget leaves an open decision.
Different compatible orders can have different tile boundaries and scores.

### The insertion argument for supersets

Suppose A is valid and U contains A and has compatible spherical orders.
Restrict the orders to A. Its connected links remain spherical. By the
fixed-set argument these orders realize A. Inserting one additional disk
follows prescribed sectors around a simple lifted rim. Each new link arc lies
inside one existing region, so consecutive sectors belong to the same lifted
tile. The rim lies on that tile sphere. Push the disk into the ball to split
it into two balls. The remaining arcs prescribe noncrossing subdivisions.
Repeat in each parent and its translates. Each finite parent has finitely
many candidate rims. The final orders determine side gluings and restore all
symmetries, regardless of insertion sequence. The marking survives.

Consequently a conclusive ordinary failure of a compatible U closes all its
subsets under these assumptions. A finite permutation obstruction also
survives deletion of face relators.

## Enumerate the marked realizations

For each support with maximum tile count, replay all signed choices
modulo simultaneous reversal. Different orders of the same rings can
give different neighbors across a face.

Synchronization retains signed flip components and live bond components.
Each projection intersection glues opposite orders along a labeled cut.
Restricting a joint embedding to either side recovers its input order, and
gluing any matching pair realizes that common order. Refinement records
each eliminated bond as a projection on newer variables. Reading these
definitions in reverse ID order recovers the original sectors. Shared
choices occur only once. A flip component has two root signs and a bond
component is determined by its root cycle and the signed transport maps.

The iterator tries each free successor at the root, propagating the signed
generators until closed. Reject inconsistent assignments and proper
subcycles. The first active component fixes simultaneous reversal.
Reversing other independent components remains a real choice. Recover
each component that affects an original order by collapsing its incident
subtrees. Tests compare whole successor sets to direct sector enumeration.

Give every face its global catalogue index. For each lifted tile, sort
the pairs of face index and translation, then subtract the first translation
from every entry. Sorting the normalized boundaries gives the marked key
of a realization, preserving multiplicities. Compare only keys expressed
on a common labeling of the net. For a fixed labeling, full symmetry
makes the key independent of the choice of graph automorphism.

## Exact resistance scores

Pin one primitive vertex and assign one scalar to each other vertex, plus
three free lattice increments. A lifted vertex (i,z) has feature vector
φ(i,z) = (êᵢ,z), where the pinned vertex has êᵢ = 0. Each undirected
edge (i,j,s) contributes one row φ(j,s) − φ(i,0) to B, including loops.
Factor L = BᵀB once per graph by rational LDLᵀ.

For a face f use one load h per translation class. Average the features
of its distinct lifted vertices and subtract half the sum of the two
incident tile averages. For each side, if the tile representative contains
f+t, shift its centroid by −t before subtracting. This applies even when
both sides name the same tile class.

Draw a single centered Gaussian vector X of covariance L⁻¹ for all faces.
The displacement error at face f is hᵀX. Summing its square over the
faces gives a total whose mean μ and variance ν are

```text
μ = sum over faces of hᵀL⁻¹h
A = sum over faces of (L⁻¹h) hᵀ
ν = 2 tr(A²) = 2 sum over i,j of A[i,j] A[j,i]
```

Use exact arbitrary-precision rationals. Compute μ for each distinct
maximum-tile realization and ν only for the global minimum-mean finalists,
including a sole winner for reporting. A need not be symmetric. Squaring its
entries independently gives the wrong variance. The implementation streams
the loads into one p × p matrix per realization, p = n + 2. Dense arithmetic
costs O(p³) for the factorization and O(Fp²) per realization, excluding bit
growth. Keep A only for the current variance minimizers.

### Resolve variance ties

If there is one variance winner, return it immediately. Otherwise reuse
each surviving A, including realizations with the same face set. Write
H for the matrix with one row hᵀ per physical face of the primitive cell.
The total error D = ‖HX‖² has cumulants

```text
κᵣ(D) = 2^(r−1) (r−1)! tr(Aʳ),     A = L⁻¹HᵀH.
```

When all lower moments agree, comparing the rth moments amounts to
minimizing tr(Aʳ). Compute the signed coefficients of det(tI − A)
once per remaining realization by exact Hessenberg reduction and expansion
of the leading principal determinants. This costs O(p³) field operations per
candidate. At the first difference, Newton's identities give
Δtr(Aʳ) = −r Δcᵣ for the coefficient of t^(p−r). Keep the largest cᵣ
at each order from 3 through p, stopping when only one candidate remains.

Equal coefficients through p imply equal spectra and identical error
distributions. The marked boundary keys still determine equivalence.
Distinct keys with the same spectrum all survive. The `:moments` stage
uses the same deadline as the rest of the search.

## Reading a result

Each winner in `result.solutions` has a `complex` and a `certificate`.
The result stores common data once.

- `result.graph` is the primitive graph. `result.symmetries` contains
  the symmetry action on it.
- `result.enumeration` contains the tested length bound, a completeness
  flag, strong boundary words and the decisions for isometric candidates.
  `result.orbits` groups the strong words by symmetry.

For each winner, the following fields belong to its certificate.

- `ids` indexes the global catalogue. `faces.words` lists the selected
  oriented polygons. The `faces.occurrences` table stores the face, step,
  signed edge and physical edge anchor. `successor[r]` gives the next
  occurrence in the edge rotation.
- `lift.tiles` lists the signed face sides per tile. `lift.location[side]`
  gives the tile index and face translation relative to that tile.
  `links` holds the link regions and `spheres` the lifted boundary counts
  and corners.
- `actions` and `tile_maps` follow the order of `result.symmetries`. They
  retain the edge, face, occurrence and translated tile images.
- `torus` contains the positive Cayley proof of the marking.

`verify_tiling(g, result)` independently rebuilds the catalogue, replays
the rotation and gluing data, checks the marking proof, recomputes the scores
and checks that the returned keys are distinct. Exhaustion of alternatives
is established by the search.

The fields of `result.statistics` count candidates at each stage.

| Field | Candidates counted |
| --- | --- |
| `n_supports` | Sets of faces attaining the maximum tile count |
| `n_primary` | Distinct marked tilings on those face sets |
| `n_mean` | Maximum-tile tilings attaining the minimum mean |
| `n_variance` | Minimum-mean tilings attaining the minimum variance |
| `n_found` | Final optima after any higher-moment comparisons |

`result.score` gives the shared (T, μ, ν) tuple. When variance ties, the
winning vector (c₃, …, cₚ) is in `result.statistics.moment_coefficients`.
Otherwise the field is `nothing`. The field `moment_order` gives the first
higher order that leaves a single winner, or `nothing` if no such comparison
was needed or a tie remains. Incomplete searches leave both fields unset.

Only completed counts are definitive. On a cooperative timeout,
`result.status` is `:unresolved` and `result.statistics.timeout_stage`
records the interrupted stage. Where available, `result.upper_bound`
bounds the global tile count and `result.incumbent` holds a verified
structural witness. Its mean or variance may still be missing.
A competitive pending group proof also prevents a uniqueness claim, even
when it can only tie the tile count. A finite length bound that stops before
the catalogue certificate gives `:unresolved` with scope `:bounded`.
An input outside the net assumptions gives `:unsupported`.

When available, `result.statistics.selection` records the total number
of families `n`, the number of distinct families in learned conflicts
`k`, their maximum conflict size `h` and the number of learned conflicts
`m`. These describe the conflicts encountered during optimization.
Finding the optimum does not require enumerating all possible conflicts.
