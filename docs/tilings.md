# Optimal strong-ring tilings

The construction follows *Exact Topological Construction of Optimal Strong-Ring
Tilings*. The package computes the primitive cell and the full point quotient
under the crystallographic assumptions in the specification. All certificates
refer to that primitive presentation.

## Finite search in the infinite graph

A signed edge number is an index into `collect(edges(result.graph))`, negated
for reverse traversal. A word starts at translation zero. A backwards step
uses the positive edge's source in the next cell as its anchor. Rotation,
translation and reversal define one boundary class. Revisiting a vertex
orbit at a new translation is allowed.

The search eliminates any polygon with a shortcut, since the shortcut splits
it into shorter cycles. For the remaining isometric polygons, the module
test keeps the translations. Contracting all translates of the quotient
spanning tree preserves finite cycles injectively because the contracted
edges form a forest. We reduce chains over the binary Laurent polynomial
ring on three variables. Buchberger completion includes critical pairs with
the inverse relations. A complete length batch is classified before inserting
any of its generators.

### A sharper stopping certificate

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
cycles, so this test eventually succeeds. This replaces the general metric
bound in the appendix and can stop much earlier.

## Reconstruction and optimality

The objective is lexicographic in (F, −L) because C = V − E + F for every
feasible quotient. A tile must have at least three faces. Two disks making a
sphere would have the same boundary, which is prohibited. Thus 3C ≤ 2F and
F ≤ 3(E − V). Every valid rotation of a fixed set has the same score.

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

### Filtering vertex links

Every edge needs at least two incident face occurrences. At each vertex,
the outgoing signed edges are the vertices of its link and the face corners
are its edges. A spherical link must be connected. Each tile meets the
vertex in a simple cycle of germs, so consecutive neighbors of any germ
are connected around a region even after that germ is removed. Thus a
link with a cut vertex cannot work. Removing optional corners cannot
repair either failure while keeping all germs.

Once all faces are fixed we also require a planar link. This check must
wait because deleting optional corners can restore planarity. Only the
graph tests collapse parallel corners, after checking coverage. Rotations
and verification use the full multigraph, including both germs of each
quotient loop.

### Synchronized link rotations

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

#### Local updates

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

#### Final orders and cost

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

### Checking a complete rotation

Reconstruction independently checks spherical multigraph links, then solves
for integer potentials on the full face-side graph from scratch.
An accepted sphere uses each physical face once and every physical edge
twice in opposite directions. A connected circular link at each lifted
vertex rules out pinches. The tile corners must correspond bijectively to the
regions of the vertex links. Finally every symmetry must transport all face
sides of each tile to the same translated tile.

### Why one witness suffices

This step relies on the single-witness argument for the current tiling
definition. If a valid tiling exists, the marked fundamental group of its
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

Thus a conclusive failure rejects that face set. A bounded torus test that
runs out of proof rounds still leaves an open decision. Different witnesses
can have different incidences. For example the two optimal rotations of
`rht-x` both give 11 tiles, but their largest tiles have 24 and 12 faces.
The argument permits disconnected intersections of closed cells and does
not address any additional rotation-dependent objective.

## The marked three-torus

The quotient has already passed the closed, connected, orientable manifold
checks. The voltage marking maps its fundamental group onto the translation
lattice. The quotient is a three-torus exactly when this map is injective.
This uses the classification for fundamental group ℤ³ and residual finiteness
of compact three-manifold groups, as described in
[Aschenbrenner, Friedl and Wilton, *3-Manifold Groups*](https://arxiv.org/pdf/1205.0202).

The presentation contracts the same tree and uses the selected face words
as relations. Three-cells cannot change the fundamental group. Two finite
steps are interleaved until one gives a witness.

1. Extend a partial Cayley graph and enforce each face relator at successive
   vertices. A positive proof identifies the endpoints of every voltage-kernel
   relator with the root. Every identification follows from a relation or
   determinism. In the limit the group acts on the completed graph, so any
   trivial word returns to the root after finitely many steps.
2. Enumerate finite permutation actions. An action satisfying the face
   relations where any kernel relator survives proves noninjectivity.
   Residual finiteness guarantees such an action if the kernel is nontrivial.

This tests the group itself. First homology alone cannot certify the torus.

## Reading a result

- `enumeration` contains the tested length bound, a completeness flag,
  strong boundary words and the decisions for isometric candidates.
  `orbits` indexes the resulting strong-ring list.
- `certificate.faces.words` lists the selected oriented polygons. Its
  `occurrences` table stores the face, step, signed edge and physical edge
  anchor. `successor[r]` gives the next occurrence in the edge rotation.
- `lift.tiles` lists the signed face sides per tile. `lift.location[side]`
  gives the tile index and face translation relative to that tile.
  `links` holds the link regions and `spheres` the lifted boundary counts
  and corners. These fields are all under `certificate`.
- `actions` and `tile_maps` follow the order of `result.symmetries`. They
  retain the edge, face, occurrence and translated tile images.
- `torus` records the presentation and the rounds for deterministic proof
  replay. `verify_tiling(g, result)` rebuilds the witness from its boundary
  words, successor permutation and torus proof. It verifies feasibility and
  the returned score. To check the optimality claim, repeat the search.
