# Optimal cap tilings

Work in the intrinsic primitive cell of a connected simple three-periodic lift
with faithful crystallographic action. Faces are globally strong lifted cycles
selected in whole symmetry families. Each tile must be an embedded ball with
spherical boundary, with two sides per disk and marked three-torus quotient.
Closed cells may intersect in a disconnected subcomplex. All certificates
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

Maximize F, the number of selected face translation classes, subject to
cap eligibility. A family contributes its full cardinality. Euler gives
C = V − E + F for the tile count of every valid quotient. A tile must have at least three faces. Two disks making a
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

### Why one witness suffices for ordinary validity

This step concerns ordinary validity before applying the cap rule. If a valid tiling exists, the marked fundamental group of its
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
Different compatible orders can have different caps and tile incidences.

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
survives deletion of face relators. A failed cap test has neither implication.

### All compatible orders

Synchronization retains signed flip components and live bond components.
Each projection intersection glues opposite orders along a labeled cut.
Restricting a joint embedding to either side recovers its input order, and
gluing any matching pair realizes that common order. Refinement records
each eliminated bond as a projection on newer variables. Reading these
definitions in reverse ID order recovers the original sectors. Shared
choices occur only once. A flip component has two root signs and a bond
component is determined by its root cycle and the signed transport maps.

The iterator tries each free successor at the root, propagating the signed
generators until closed. Only inconsistent assignments, proper subcycles,
and partial orders forcing an already observed removable cap can be discarded.
The first active component fixes simultaneous reversal. Reversing other
independent components remains a real choice. Each component that affects
an original order can be recovered by collapsing its incident subtrees.
Tests compare whole successor sets to direct sector enumeration.

### Removing families and testing caps

Delete entire families by skipping their occurrences in the existing cyclic
orders, preserving the net. On the quotient dual multigraph the deleted
edges must form a forest, including no loops or parallel cycles. Euler
requires exactly one fewer tile per removed disk. Within each tree lift
all tiles from one root, crossing from a side at offset p to its mate at q
by shift p−q. Every shared vertex must belong to each disk on the path
between the tiles. Count the union of translated tile vertices and compare
with the sum of tile vertex counts minus deleted rim lengths. Each present
vertex contributes its number of restricted forest components to the latter,
so equality detects exactly the forbidden contacts.

Tree gluing along disks gives balls. The path condition prevents further
vertex identifications, and chordlessness excludes additional shared edges
or surviving internal faces. For a single family, transitivity of the edges
and existence of a leaf force a star or pair. Scan one representative star
for extra center or sibling contacts, batching expensive intersections by
tile pair and relative shift. Verification uses the general forest check.

At every corner of one signed side, sum the regular angles of its tile's
other incident faces. A cap requires strict inequality below 180° everywhere
on that side. A two-dart region always passes. For three darts, the other
two polygons must be (3,3), (3,4) or (3,5) up to exchange. Longer regions fail.
This gives a single scan of 2M darts. A cap is forbidden exactly when its
family can be removed. Verification independently sums exact angles.

### Validity intervals and reusable exclusions

For valid A contained in valid U, any realization of U restricts to a valid
A. In the lift a removed disk d has rim bounding a finite binary A-chain b.
The cycle d+b bounds finitely many U-tiles. Among removed disks only d
crosses this finite cut. A dual quotient cycle through d would lift to a
cycle or a doubly infinite path crossing the cut once, both impossible.
For each vertex outside d, the corners of b there form an even link
subgraph. Adding whole A-tile boundaries from its region decomposition
removes the vertex from b. All U-tiles through that vertex now have the
same cut color, giving the path condition. Both tests pass to subforests.

Thus a failed inherited deletion excludes its subsets. Removability depends
only on the selected mask, while cap sides depend on the order. All protected
families are mandatory below this parent. Only a successful *joint* deletion
certifies that the protected set alone is valid.

A cap surviving a legal merge was capped before the merge. For the strength
argument, group consecutive rim edges by neighboring polygon on the coarse
cap. At a change the two neighbors share a spoke and one is triangular,
the other at most pentagonal. A triangular run has one edge by chordlessness.
A deleted disk touching the rim must follow a rim edge because the graph
survives and a coarse corner has at most three edges. A maximal shared
segment of m edges spans b ≤ m complete runs between spokes. Adding their
polygons modulo two replaces the segment and spokes by a walk of length
at most 2 ceil(b/2) ≤ m+1, since nontriangular runs cannot be consecutive.
A deleted disk of length six or more would thus be generated by shorter
cycles. At a fine three-edge corner the triangle must persist by
chordlessness and any new neighbor has length at most five. Two-edge
corners already pass. This proves persistence in the refinement direction.

A valid mask with no eligible order now excludes all supersets. Restrict
any larger valid realization to that mask. An offending family is removable
upstairs by the interval argument and its cap persists. A single bad order
is insufficient. Forced corner regions or a tetrahedron with a certified
connected exterior can sometimes resolve the question without exhausting
the iterator. Forced tetrahedron omissions are scoped to the certified
interval. Partial sector clauses apply only to one mask.

### Conflict search and cost

Each node requires I and allows U. Check coverage, connected links without
articulation, and Euler bounds. Binary edge parity columns augmented by
the xy, xz, yz areas along the voltage paths must have rank at least
E−V+1. The edge part has rank E−V−2 for a marked torus and two-cycles
supply the three independent coordinate areas. A failed rank test excludes
subsets but does not certify a rotation conflict.

For shrinking, test P = L ∧ (¬B ∨ R), where L tests component-wise
planarity, B checks coverage and biconnectivity, and R is synchronized
spherical feasibility. P is hereditary since planarity restricts and B
persists under additions. Incomplete planar masks pass P. Minimize either
a failure of P or a valid all-order cap failure by probing each member,
including required ones. A failed inherited deletion cannot hide a valid
subset. A passing order excludes every contained valid cap conflict.

For a minimal conflict D, branch on the first omitted member of D minus I.
Require every preceding member. Empty optional support closes a branch
and singleton support forces an omission. Pack disjoint optional supports
and subtract the cheapest deletion in each from F(U). Defer equal bounds
until the common score search finishes. Enumerate tied orders only on
winning masks. Keys record unsigned global face IDs and relative translations
on each tile, preserving multiplicity. Compare different input labelings
only after transporting them to common labels.

With k families appearing in either kind of minimal conflict, maximum width
h ≥ 2, the selection tree has O*(βₕᵏ) nodes, where the sum of βₕ to powers
−1 through −h is one. This excludes up to r shrink probes per conflict,
possibly exponential order traversal, marked group recognition and output.
Unit conflicts only propagate. The O(MΔ) synchronization target above covers
a first order. It gives no bound on the number of alternatives.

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
- Direct certificates include a positive Cayley proof in `torus`.
  Inherited certificates reference a directly verified `ancestor` and a
  `removed` family mask. Replay checks the ancestor, forest and restricted
  order before checking the submitted eligible order. `capped` records
  whether either side of each local disk is capped.
- `verify_tiling(g, result)` checks all solutions and rejects duplicate
  boundary keys. It checks eligibility and scores independently. Global
  optimality and completeness of ties still require search.
