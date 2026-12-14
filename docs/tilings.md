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
F ≤ 3(E − V). A failing rotation only eliminates that rotation.

The equilibrium equations are equivariant under a normalizing automorphism.
Its linear part permutes the directed equilibrium steps. Images of three
independent steps determine it, and the code verifies every discrete edge
equation after enumerating the possible images. A nonidentity finite kernel
commuting with translations violates the input hypothesis.

The point operations propagate sectors during rotation search. An automorphism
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

### Rejecting partial rotations

Each forced sector connects two signed sides of faces and fixes their
relative translation. A union–find tracks these components and their
integer offsets, including sectors imposed by symmetry. A conflicting
offset in one component connects a side to its own nonzero translate.
That would force an infinite tile regardless of the remaining choices.
The search records each merge and undoes it when backtracking.

For fixed faces we need exactly C = V − E + F tiles. Let a, b and c count
components with one, two and at least three sides, respectively. Further
sectors can only merge components. At most c final tiles can contain one
of the large components. Every other tile needs at least two smaller
components and at least three sides. This bounds the final number of tiles
by

```text
c + min(floor((a + b) / 2), floor((a + 2b) / 3)).
```

When this bound drops below C the search can abandon the branch.

### Checking a complete rotation

Reconstruction independently checks spherical multigraph links, then solves
for integer potentials on the full face-side graph from scratch.
An accepted sphere uses each physical face once and every physical edge
twice in opposite directions. A connected circular link at each lifted
vertex rules out pinches. The tile corners must correspond bijectively to the
regions of the vertex links. Finally every symmetry must transport all face
sides of each tile to the same translated tile.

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
