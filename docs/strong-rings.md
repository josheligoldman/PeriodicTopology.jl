# Strong-ring tilings

`tiling_search(g)` finds every optimal marked tiling of a connected
three-periodic net with a faithful crystallographic action. Its faces are
globally strong rings in complete symmetry families. For each primitive
cell, compare the following quantities in order.

1. Maximize the number of tiles T.
2. Minimize the expected total squared window displacement error μ.
3. Minimize the variance ν of the same total.

Exact equality retains every distinct answer. Total rim length has no role
in selection or ranking. This search imposes no cap, waist or geometric
embedding constraint. The older [cap search](tilings.md) is available
separately through `cap_tiling_search`.

## Support search

Reduce the input to its intrinsic primitive cell before computing the
full signed action. Find isometric lifted rings in increasing length batches
and test binary dependence on translates of strictly shorter cycles.
Generation stops when the binary module contains all the gain-kernel
relators. See the [common catalogue construction](tilings.md#finite-search-in-the-infinite-graph).

A support selects whole ring families. A family costs its number of face
translation classes. For n vertices, e edges and F faces, Euler gives
T = n − e + F. Every strict deletion from a feasible support loses tiles.
Use q = e − n + 1 and the feasible bounds q ≤ F ≤ 3(q − 1).

Start with the full catalogue. Keep an ordered, append-only list of conflicts.
A conflict is an inclusion-minimal failure of link planarity or, once the
covered biconnected link conditions hold, of signed rotation compatibility.
Shrink only with this hereditary predicate. Failed edge coverage, disconnected
links, cut vertices and deficient augmented rank can close a deletion
subtree but cannot certify a conflict.

At each split, take the earliest unhit conflict j. Try omitting each member
in turn. Each older omission must still be the sole hit of some conflict
before j. Descendants may append conflicts while a sibling is waiting.
That sibling uses the original prefix to justify its omissions, then scans
the extended list. Pack disjoint missed conflicts for a lower bound on the
remaining cost. Prune only when a branch cannot even tie the best face count.

For a compatible support, reconstruct shells from one synchronized order.
Check abstract corners and edges before testing injectivity in the lift.
Check integral abelianization and prove that edge gains identify the
fundamental group of the quotient with the marked translation lattice.
The [extension argument](tilings.md) makes a conclusive ordinary failure
hereditary under deletion once compatible orders exist. A pending proof
keeps its weight bound. Keep one witness on every maximum-weight support.

With m learned conflicts, k distinct participating families and maximum
width h, the number of deletion sets visited is bounded by the smaller of
2^k and the sum of the numbers of minimal hitting sets of all m+1 prefixes.
This accounts for support traversal alone. Shrink probes, rotation decisions,
group tests and enumerating all winning orders have separate costs.

## Realizations and exact scores

Replay all signed choices on each winning support, modulo simultaneous
reversal. Different rotations can produce different tiles even on exactly
the same rings. Normalize each entire lifted tile boundary by one translation
and compare sorted multisets of boundaries on global face IDs. Use a single
ranking across all supports.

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

For a shared Gaussian field of covariance L⁻¹ the total squared error has

```text
μ = sum over faces of hᵀL⁻¹h
A = sum over faces of (L⁻¹h) hᵀ
ν = 2 tr(A²) = 2 sum over i,j of A[i,j] A[j,i]
```

Use exact arbitrary-precision rationals. Compute μ for each distinct
maximum-tile realization and ν only for the global minimum-mean finalists,
including a sole winner for reporting. A need not be symmetric. Squaring its
entries independently gives the wrong variance. The implementation streams
the loads with O(p²) matrix storage, p = n + 2. Dense arithmetic costs
O(p³) for the factorization and O(Fp²) per realization, excluding bit growth.

## Results and proof scope

`result.solutions` contains a complex and certificate per winning key.
`verify_tiling(g, result)` independently rebuilds the catalogue, replays
the rotation and gluing data, checks the marking proof, recomputes the scores
and checks that the returned keys are distinct. Exhaustion of alternatives
is established by the search.

`result.statistics` includes the number of winning supports, distinct
maximum-tile realizations, minimum-mean finalists and final optima as
`n_supports`, `n_primary`, `n_mean` and `n_found`. Only completed counts
are definitive. A cooperative timeout returns `:unresolved` with the stage,
a tile-count upper bound when available and any verified incumbent.
A competitive pending group proof also prevents a uniqueness claim, even
when it can only tie the tile count. A finite length bound that stops before
the catalogue certificate gives `:unresolved` with scope `:bounded`.
An input outside the net assumptions gives `:unsupported`.
