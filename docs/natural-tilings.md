# Ordinary natural tilings

`natural_tilings(g)` implements the graph-only version of rules (a)–(d)
from [Blatov, Delgado-Friedrichs, O’Keeffe and Proserpio (2007)](https://doi.org/10.1107/S0108767307038287).
It uses the primitive marking and input assumptions of [the cap solver](tilings.md).
The crossing test uses boundary partitions. No spatial drawing or knotting
information is supplied. The simultaneous priority rule and the history
check below define the convention for interacting cuts. Rule (e), the
exception for modified natural tilings, is disabled.

## API and evidence

```julia
using PeriodicTopology
g = PeriodicGraph("3 1 1 0 0 1 1 1 0 1 0 1 1 1 0 0")
result = natural_tilings(g)
@assert result.status == :unique && result.complete
@assert verify_tiling(g, result)
cube = only(result.solutions).complex
@assert cube.rank_sizes[4] == 1
```

| Field | Meaning |
| --- | --- |
| `status` | `:none`, `:unique`, `:multiple`, or `:unresolved` |
| `complete`, `completeness` | Global certainty and individual stages completed |
| `scope` | `:global` for the exact request, `:bounded` for an explicit ring limit |
| `reason` | Outcome or stopping reason, including `:no_basic_support`, `:no_proper_order`, `:local_strength`, `:naturalness`, `:ring_limit`, `:pending_group` and `:timeout` |
| `graph`, `supercell`, `symmetries` | Primitive net, input cell relation and full action |
| `enumeration`, `orbits` | Catalogue, cutoff evidence and lists of face indices for each family |
| `solutions` | One complex and certificate per distinct marked answer |
| `disagreements` | Rejected terminal candidates with a losing placement, rival, lengths and four intersection witnesses |

A certificate retains the selected catalogue IDs, lifted face words, actions,
edge successors, translated tile sides, a proof on a generating root and
placement comparisons for every contained root. The comparison key translates
each **whole tile boundary** by a single lattice vector. Identical faces on
different tile boundaries can therefore give distinct results. There is no
additional quotient by abstract isomorphism, or preference for a tile count.
A Delaney–Dress symbol can be computed on each returned complex separately.

`verify_tiling(g, result)` replays each reported solution within the recorded
scope. It rebuilds the catalogue and the marked cells, verifies the generating
root's torus proof, and recovers the list of contained minimal supports by
an independent dual-forest deletion check. It compares every history entry
and reruns terminal comparisons. It returns false for empty results. Only
the search can certify that no other solution exists.

## Budgets and profiling

```julia
monitor = TilingMonitor(timeout=30, trace=true)
result = natural_tilings(g; monitor)
@show result.status result.reason result.statistics tiling_profile(monitor)
```

Use a fresh monitor per net. First compilation counts toward a deadline, so
warm up on a small example first. The natural search turns a cooperative
timeout into an unresolved result. `statistics.timeout_stage` identifies the
interrupted stage. Unsupported input graphs still raise an exception.
`torus_limit` bounds proof rounds per group test. An open proof suspends
the global conclusion and the subsequent history-dependent stages.

Stage timings are exclusive. Sum `:cutoff` (certifying the ring length
bound), `:distances` (growing the lifted distance balls) and `:rings`
(antipodal enumeration, setup and sorting) for the full catalogue time.
A length-limited run skips `:cutoff`. A timeout retains the time spent
in the interrupted stage.

For a quick diagnostic, `natural_tilings(g; max_length=10)` skips the cutoff
certificate and searches that catalogue. Its solutions are provisional and
its status is always `:unresolved`. A longer ring can introduce a new root
or change which cuts survive. An empty bounded result cannot prove absence.

On a completed selection, `statistics.selection` records catalogue size
`n`, distinct participating families `k`, maximum learned width `h`,
requirement count `m`, raw and learned width histograms, visited nodes,
private-witness rejections, decisions and pending supports. The result also
records order and group calls, proper and locally strong realizations per
root, local omission statistics per marked parent, candidates, terminal
candidates and final outputs. Local widths describe omissions of cuts and
are independent of the support widths.

## Algorithm

1. **Catalogue.** Enumerate all isometric lifted cycles, including globally
   weak rings. In tree gauge, compute the rational dual unit ball from
   closed quotient walks through length V. Independent tight triples and
   their integer residues bound the distance slack K. For tree diameter D
   and parity ε, the four-arc certificate bounds lengths by
   `8 floor(K + 3D + ε(1+D)/2) + 7`, rounded down to that parity. Grow
   lifted distance balls by layers and advance both antipodes of each ring.
   For odd lengths check the extra antipodal relation at every step.
2. **Minimal supports.** Start empty. Learn a global requirement from
   a missing link incidence, component cut, articulation cut, deficient
   augmented binary rank or a compatible order with invalid shells. Shrink
   only by proving that the enlarged complement has no basic subset.
   Traverse the first missed requirement of an append-only list. Each
   earlier selection must retain a private witness within the frozen prefix.
   Nonplanarity, covered order incompatibility and a negative full-rank
   marking proof close extensions. A pending test never closes them.
3. **Two kinds of order.** Face sets always consist of full symmetry
   families. A single translation-periodic witness suffices at the support
   stage. Check integral abelianization and the marked group before accepting
   a root. On each root enumerate every full-symmetry order up to simultaneous
   reversal. Retain a realization only if the largest face length occurs at
   least twice on each tile, counting physical incidences.
4. **Placements.** Align each missing ring with each possible lifted carrier.
   Its boundary cycle cuts the carrier sphere into two patches. A placement
   orbit must work by itself, including all its copies. Two splits cross
   when all four patch intersections are nonempty. Compare all eligible
   rivals simultaneously. The longer loses, and a tie eliminates both.
   Different carriers of one rim are mutually exclusive.
5. **Subdivision.** Build a chamber tree from nested or disjoint patches.
   Insert interface occurrences along the chamber path through each old
   sector. Test the full face-length multiset in each chamber. If all
   survivors cannot coexist, run a fresh prefix traversal over omissions,
   learning jointly illegal sets. Emit only maximal legal families.
6. **Terminal and history checks.** Recompute survivors on the candidate
   using the whole catalogue. Reject if any remain. Restrict its own orders
   to every contained minimal support and trace inserted disks back to
   their parent carrier, keeping relative translations. Reject if any of
   those placements loses there. Different roots can generate the same
   marked answer and all contained roots must agree.

## Reproducible checks

`test/natural_oracle.jl` compares the search with exhaustive small supports,
direct cyclic orders and all actual coarsenings. `test/natural_requirements.jl`
checks all 28,224 pairs of four-variable antichains and 2,500 seeded cases.

Lowercase keys in `test/fixtures/natural.tsv` come from the
[RCSR Systre archive](http://rcsr.net/downloads/RCSRnets-2019-06-01.arc).
The graph drawn in Fig. 7(b), with two square side panels and a hexagonal
end, is tested as `fsg`. The archive's `fsh` has three vertices and seven
edges per primitive cell. A uniform eight-face tile would imply
`3T = E − V = 4`, impossible for an integral number of tile classes.
Both keys are tested separately.

Uppercase [UOZ](https://www.iza-structure.org/IZA-SC/framework.php?ID=246)
and [USI](https://www.iza-structure.org/IZA-SC/framework.php?ID=247) are
graph keys derived from the idealized CIFs in the IZA Structure Commission
Database of Zeolite Structures (Ch. Baerlocher and L. B. McCusker). Each O
bridges two Si atoms within 1.9 Å. Each Si has four neighbors after contraction.
The uppercase UOZ and RCSR `uoz` are distinct graphs. The USI regression
tests the 12-ring competition and inclusion of the published signature
in a bounded catalogue. It makes no uniqueness claim.
