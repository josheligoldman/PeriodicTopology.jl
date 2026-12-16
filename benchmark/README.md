# Tiling search benchmarks

Run from the package root with the project instantiated.

```bash
julia --project=. benchmark/tilings.jl > results.tsv
julia --project=. benchmark/tilings.jl 1 benchmark/extended.tsv > extended-results.tsv
```

The first argument is the cooperative deadline in seconds per graph
(default 2). The second selects a headerless file of net names and graph
keys separated by a tab. Both fixtures are self-contained. See the
[source notes](../NOTICE.md#tiling-benchmarks) for provenance.

An optional third argument sets the number of repetitions (default 1).
Every run measures both one representative and all optimum boundaries.
The driver warms up on the cube, the cap and rotation fixtures and bcu,
then verifies every solution outside the deadline. It reports status,
timeout stage, (F, C), tie completeness, exclusive stage times, allocated
bytes and counters. Allocated bytes count cumulative allocations by the
search, distinct from peak resident memory.

Compare branch nodes with conflict shrink probes and complete orders.
A small node count can still hide substantial work proving that every
order violates a cap. A cooperative timeout records only work seen up
to interruption. These samples do not estimate full dataset throughput.

For a separate selection-only scaling check run

```bash
julia --project=. benchmark/stacks.jl 10 3
```

This times the selection of a single winner on prevalidated close-packed
stacks of periods 12, 24, 48 and 96. It excludes graph processing, full
mask certification and result replay. Each period p has 4p families and
should yield p+6 tiles.

## Blatov natural tilings

The [natural search](../docs/natural-tilings.md) has its own driver.
Use the same headerless name and key format. The optional third argument
limits the ring length. It changes the mathematical scope of the result.

```bash
julia --project=. benchmark/natural.jl 15 test/fixtures/natural.tsv > examples.tsv
julia --project=. benchmark/natural.jl 2 benchmark/nets.tsv > natural.tsv
julia --project=. benchmark/natural.jl 1 benchmark/extended.tsv > natural-extended.tsv
julia --project=. benchmark/natural.jl 1 benchmark/extended.tsv 10 > bounded.tsv
```

The driver warms up on pcu and verifies every nonempty result outside the
search deadline. Each row includes the outcome, stopping reason, stage,
scope, number of marked solutions, catalogue bound and size, support search
counters and exclusive stage timings in seconds. For the total cost of
building the ring catalogue, add `cutoff_s` (certification), `distances_s`
(lifted distance balls) and `rings_s` (setup, enumeration and sorting).
Missing measurements use `-`.
An unsupported symmetry is recorded as unresolved. A bounded run that
finishes all comparisons still reports `unresolved` with reason `ring_limit`.
Use only complete searches to count none, unique or multiple outcomes.

In a local trial using Julia 1.12.5 with `-O1 --heap-size-hint=1G`,
the two-second and one-second exact searches timed out on 18 of 18 and
55 of 60 inputs respectively. Of the 73 timeouts, 72 occurred during
catalogue construction, before the three timings were separated. These
short budgets are useful for identifying bottlenecks. They say little
about multiplicity or expected throughput on a cluster.

## Cap solver measurements

Two local repetitions with Julia 1.12.5 on Apple Silicon (arm64 Darwin),
after warmup. Times include timeouts. Peak allocation here is the largest
cumulative allocation for a single timed search in the two runs.

| Nets | Limit | Mode | Certified optima | Infeasible | Timeouts | Seconds per suite | Peak allocation |
| ---: | ---: | --- | --- | --- | --- | --- | ---: |
| 18 | 2 s | one | 15 / 15 | 2 / 2 | 1 / 1 | 3.12 / 3.20 | 4.00 GB |
| 18 | 2 s | all | 15 / 15 | 2 / 2 | 1 / 1 | 3.20 / 3.37 | 4.10 GB |
| 60 | 1 s | one | 52 / 53 | 4 / 4 | 4 / 3 | 10.46 / 9.91 | 2.59 GB |
| 60 | 1 s | all | 52 / 52 | 4 / 4 | 4 / 4 | 10.18 / 10.93 | 2.59 GB |

All shared completed scores agreed. The 18-net runs timed out on mp-2217352
in selection or conflict minimization. The 60-net runs had timeouts during
selection, conflict minimization or rotations. The two all-winner runs on
that fixture each yielded 96 boundaries for 52 nets, with ten nets having
more than one solution. These are short local runs, sensitive to machine
load. Python integration tests were running during part of the extended run.

The four selection-only stacks each took one node. The search pinned 2p
families, forced 2p−6 omissions and kept the remaining six optional families,
yielding 18, 30, 54 and 102 tiles respectively.

## Historical benchmarks before cap eligibility

All results below optimize a different objective (tile count followed by
total length) and return one order per mask. They are historical observations,
not performance baselines for the cap problem.

### Synchronized rotation solver

These local runs used Julia 1.12.5 and the two commands above. Every shared
completed result agreed in status and score. The driver verified each
successful certificate independently.

| Fixture | Limit per net | Solver | Global optima | Infeasible | Timed out |
| --- | --- | --- | ---: | ---: | ---: |
| 18 nets | 2 s | Backtracking (`0c9c18c`) | 12 | 2 | 4 |
| 18 nets | 2 s | Synchronized | 14 | 2 | 2 |
| 60 nets | 1 s | Backtracking (`0c9c18c`) | 43 | 3 | 14 |
| 60 nets | 1 s | Synchronized | 47 | 3 | 10 |

The new solver finished `mp-753252` and `mp-16056` within the two-second
limit. It also finished `sqc8318`, `mp-2232902`, `mp-1210822` and
`mp-1203517` on the extended set. All six had timed out in rotation
search. Some easy cases take longer because constructing and projecting
skeletons has a fixed cost. These are single-run observations on the
fixtures, sensitive to machine load, compilation and the time limit.

### Earlier pruning benchmarks

The reference set contains six graphs each from RCSR, EPINET and the
Materials Project. The following runs used Julia 1.12.5 with Graphs 1.14.0
and two seconds per graph. The earlier commits contain the same driver
so each change can be measured separately.

| Search | Global optima | Infeasible | Timed out |
| --- | ---: | ---: | ---: |
| Original with counters (`2e932dd`) | 7 | 0 | 11 |
| Translation and tile-count checks (`61ae0cd`) | 12 | 1 | 5 |
| With vertex-link checks | 12 | 2 | 4 |

The original search without counters (`b122fec`) gave the same outcomes
and scores as the first row. Among graphs solved by both versions,
`mp-3204760` went from 2,407,673 rotation states to 4,839, `tst` from
200,539 to 136 and `sqc7395` from 15,305 to 21. The search ruled out
`sqc7889` and `mp-889388`. The latter needed no rotation states.

At 30 seconds, `wfa` reached a verified optimum in about seven seconds.
`mp-2217352` timed out in face selection and `mp-753252` and `mp-16056`
in rotation search.

The separate 60-graph fixture has five graphs per source and input edge
range (5–14, 15–29, 30–49 and 50–69). At one second per graph, the
original search returned 22 optima, one infeasible result and 37 timeouts.
Two runs with pruning returned 40 and 42 optima, three infeasible results
each, and 17 and 15 timeouts. All shared completed results agreed in
status and score. These short deadlines are sensitive to compilation and
machine load. The sample does not estimate the full dataset's timeout rate.
