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

The driver warms up on the cubic net, times each search and independently
checks each returned certificate outside the deadline. It reports status,
the interrupted stage, score (F, C, L), exclusive stage times and search
counters. The current solver counts a rotation state for each fixed-face
problem and each synchronization orbit removed from the queue.
`complete_rotations` counts returned planar witnesses, at most one per
face selection. Earlier solvers counted recursive calls, so their state
counts are not directly comparable. Timeouts record work up to the deadline.

## Synchronized rotation solver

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

## Earlier pruning benchmarks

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
