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
The driver warms up on pcu, bcu and three exact scoring fixtures. It
verifies every reported solution outside the deadline. Each row gives the
status, reason, interrupted stage if any, and the exact winning tile count,
mean and variance. It also includes exclusive stage times, allocated bytes
and search counters. Allocated bytes are cumulative over the search.

The five counts distinguish maximum-tile face sets (`n_supports`) from
distinct marked tilings remaining after maximizing the tile count
(`n_primary`), minimizing the mean (`n_mean`), minimizing the variance
(`n_variance`) and applying any higher moments (`n_found`).
`moment_order` records the first higher order that breaks a variance tie.
`moments_s` measures the additional work.
Incomplete searches have dashes in the count columns. Timings and
counters on a timeout include only the work up to interruption.

For a separate selection-only scaling check run

```bash
julia --project=. benchmark/stacks.jl 10 3
```

This times primary support selection on close-packed stacks with periods
12, 24, 48 and 96. Each period p has 4p families of triangular faces. The
entire support should be feasible with 3p tiles. The measurement includes
finding a compatible order, reconstruction and marking certification.
Catalogue construction and independent replay take place outside the
timer. The driver stops before enumerating further orders and ranking
them by their exact scores.
