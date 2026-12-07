# Solver benchmark for the census

All numbers below are copied from `census/benchmarks/*.json` (written by
`census/bench_solvers.py`) and from the manifests in
`census/manifests/dfs-container-2026-12-07/`. Machine: 4-core cloud container,
Intel Xeon @ 2.10 GHz, Python 3.13, OR-Tools 9.15.6755, PySAT 1.9.dev26
(CaDiCaL 1.9.5). One core per solve.

## Methods

| name | what it is |
|---|---|
| `cpsat` | the paper's 0–1 model, CP-SAT, 1 worker (`dc_core.solve`, the census default until now) |
| `cpsat_enf` | same model with enforcement literals, presolve off, 1 worker |
| `sat` | same model as CNF (sequential-counter cardinality constraints guarded by $\neg x_{v,i}$), CaDiCaL via PySAT |
| `dfs` | `census/dcsolve.c` through ctypes, Python parsing included (this is what `run_census.py --solver dfs` does) |
| `dfs_stream` | `census/dcsolve.c` stand-alone, reading `surftri -a` lines directly |

`dcsolve.c` is a complete backtracking search: it branches on an uncoloured
vertex with the fewest admissible colours, closes a branch as soon as some
vertex has none, and introduces colours of equal defect in increasing order.

## Speed: 2000 random triangulations with 12 vertices (seed 1)

`census/benchmarks/bench_n12_sample2000_seed1.json`, µs per graph:

| defect vector | cpsat | cpsat_enf | sat | dfs | dfs_stream |
|---|---|---|---|---|---|
| (0,1,1,1) | 4257.9 | 1983.9 | 1002.5 | 18.5 | 5.2 |
| (0,0,1,2) | 3943.1 | 1922.2 | 663.8 | 18.2 | 7.6 |

All 2000 graphs were colourable for both vectors with every method, and every
colouring passed the check in the benchmark script.

## Agreement, including non-colourable instances

`census/benchmarks/crosscheck_n10_all.json`: all 2109 triangulations with 10
vertices, six vectors, all five methods. The statuses agree on every instance
and every colouring is valid (`disagreements = 0`, `invalid_colorings = 0`).
Non-colourable instances: 28 for (0,0,1,1), 28 for (0,0,0,2), 646 for
(0,0,0,1), 1222 for (1,1,1), none for (0,1,1,1) and (0,0,1,2).
`tests/test_dfs.py` repeats the comparison with CP-SAT for $n \le 9$ and seven
vectors on every CI run, and requires that the comparison includes more than 50
non-colourable instances.

Mutation check (run by hand, not in CI): seven single-line mutations of
`dcsolve.c` (off-by-one in either defect test, wrong colour in the neighbour
test, ignoring a dead vertex, wrong symmetry group, giving up after the first
colour, not undoing a count) were each compared against the unmutated solver on
the $n = 10$ census for (0,0,0,1), (1,1,1) and (0,0,1,1). All seven were caught
(invalid colourings, status differences or malformed output).

## Full pipeline

`run_census.py --solver dfs` followed by `verify_certificates.py`, three
vectors (0,1,1,1), (0,0,1,2), (0,0,0,3); manifests in
`census/manifests/dfs-container-2026-12-07/`:

| $n$ | graphs | parts | solver CPU time, all three vectors (s, sum over parts) | result |
|---|---|---|---|---|
| 12 | 605 496 | 1 | 49.65 | all colourable, all certificates verified |
| 13 | 8 778 329 | 4 | 761.89 | all colourable, all certificates verified |

So the pipeline needs about 29 µs per graph and vector at $n = 13$, most of it
Python parsing and certificate writing. CP-SAT needed about 4 ms. At that rate
$n = 14$ (117 839 254 graphs) needs roughly 3 CPU-hours for three vectors with
`--solver dfs`, against several hundred CPU-hours with CP-SAT. This is an
extrapolation, not a measurement. The independent verifier
(`verify_certificates.py`, pure Python) is now the slowest step: about 5
minutes per $n = 13$ part, so roughly 4–5 CPU-hours for $n = 14$, again
extrapolated.
