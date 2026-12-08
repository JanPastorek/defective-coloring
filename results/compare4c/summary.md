# 4-connected toroidal triangulations: generator comparison (PERUN, 7 Dec 2026)

All counts are for n = 16 unless stated. Every pipeline ran over all res/mod parts.

| pipeline | parts | output | 4-connected (sepfilter) | CPU (generator) | wall |
|---|---|---|---|---|---|
| `surftri -m4` + `fourconn/sepfilter` | 2048 | 528,138,249 min-degree-4 | 482,638,809 | 774 s | ~2 min on 128 cores (with filter) |
| `surftri_4c` (pruning plugin) + `sepfilter` | 2048 | 482,638,809 | 482,638,809 | 11,246 s | (same job) |
| `split4 16 count R/128` | 128 | 482,638,809 | — | 8,366 s | 105.6 s on 128 cores (part max 105.4 s, median 65.1 s, part 0 46.7 s) |
| `surftri_m4c -m4 -u 16 1 R/128` | 128 | 482,638,809 | — | 686 s | 6.7 s on 128 cores (part max 6.4 s) |

`sepfilter` (independent of plugin_4conn.c and plugin_m4sep.c) tests every
triangle for being separating and, for the rest, every vertex set of size <= 3
for being a cut. It found no graph with a 3-cut but no separating triangle, and
no min-degree < 4 graph from `-m4`.

**Completeness check for split4 at n = 17** (`surftri_m4c -m4 -a 17 1 R/512 |
tools/check_reducible`, 512 parts, 62 s wall on 128 cores):
graphs = 3,699,372,970 (= the `surftri_4c` count), reducible_in_class =
3,699,372,970, irreducible = 0, stuck = 0. `surftri -m4` produced 463,112,506
further min-degree-4 triangulations at n = 17 that have a separating triangle.

Jobs: 202660 (n = 12 smoke test), 202661, 202664, 202665.
Scripts: `slurm/compare4c.sh`, `slurm/bench_split4.sh`, `slurm/check_reducible.sh`.
