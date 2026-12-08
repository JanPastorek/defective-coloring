# PERUN sweep 1 (job 202592, 2026-12-07)

The sweep ran on 7 nodes × 32 cores for 90 min per configuration, using `configs.txt` at commit bc98e82.
216 of the 218 configurations finished. `sample_n36_k5_4c` and `sample_n40_k5_4c` hit the walltime and wrote no summary.
No `FATAL` line appeared, so `flipsearch` and `dc_solve` never disagreed.

Total row of the merged `summary.md` (`merge_runs.py`, all configurations):

| graphs evaluated | (0,1,1,1) not colourable | $\chi\ge5$ | contain $K_7$ | vertex $|M|$=0/1/2/3/none | edge $|M|$=0/1/2/3/none | undecided |
|---|---|---|---|---|---|---|
| 4,731,596,958 | 0 | 2,979,670,675 | 2,805,039 | 1679713142/2978434666/17/0/0 | 1679713142/2614771877/363662699/1236099/0 | 597 |

* **(0,1,1,1)**: no instance is non-colourable. On 28 distinct graphs ($n = 32$–$40$, all from the $K_5$-biased chains) both C solvers hit the $2\cdot10^8$-node limit. CP-SAT and SAT (`check_undecided_A.py`) show all 28 colourable in about 0.02 s each. Every colouring was checked, and each graph was confirmed to be a torus triangulation (`A_undecided_verified.jsonl`). On one of them, `dc_solve` is still undecided after $10^8$ nodes, but three random relabellings each solve it in under 0.01 s. The backtracking therefore has a heavy tail.
* **Matching conjecture, contraction reading with $M$ any matching** (the edge reading): no graph needs more than $|M| = 3$. The merged table reports 1,236,099 evaluations with level 3. 43 of these are an artefact: in that build, `edge_level()` moved on to $k+1$ when the solve for $k$ hit the node limit, so an undecided $k$ was recorded as level 3. The corrected count is **1,236,056**. The bug is fixed in the later certify commit: an undecided level now returns $-1$ and is counted only as undecided.
  * The run wrote 163 distinct level-3 graphs to disk (from the candidate and best files). `flipsearch --mode certify` certified 131 of them with $k = 3$, for $n = 15$–$35$ and $39$. The remaining 32 ($n = 36$–$40$) hit the node limit. A SAT certifier found $k = 1$ for 24 of them and $k = 2$ for 8. `verify_m3_certs.py --minimal` checked all 163 certificates independently: each colouring is valid, $M$ is a matching of size $k$, and size $k - 1$ is UNSAT. There were 0 failures.
  * The certificates are in this folder. `edge_M3_certificates.tsv.gz` holds the 131 graphs with $k = 3$ (by $n$: 15: 33, 16: 36, 17: 19, 18: 13, 19: 13, 20: 4, 22: 2, 23: 1, 24: 3, 27: 1, 28: 2, 30: 1, 31: 1, 35: 1, 39: 1). `edge_M3_limit_artefacts_certificates.tsv.gz` holds the 32 graphs that were artefacts of the bug. Each line is `alpha TAB k TAB M TAB colouring`. Both files were re-checked in the container with `verify_m3_certs.py --minimal`, with 0 failures.
  * Storage cleanup (2026-12-08, approved by Jan): the 48 GB of raw `*.cand.txt` files were deleted on PERUN. Almost all of them held induced-reading lines. The 788 undecided lines were kept first (`undecided_lines_all.txt` on PERUN). The per-config `.out`, `.err` and `.summary.json` files and the Slurm logs were kept in `search/runs/sweep1`.
* **Vertex reading**: no failure among $K_7$-free graphs. $|M| = 2$ was needed only 17 times.
* **Undecided**: the 788 undecided candidate lines collapse to 757 distinct graphs. 28 of them are the (0,1,1,1) cases above. In the others, a node limit was hit only in the *induced* contraction reading. That reading is known to be false, so these are not counterexamples to anything open.
* **Induced contraction reading (`C_cex_*`)**: 234 M candidate lines. This reading is false already at $n = 8$, so these lines are expected and are not counterexamples to the conjecture.

The raw run directory (48 GB, almost all `C_cex` lines), `summary.md` per configuration, `summary.json`, `best.txt` and `distinct.txt` are on PERUN under
`/mnt/home/japake298/projects/main/defective-coloring-search/search/results/perun-sweep1/` and `search/runs/sweep1/`.

This is sampling evidence for the distributions sampled. It is not a proof.
