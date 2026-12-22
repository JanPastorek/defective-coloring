# Compute used by the project (as of 22 Dec 2026)

**Status of the numbers.** PERUN's Slurm accounting database refused connections from
login01 on 22 Dec 2026 (`sacct`: `localhost:6819: Connection refused`). The PERUN
core-hours below are therefore **reconstructed** from job logs: allocated cores ×
(last write − creation time of each job's output files), with each array task counted
once. Replace them with `sacct` figures once accounting works. "CPU used" is the
process CPU time recorded by the programs themselves, where a record exists.

## PERUN (Slurm account perun2601450, partition `cpu_short`), 7–9 Dec 2026

| Work | Jobs / tasks | Allocated core-h (reconstructed) | CPU used, recorded |
|---|---|---|---|
| CP-SAT census of all triangulations, n = 7..14 (`torus-n*`) | 65 | 590.0 | 457.6 h (n = 14: 426.4 h; census manifests, each run counted once) |
| Large-order counterexample search, `flipsearch` (job 202592) | 7 | 348.7 | ≈ 321 h (216 of 218 single-threaded configs) |
| 4-connected census `surftri_4c` n = 13..17, three readings, with certificates (`dc4-4c-*`) | 8 | 167.5 | generator 34.2 h + checker 8.7 h (`*.gen.txt`, `*.summary.json`) |
| All-triangulation runs n = 13..15 (`dc4-all-*`) | 4 | 5.9 | generator 0.4 h + checker 1.9 h |
| Contract reading runs (`dc4-k-*`) | 7 | 11.6 | in the checker total above |
| Certificate verification and post-processing (`dc4-post`) | 2 | 325.8 (112.8 of it a cancelled job) | not recorded |
| 4-connected census `surftri_m4c` n = 18, 19, no certificates (`dc4-m4c-*`) | 4 | 363.4 | generator 122.5 h + checker 131.8 h |
| Generator comparison, split4 benchmark, reducibility check, \|M\|=3 extraction and regeneration, pilot, cross-check (`dc4-cmp`, `dc4-split4`, `dc4-reduc`, `dc4-m3`, `dc4-min3all`, `pilot`, `dc4-xcheck`) | 9 | 30.3 | not recorded |
| **Total PERUN** | **105** | **≈ 1,843** (≈ 1,730 without the cancelled job) | |

Short interactive runs on login01 (certification of search hits, extractions,
verification of extracted lines): under a few core-hours, not recorded.
Per-job reconstruction: `compute_accounting/reconstructed_jobs.tsv` in the paper folder.

### Architecture (PERUN)
* `cpu_short`: 32 nodes (cn01–cn32), 8,192 cores, 2-day limit. Every job used 1 node.
* Node: 2 sockets × 128 cores (256 cores, 1 thread per core), 1,500 GB memory.
* CPU: AMD EPYC 9745 128-Core, read on login01. Slurm lists no node features, so the
  compute-node model is not confirmed directly; the 2 × 128-core layout from `scontrol`
  matches it. PERUN's public page (https://userdocs.hpc.sav.sk/perun/compute_nodes/)
  describes CPU nodes cn[001-060] with 2 × AMD EPYC 9845 (Zen 5c, 160 cores each,
  320 per node) and 1,152 or 2,304 GB; that does not match the `cpu_short` nodes
  cn01–cn32 we ran on (256 cores, 1,500 GB per `scontrol`), so the page may describe a
  different or later configuration. The figures above are the ones Slurm reported.
* OS: Rocky Linux 9.7 (login01); compute nodes run kernel 5.14.0-611.55.1.el9_7.
* Compiler: gcc 11.5.0 (Red Hat 11.5.0-11), `-O3 -Wall` (surftri, plugins, imcheck),
  `-O3 -lm` (flipsearch). surftri 0.989 (Sep 2024).
* Python 3.11.13 with OR-Tools 9.15.6755 and networkx 3.6.1 for the CP-SAT census;
  Python 3.9.23 on login01 for the verification scripts (standard library only).

## Cloud containers (claude.ai), 7–22 Dec 2026

4 vCPU Intel Xeon (2.10–2.80 GHz, varying between restarts), no GPU, 15 GB memory,
Ubuntu 24.04, gcc 13.3.0, Python 3.13.18, OR-Tools 9.15.6755, PySAT 1.9.dev26
(CaDiCaL 1.5.3 / 1.9.5), networkx 3.7.

| Work | Core-h | Source |
|---|---|---|
| New-conjecture checks ((0,0,1,1), (0,0,0,2) to n = 13; 6-regular; vertex splits) | ≈ 7 (≈ 11 with a discarded attempt) | estimate (n = 11 measured) |
| Faster colouring: inherit census n ≤ 14, verification, benchmarks | ≈ 2.4 measured, 3–4 with estimates | run manifests, `time` |
| DFS census n ≤ 13 | 0.2 | manifests |
| Counterexample search: local configs, 6-regular family to n = 63, checks | 3–5 | estimate |
| Generator development, drawings, extremal-graph properties, n ≤ 12 re-verification | < 1 | estimate |
| **Total cloud** | **≈ 15–20** | mostly estimated |

## Total

About **1,850 allocated core-hours on PERUN** (reconstructed) plus about **20 core-hours**
(estimated) in cloud containers.
