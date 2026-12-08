# Defective colorings of toroidal graphs: computations

This repository holds the code and the run records behind the computational
part of the paper *Four-color defective colorings of toroidal graphs*
(M. Maceková, J. Pastorek, R. Soták, D. Švecová). The paper itself is not in
this repository.

A $(d_1,\dots,d_k)$-coloring of a graph $G$ is a map $\varphi: V(G) \to [k]$
with $\Delta(G[\varphi^{-1}(i)]) \le d_i$ for every $i \in [k]$.

## What the computations show

| Claim | Status | Where |
| --- | --- | --- |
| Every triangulation of the torus with $n \le 14$ vertices in the `surftri` census has a $(0,1,1,1)$-, a $(0,0,1,2)$- and a $(0,0,0,3)$-coloring | certified: every coloring is written to a certificate and checked by an independent program | `census/`, `census/make_tables.py` |
| The same, found a second time by a different method (coloring inherited along the `surftri` generation tree) | certified the same way, $n \le 14$ | `census/manifests/inherit-container-2026-12-07/` |
| Numbers of 4-connected triangulations of the torus for $7 \le n \le 17$ (and $n = 18, 19$ from a faster generator) | computed by two generators that agree; see `fourconn/` | `fourconn/`, `results/` |
| Matching conjecture, three readings, all triangulations $n \le 15$, 4-connected $n \le 19$ | computational evidence only | `conjecture/`, `results/summary.md` |
| Counterexample search at $15 \le n \le 40$ and 6-regular triangulations $n \le 63$ | sampling evidence only, not exhaustive | `search/` |

The census claim is a finite statement about the graphs `surftri` 0.989
outputs. It does not depend on the correctness of any solver, because every
coloring is checked by `census/verify_certificates.py`, which uses only the
Python standard library and shares no code with the solvers. It does depend on
`surftri` generating the complete census of each order.

The matching-conjecture and search results do not prove anything beyond the
graphs that were checked. Their status is stated in each directory's README.

## Layout

| Path | Purpose |
| --- | --- |
| `census/dc_core.py` | strict parser for `surftri -a` output and the CP-SAT 0–1 feasibility model |
| `census/run_census.py` | colors a stream of triangulations; writes certificates and a manifest per defect vector |
| `census/dcsolve.c`, `census/dc_fast.py` | exact backtracking solver (`--solver dfs`); correctness argument in `census/DCSOLVE_CORRECTNESS.md`, benchmark in `census/BENCHMARK.md` |
| `census/verify_certificates.py` | independent checker of the certificates (standard library only) |
| `census/make_tables.py` | builds `summary.json`, the LaTeX table, the proposition (with $n_0$), the methods sentence and the OR-Tools citation from one run's manifests |
| `census/manifests/` | run records, one directory per run: manifests and verification reports (certificates are not in git, see below) |
| `census/reproduce_small.sh` | builds `surftri`, runs orders `MINN`..`MAXN` and verifies everything; CI runs it |
| `surftri/` | `surftri` 0.989 by Thom Sulanke, with three plugins: `plugin_dcolor.c` (`surftri_dc`, coloring during generation), `plugin_4conn.c` (`surftri_4c`), `plugin_m4sep.c` (`surftri_m4c`) |
| `fastcolor/` | greedy + tabu search coloring (`dcfast`), benchmark of all methods, random samplers beyond the census |
| `fourconn/` | 4-connected triangulations: soundness of the pruning, validation against a connectivity filter, generator comparison |
| `tools/` | `split4`, an independent generator of the 4-connected triangulations, and `check_reducible` |
| `conjecture/` | checker for the readings of the matching conjecture, certificate verifier, Slurm scripts |
| `search/` | counterexample search beyond the census (`flipsearch`) |
| `results/` | summaries, certificates for small orders and figures for `conjecture/` and `search/` |
| `slurm/` | job scripts used on the PERUN cluster |
| `tests/` | unit and end-to-end tests (`python -m pytest tests`) |
| `DefectColorability.ipynb` | exploratory notebook |

## Requirements

- Linux or macOS, `gcc`, `make`
- Python 3.10 or later and `pip install -r requirements.txt` (OR-Tools 9.15, NetworkX)
- optional: `python-sat` and `scipy` for the benchmarks and samplers in `fastcolor/`, `igraph` for `fourconn/validate_counts.py`
- for the full $n = 14$ CP-SAT run: a Slurm cluster (about 430 CPU hours)

The census runs in the paper used Python 3.13.18, OR-Tools 9.15.6755 and
NetworkX 3.7; each manifest records the versions it ran with.

## Reproducing the results

All commands run from the repository root unless a `cd` is shown.

### 1. Quick check (minutes)

```bash
pip install -r requirements.txt pytest
python -m pytest -q tests
MAXN=10 census/reproduce_small.sh                            # CP-SAT, n = 7..10
METHOD=inherit MAXN=13 SHARDS=4 census/reproduce_small.sh    # n = 7..13, about 5.5 min on 4 cores
```

`reproduce_small.sh` builds `surftri`, colors every triangulation, verifies
every certificate with `verify_certificates.py`, and exits non-zero if
anything fails.

### 2. The census up to $n = 14$ on one machine

```bash
METHOD=inherit MINN=14 MAXN=14 SHARDS=8 census/reproduce_small.sh
```

This colors all 117,839,254 triangulations on 14 vertices with the inherited
coloring, falls back to the exact solver where needed (it was never needed in
our run), and verifies every certificate. Our run took 1,026 CPU seconds for
the coloring, generation included.

### 3. The CP-SAT census on a cluster

```bash
VENV=/path/to/venv slurm/submit_all.sh -- --partition=<partition>
# when the jobs are done:
python census/make_tables.py <results dir> --out build/tables
```

`slurm/census_array.sbatch` runs `run_census.py` and then
`verify_certificates.py` on each `res/mod` part. Our run is recorded in
`census/manifests/cpsat-perun-2026-12-07/`.

### 4. Tables for the paper

```bash
python census/make_tables.py census/manifests/cpsat-perun-2026-12-07 --out build/tables
python census/make_tables.py census/manifests/inherit-container-2026-12-07 --out /tmp/inherit
```

Give `make_tables.py` the directory of a single run. A pair (order, defect
vector) counts as certified only if its parts form a complete `res/mod` set,
the graph count equals the census size, every graph is `FEASIBLE`, and every
part has a passing verification report. $n_0$ is the largest $n$ such that all
orders $7,\dots,n$ are certified. Both commands above give $n_0 = 14$ for all
three vectors.

### 5. 4-connected triangulations, the matching conjecture, the search

See `fourconn/README.md`, `conjecture/README.md` and `search/README.md`. In
short:

```bash
make -C surftri surftri surftri_4c surftri_m4c
cd fourconn && python3 validate_counts.py 7 8 9 10 11 12 --mod 4 && cd ..
gcc -O3 -o conjecture/imcheck conjecture/imcheck.c
conjecture/run_part.sh surftri_4c 12 0 1 results/raw
python3 conjecture/merge_summaries.py results/raw
gcc -O3 -o search/flipsearch search/flipsearch.c -lm
search/flipsearch --mode sixreg --nmin 7 --n 63 --out runs/six > runs/six.txt
```

## Generating the triangulations

```bash
cd surftri && make surftri
./surftri -a 12 1 > torus_triangulations_n12.txt      # all 605496 torus triangulations on 12 vertices
./surftri -v -u 14 1                                  # count only (-u writes no graphs)
./surftri -a 14 1 17/200                              # part 17 of 200 of the n = 14 census
```

`-a` selects the ASCII output that the checker reads, `1` is the genus of the
torus, and `res/mod` splits the census into disjoint parts whose union is the
whole census. Run `surftri` from its own directory, where it finds
`genus1.alpha`. The ASCII code supports at most 26 vertices.

Census sizes reported by `surftri -v -u n 1`:

| $n$ | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| triangulations | 1 | 7 | 112 | 2109 | 37867 | 605496 | 8778329 | 117839254 |

## Running the checker

```bash
cd surftri
./surftri -a 12 1 0/4 | python ../census/run_census.py --order 12 --shard 0/4 \
    --source-cmd "surftri -a 12 1 0/4" \
    --defects 0,1,1,1 0,0,1,2 0,0,0,3 --out-dir ../results --jobs 8
```

For every defect vector it writes, under `results/n<order>/d<defects>/`:

- `shardRRRR-MMMM.cert.gz`: one line per input graph, in input order, giving
  the color of each vertex as a digit string (`-` when no coloring was found);
- `shardRRRR-MMMM.json`: the manifest, with the `surftri` command, the SHA-256
  of the input lines, the number of graphs, the numbers of `FEASIBLE`,
  `INFEASIBLE` and `UNKNOWN` results, wall and CPU time, the solver and its
  parameters, and the Python, OR-Tools, NetworkX and git versions;
- `shardRRRR-MMMM.nonfeasible.jsonl`: every graph whose final status is not
  `FEASIBLE`.

### Solvers and methods

`--solver cpsat` (the default) solves the 0–1 model with CP-SAT, one worker,
a 30 s time limit and a second attempt with 600 s. `--solver dfs` uses the
exact backtracking solver `census/dcsolve.c`, about 150 times faster per graph
in the pipeline (`census/BENCHMARK.md`). It is deterministic, and the manifest
records the SHA-256 of its source. With `--node-limit`, a pair that reaches
the limit goes to CP-SAT before anything is reported as `UNKNOWN`.

`--method exact` (the default) runs the chosen solver on every graph.
`--method fast` (greedy and tabu search, `fastcolor/dcfast`) and
`--method inherit` (`surftri_dc`, which colors each triangulation while
generating it, starting from its parent's coloring) call the exact solver only
for graphs they did not color:

```bash
make -C surftri surftri surftri_dc
DCOLOR_DEFECTS="0,1,1,1 0,0,1,2 0,0,0,3" python census/run_census.py --order 13 --shard 0/4 \
    --method inherit --solver dfs --generate "./surftri_dc -a 13 1 0/4" --generate-cwd surftri \
    --defects 0,1,1,1 0,0,1,2 0,0,0,3 --out-dir results
```

The graph lines of `surftri_dc` are byte-identical to those of `surftri`, so
the input hash and the verification are unchanged. Whatever the solver or
method, the certificates go through the same independent checker.

## Verifying the certificates

```bash
cd surftri
./surftri -a 12 1 0/4 | python -I ../census/verify_certificates.py ../results/n12/d*/shard0000-0004.json
```

The checker confirms the input hash, the graph count, the certificate hash,
that every graph is simple with $|E| = 3|V|$, and that every coloring satisfies
$\Delta(G[\varphi^{-1}(i)]) \le d_i$. It exits non-zero on any failure.

## Run records and certificates

`census/manifests/` holds the manifests and verification reports of three
runs, one directory each:

| Run | Orders | Method | Machine |
| --- | --- | --- | --- |
| `cpsat-perun-2026-12-07` | 7–14 | CP-SAT on every graph | PERUN cluster |
| `inherit-container-2026-12-07` | 7–14 | inherited coloring, exact fallback | 4-core cloud container |
| `dfs-container-2026-12-07` | 7–13 | backtracking solver on every graph | 4-core cloud container |

The certificates themselves (one line per graph) are not in git because of
their size. They can be regenerated with the commands above, and the manifests
record their SHA-256, so any copy can be checked against the run records.

## How to cite

See `CITATION.cff`. Please cite the repository together with the commit you
used.

## License and third-party code

The code in this repository is released under the MIT License (`LICENSE`),
except for `surftri` itself, see below.

`surftri/` contains `surftri` 0.989 by Thom Sulanke
(<https://tsulanke.pages.iu.edu/graphs/surftri/>), based on `plantri` by
Gunnar Brinkmann and Brendan McKay. Its source carries no license statement, so it is
not covered by the MIT License and remains under its author's terms. The
plugins `surftri/plugin_*.c` and the hooks we added to `surftri.c` are ours and
are covered by the MIT License.

## Use of AI tools

Much of the code, the tests and the documentation in this repository were
written with Claude (Anthropic) through Claude Code, under the authors'
direction. The mathematical claims of the paper are the authors'.
