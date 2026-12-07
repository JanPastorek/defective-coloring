# Defective coloring of toroidal graphs: computations

This repository holds the code behind the computational part of the paper
*Four-color defective colorings of toroidal graphs*: an exhaustive check that
every triangulation of the torus in the `surftri` census, up to a given order,
admits a $(d_1,\dots,d_k)$-coloring for the defect vectors studied in the paper.

A $(d_1,\dots,d_k)$-coloring of $G$ is a map $\varphi: V(G) \to [k]$ with
$\Delta(G[\varphi^{-1}(i)]) \le d_i$ for every $i \in [k]$.

## Layout

| Path | Purpose |
| --- | --- |
| `census/dc_core.py` | strict parser for `surftri -a` output and the CP-SAT 0–1 feasibility model |
| `census/run_census.py` | runs the model on a stream of triangulations; writes certificates and a manifest per defect vector |
| `census/dcsolve.c`, `census/dc_fast.py` | exact backtracking solver (C, used through ctypes with `--solver dfs`), about 150 times faster than CP-SAT in the census pipeline |
| `surftri/plugin_dcolor.c` | `surftri_dc`: surftri that colors every triangulation while generating it, by inheriting the parent's coloring and repairing it locally (`--method inherit`) |
| `fastcolor/` | C greedy + tabu local search + exact search (`dcfast`, `--method fast`), benchmark of all methods, random samplers beyond the census, reducibility exploration; see `fastcolor/README.md` |
| `census/bench_solvers.py` | benchmark and cross-check of CP-SAT, CP-SAT with enforcement literals, SAT (CaDiCaL) and the backtracking solver; see `census/BENCHMARK.md` |
| `census/manifests/` | archived run records (manifests and verification reports; certificates are archived separately) |
| `census/verify_certificates.py` | independent checker (standard library only) for the certificates |
| `census/make_tables.py` | builds `summary.json`, the LaTeX table, the computational proposition (with $n_0$) and the OR-Tools citation from the manifests |
| `paper/computational-section.md` | replacement text for the paper's computational section |
| `census/reproduce_small.sh` | builds `surftri`, runs `MINN` $\le n \le$ `MAXN` (default 7 to 10) and verifies everything |
| `tests/` | unit and end-to-end tests (`python -m pytest tests`) |
| `surftri/` | sources of `surftri` 0.989 by Thom Sulanke |
| `DefectColorability.ipynb` | exploratory notebook |

## Requirements

- Python 3.10+ with `pip install -r requirements.txt` (OR-Tools, NetworkX)
- `gcc` and `make` to build `surftri`
- optional, for the benchmark and the samplers in `fastcolor/`: `python-sat`, `scipy`

## Generating the triangulations

```bash
cd surftri && make surftri
./surftri -a 12 1 > torus_triangulations_n12.txt      # all 605496 torus triangulations on 12 vertices
./surftri -v -u 14 1                                    # count only (-u writes no graphs)
./surftri -a 14 1 17/200                                # part 17 of 200 of the n = 14 census
```

`-a` selects the ASCII output that the checker reads, `1` is the genus of the
torus, and the optional `res/mod` argument splits the census into disjoint parts
whose union is the whole census. Do not use `-u` (it suppresses the output) or
`-p` (it generates general maps, not triangulations). The ASCII code labels
vertices by letters, so it supports at most 26 vertices.

Census sizes reported by `surftri -v -u n 1`:

| $n$ | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| triangulations | 1 | 7 | 112 | 2109 | 37867 | 605496 | 8778329 | 117839254 |

## Running the checker

`run_census.py` reads the graphs from a file or a pipe, so large orders never
need to be stored:

```bash
cd surftri
./surftri -a 12 1 0/4 | python ../census/run_census.py --order 12 --shard 0/4 \
    --source-cmd "surftri -a 12 1 0/4" \
    --defects 0,1,1,1 0,0,1,2 0,0,0,3 --out-dir ../results --jobs 8
```

For every defect vector it writes, under `results/n<order>/d<defects>/`:

- `shardRRRR-MMMM.cert.gz`: one line per input graph, in input order, giving the
  color of each vertex as a digit string (`-` when no coloring was found);
- `shardRRRR-MMMM.json`: manifest with the `surftri` command, SHA-256 of the
  input lines, the number of graphs, the numbers of `FEASIBLE`, `INFEASIBLE`
  and `UNKNOWN` results, wall and CPU time, the solver parameters, and the
  Python, OR-Tools, NetworkX and git versions;
- `shardRRRR-MMMM.nonfeasible.jsonl`: every graph whose final status is not
  `FEASIBLE`.

Each solve uses one CP-SAT worker and a time limit (`--time-limit`, default
30 s). A solve that ends `UNKNOWN` is retried once with `--retry-time-limit`
(default 600 s). `UNKNOWN` is always reported as its own count and is never
treated as a proof of non-colorability. The exit status is 0 only if every
graph received a coloring for every defect vector.

### Faster methods (`--method`)

`--method exact` (the default) runs the exact solver chosen by `--solver` on
every graph. Two heuristic-first methods call that solver only for the graphs
they did not color:

- `--method fast` pipes the graphs through `fastcolor/dcfast` (greedy
  coloring, tabu local search, then exact backtracking).
- `--method inherit` reads the stream of `surftri_dc`, which colors each
  triangulation while `surftri` generates it: a triangulation inherits the
  coloring of its parent in the generation tree (one vertex splitting
  smaller), the new vertex takes the least conflicting color, and tabu local
  search repairs what is left. Use `--generate` so the generator's CPU time is
  recorded:

```bash
make -C surftri surftri surftri_dc
DCOLOR_DEFECTS="0,1,1,1 0,0,1,2 0,0,0,3" python census/run_census.py --order 13 --shard 0/4 \
    --method inherit --solver dfs --generate "./surftri_dc -a 13 1 0/4" --generate-cwd surftri \
    --defects 0,1,1,1 0,0,1,2 0,0,0,3 --out-dir results
```

The graph lines of `surftri_dc` are byte-identical to those of `surftri` (the
colorings travel on `#@` comment lines), so the input hash and the independent
verification are unchanged. The manifests add `method`, `stage_counts` (how
many colorings came from each stage) and `exact_fallback`. On the $n \le 13$
census no pair needed the exact solver, and the whole run including
generation took 76 CPU seconds for $n = 13$. The same run certifies
$n = 14$ (117,839,254 triangulations) in about 1,000 CPU seconds, so
$n_0 = 14$ for all three vectors (see `fastcolor/README.md`).

`--solver dfs` uses the exact backtracking solver `census/dcsolve.c` instead
(compiled automatically into `census/build/`). It never stops undecided unless
`--node-limit` is set, it is deterministic (the same input gives byte-identical
certificates), and the manifest records the SHA-256 of `dcsolve.c`. If it reaches
the node limit, the pair goes to CP-SAT (with the usual time limits) before
anything is reported as `UNKNOWN`: the deterministic search has a heavy tail,
and the counterexample search found $(0,1,1,1)$ instances at $n = 32$ that
exhaust $10^8$ nodes but that CP-SAT colors in milliseconds. For the
census vectors it is about 150 times faster than CP-SAT per graph (see
`census/BENCHMARK.md`). The certificates are checked by the same independent
checker, so the solver choice does not affect what is certified.

## Verifying the certificates

`verify_certificates.py` does not import OR-Tools, NetworkX or any code from the
checker. Feed it the same `surftri` stream:

```bash
cd surftri
./surftri -a 12 1 0/4 | python -I ../census/verify_certificates.py ../results/n12/d*/shard0000-0004.json
```

It reads the input and the certificates as streams, parses each graph once
for all manifests given, and uses a few megabytes of memory at any order.
It confirms the input hash, the graph count, the certificate hash, that every
graph is simple with $|E| = 3|V|$, and that every coloring satisfies
$\Delta(G[\varphi^{-1}(i)]) \le d_i$. It exits non-zero on any failure.

## Paper table

```bash
python census/make_tables.py census/manifests --out paper/generated
```

A pair (order, defect vector) counts as certified only if its shards form a
complete `res/mod` set, the total equals the census size, every graph is
`FEASIBLE`, and every shard has a passing verification report. $n_0$ is the
largest $n$ with all orders $7,\dots,n$ certified.

## Quick reproduction

```bash
MAXN=10 census/reproduce_small.sh
SOLVER=dfs MAXN=12 census/reproduce_small.sh   # about 1.5 minutes on 4 cores
METHOD=inherit MAXN=13 SHARDS=4 census/reproduce_small.sh   # about 5.5 minutes on 4 cores, verification included
METHOD=inherit MINN=14 MAXN=14 SHARDS=8 census/reproduce_small.sh   # n = 14: roughly 35 minutes on 4 cores (estimate), verification included
```

This is also what CI runs on every push.
