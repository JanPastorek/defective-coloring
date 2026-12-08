# Counterexample search beyond the exhaustive census

This directory searches for counterexamples at orders the exhaustive census does not reach ($n \ge 15$, up to $n = 40$, and up to $n = 63$ for 6-regular triangulations). It targets two statements about a simple triangulation $T$ of the torus:

* **A**: $T$ is $(0,1,1,1)$-colourable. Each colour class $i$ induces a subgraph of maximum degree $\le d_i$.
* **Matching conjecture**, in two readings:
  * **V** (vertex): some induced matching $M$ with $|M| \le 3$ has $\chi(T - V(M)) \le 4$. $K_7$ and every $T \supseteq K_7$ are counterexamples, so V is searched among $K_7$-free and among 4-connected $T$.
  * **E** (edge): some matching $M$ with $|M| \le 3$ has $\chi(T - E(M)) \le 4$. Equivalently, $T$ has a 4-colouring whose monochromatic edges form a matching of at most 3 edges.

**Update (Jan's correction): the matching conjecture contracts the edges of $M$, so it asks for $\chi(T/M) \le 4$.** A colouring of $T/M$ lifts to a 4-colouring of $T$ whose only monochromatic edges are the edges of $M$. Conversely, a colouring whose monochromatic edges form a matching $M'$ is a proper colouring of $T/M'$. This gives two cases:
* **$M$ not required to be induced.** The statement is exactly the edge reading **E** below, so every E result applies unchanged.
* **$M$ induced (target `C`, `contraction_minM`).** The statement says some 4-colouring has monochromatic edges forming an *induced* matching of size $\le 3$. This is **false already for 4-connected triangulations at $n = 8$**. On the full census, the counterexamples are:

| | $n=7$ | $8$ | $9$ | $10$ | $11$ | $12$ |
|---|---|---|---|---|---|---|
| all triangulations (containing $K_7$) | 1 (1) | 4 (1) | 50 (5) | 646 (28) | 7710 (212) | 83302 (1505) |
| 4-connected | 1 | 3 | 23 | 104 | 536 | 2310 |

These counts match the exhaustive counts from the 4-connected-generator thread (`induced_matching.py --mode edge-induced`) for $n \le 11$, the orders where both were computed.

**Everything here is sampling evidence for the orders and distributions named. It is not a proof, and it is not an exhaustive census.**

## Tools

| file | what it does |
|---|---|
| `flipsearch.c` | Edge-flip engine on rotation systems with checks for $(0,1,1,1)$ and V/E. It has four modes: `sample`, `climb`, `sixreg` and `stdin` (see below). |
| `verify_candidates.py` | An independent re-check that shares no code with the C programs. It traces faces and checks that the graph triangulates the torus ($\chi = 0$, orientable, simple). It decides $(0,1,1,1)$ with both CP-SAT and SAT (CaDiCaL), computes the V and E levels with SAT (plus a brute-force spot check for V), and tests $K_7$ containment and 4-connectivity over all vertex triples. |
| `gen_configs.py` → `configs.txt` | The sweep grid (218 configurations). |
| `slurm_sweep.sh` | A Slurm array task that runs `CPT` configurations in parallel for `SECONDS_PER` seconds each. |
| `merge_runs.py` | Merges run directories into a Markdown/JSON table, the candidate list, and the best graphs from `climb` runs. |

### How `flipsearch` works

* **State.** The state is a simple triangulation of the torus stored as a rotation system. It starts from $K_7$, adds random vertices, mixes with random flips, and is then repaired until it meets the constraints. A flip of $uv$ in faces $uvw$, $vux$ is allowed only if $w \ne x$, $wx \notin E$, and the minimum degree stays $\ge$ `--mindeg`. The rotation system is re-checked (`tri_check`: simple, $3n$ edges, consistent orientation) after every chain.
* **Constraints.** The default is minimum degree $\ge 4$. A vertex of degree 3 is reducible for all three targets: colour $T - v$, then give $v$ the colour missing from its three neighbours. This leaves $M$ unchanged and keeps it induced. So a minimal counterexample has $\delta \ge 4$. Optional constraints are `--4c` (no separating 3-cycle; the full triple test is applied to reported graphs) and `--k7free`.
* **`sample`.** A Metropolis chain with energy $E(T) = -(b_4\,\#\deg 4 + b_5\,\#\deg 5 + b_k\,\#K_5)$. The state is evaluated every `--thin` flips.
* **`climb`.** Simulated annealing that maximises a hardness score, with restarts:
  * A: impossible forced assignments, counted over single vertices (class $0$ or class $1$) and over edges (monochromatic $d=1$ edge, two different $d=1$ colours, $0$–$1$, $1$–$0$). Add $n$ for each failure of the stronger vectors $(0,0,1,1)$ and $(0,1,1)$.
  * V and E: $1000\cdot(\text{minimum }|M|)$, minus the number of witnesses at that level. When $\chi \le 4$, the score is the number of distance-2 pairs that cannot share a colour.
  * `--start6 1` restarts from the 6-regular $C_n(1,2,3)$-type triangulation, the hardest graph known for E.
* **`sixreg`.** Generates every 6-regular torus triangulation: $\mathbb{Z}^2/L$ for every sublattice $L$ of index $n$ (Hermite normal form), keeping the simple ones.
* **`stdin`.** Evaluates `surftri -a` lines; used for validation.
* **Solvers and cross-checks.** Colourings come from an exact bitset backtracking solver (MRV branching, colour-symmetry breaking, optional precolouring and a cap on monochromatic edges). Every colouring it returns is re-checked by an independent routine. Every $(0,1,1,1)$ and every $\chi \le 4$ decision is computed a second time with `dc_solve()` from `census/dcsolve.c` (PR 4), and the run aborts on disagreement. A node-limit hit is reported as *undecided* and saved as a candidate, never read as infeasible.
* **Output.** Any failure of A, V (on $K_7$-free graphs) or E, and any undecided solve, is appended to `<out>.cand.txt` for `verify_candidates.py`.

## Validation

On the full census from `surftri` (all triangulations, $n = 7,\dots,12$), `flipsearch --mode stdin` reproduces PR 3's table exactly. This covers V (with the $K_7$-containing graphs reported separately: 1, 1, 5, 28, 212, 1505) and E (for example $n = 12$: $79207/413495/111288/1506/0$). Every graph is $(0,1,1,1)$-colourable. All 605,496 graphs at $n = 12$ take 10 s. Every rotation system from `surftri` passes `tri_check`.

## Results so far

### 6-regular triangulations, every $n \le 63$ (exhaustive within this family)

Results are in `results/sixreg_n7-63*`.

All of these graphs are $(0,1,1,1)$-colourable. The non-4-colourable ones have the following pattern, with no exception for $9 \le n \le 63$:

| $n \bmod 4$ | vertex $\min|M|$ | edge $\min|M|$ |
|---|---|---|
| 0 | (4-colourable) | (4-colourable) |
| 1 | 1 | 1 |
| 2 | 1 | 2 |
| 3 | 2 | 3 |

So **the bound $|M| \le 3$ in the edge reading is attained for every $n \equiv 3 \pmod 4$ in this range**, for example by $C_{n}(1,2,3)$-type triangulations. It is never exceeded. `verify_candidates.py` independently confirmed the 43 isomorphism classes of non-4-colourable 6-regular triangulations with $n \le 51$ (`results/sixreg_reps_verified.jsonl`). The alpha format of `tri_print` covers $n \le 52$ only, so the rows with $n \ge 53$ are `flipsearch` output alone.

From $C_{19}(1,2,3)$, a climb over 10,448 nearby non-6-regular triangulations found only edge level $2$. The $|M| = 3$ graphs are isolated peaks.

### Local runs (4 cores, about 9 min each), `results/local-2026-12-07/`

| config | graphs | A fails | V: $\min|M|$ = 0/1/2/3/none | E: $\min|M|$ = 0/1/2/3/none |
|---|---|---|---|---|
| sample $n=16$, $\delta\ge4$, strong deg-4 bias, 4-connected | 11,615,846 | 0 | 1573400/10042446/0/0/0 | 1573400/9421649/620797/0/0 |
| sample $n=24$, deg-4/5 bias | 5,784,371 | 0 | 2843073/2941286/0/0/0 (12 contain $K_7$) | 2843073/2890622/50664/12/0 |
| sample $n=32$, $K_5$ bias | 47,103 | 0 | 132/113/0/0/0 (46858 contain $K_7$) | 132/29/84/46858/0 |
| sample $n=40$, flat | 319,078 | 0 | 270652/48426/0/0/0 | 270652/48161/265/0/0 |
| climb V $n=18$, 4-connected | 32,693 | 0 | 29/32664/0/0/0 | |
| climb E $n=19$ | 25,760 | 0 | | 14/17853/3777/4116/0 |
| climb E from $C_{19}(1,2,3)$ | 10,448 | 0 | 0/10448/0/0/0 | 0/0/10448/0/0 |

Two A-climbs ($n = 15$, and $n = 17$ 4-connected; 1.1 M graphs) also found every graph $(0,1,1,1)$-colourable. They ran with a build that miscounted the $\chi$ column, so they are not tabulated. The hardest graphs from the climbs were re-checked by `verify_candidates.py` (`best_verified.jsonl`), and all values agree.

**No counterexample and no undecided solve so far.**

### PERUN sweep 1: 4.73 billion evaluations at $n = 15$–$40$

Details are in `results/perun-sweep1/README.md`.

* **(0,1,1,1)**: no failure. 28 node-limit cases were all resolved as colourable by CP-SAT and SAT.
* **Matching conjecture, contraction with any matching**: no failure. The maximum level needed is $|M| = 3$.
* **Vertex reading on $K_7$-free graphs**: no failure.

## Running

```bash
gcc -O3 -o search/flipsearch search/flipsearch.c -lm
search/flipsearch --mode sample --n 30 --thin 10 --b4 1 --b5 0.3 --4c --seconds 600 --out runs/x
search/flipsearch --mode climb --target E --n 23 --start6 1 --steps 5000 --seconds 600 --out runs/y
search/flipsearch --mode sixreg --nmin 7 --n 63 --out runs/six > runs/six.txt
surftri/surftri -a 11 1 | search/flipsearch --mode stdin --n 11 --mindeg 3 --out runs/c11
python3 search/verify_candidates.py < runs/x.cand.txt
# cluster (from the repo root)
sbatch --array=0-6 --cpus-per-task=32 --time=01:45:00 \
  --export=ALL,SECONDS_PER=5400,OUT=$PWD/search/runs/sweep1 search/slurm_sweep.sh
python3 search/merge_runs.py search/runs/sweep1 --md s.md --json s.json --best best.txt --cand cand.txt
```
