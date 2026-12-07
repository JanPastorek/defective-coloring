# Faster ways to find the colorings

This directory answers three questions about the census computation for the
defect vectors $(0,1,1,1)$, $(0,0,1,2)$ and $(0,0,0,3)$:

1. Is there a faster way to find the colorings than solving every graph exactly?
2. What do random triangulations beyond the census look like, and do they color?
3. Could a short list of reducible configurations replace the search?

Everything below is copied from `results/*.json`, which the scripts in this
directory write. One core of a 4-core cloud container (Intel Xeon @ 2.30 GHz)
unless stated otherwise.

## 1. Methods and benchmark

| method | what it does | where |
|---|---|---|
| `cpsat` | CP-SAT on the paper's 0–1 model, one worker | `census/dc_core.py` |
| `sat` | the same model as CNF with value-symmetry breaking, CaDiCaL 1.9.5 through PySAT | `sat_color.py` |
| `exact` | backtracking with a fail-first vertex choice and symmetry breaking between colors of equal defect (the same idea as PR 4's `census/dcsolve.c`) | `dc_search.h` |
| `ls` | greedy coloring (vertices by decreasing degree, least overload), then tabu min-conflicts local search on $\sum_v \max(0, \lvert N(v)\cap\varphi^{-1}(\varphi(v))\rvert - d_{\varphi(v)})$; `exact` only if that fails | `dc_search.h`, `dcfast.c` |
| `warm` | like `ls`, but starts from the previous graph's coloring in the `surftri` stream | `dcfast.c` |
| `inherit` | colors inside `surftri` while it generates: every triangulation is one vertex splitting away from its parent, so it inherits the parent's coloring, the new vertex takes the least conflicting color, and local search repairs what is left; `ls`/`exact` from scratch only if that fails | `../surftri/plugin_dcolor.c` |

Every method is followed by a check of every coloring with
`census/verify_certificates.check_coloring` (standard library only). An
instance without a valid coloring counts as failed; undecided never counts as
a success. `cpsat` and `sat` were run on 3000 random graphs per order for
$n \ge 11$, all other methods on the full census.

µs per (graph, defect vector), three vectors per graph (`results/benchmark.md`):

| $n$ | graphs | cpsat | sat | exact | ls | warm | inherit* |
|---|---|---|---|---|---|---|---|
| 10 | 2,109 | 3859 | 504 | 3.96 | 1.66 | 1.67 | 1.66 |
| 11 | 37,867 | 3877 (sample) | 688 (sample) | 3.38 | 1.33 | 1.63 | 1.35 |
| 12 | 605,496 | 4018 (sample) | 725 (sample) | 3.88 | 1.55 | 2.12 | 1.21 |
| 13 | 8,778,329 | – | – | 4.54 | 1.65 | 2.07 | 1.20 |

\* `inherit` includes generating the graphs (`surftri` alone takes 0.65 s for
$n = 12$ and 7.9 s for $n = 13$); without it, about 0.9 µs per pair at
$n = 13$. The other C methods include reading and parsing the graph file.

Fraction of (graph, vector) pairs that needed the exact search:

| $n$ | ls | warm | inherit |
|---|---|---|---|
| 12 | 4 of 1,816,488 | 36 | 0 |
| 13 | 38 of 26,334,987 | 277 | 0 |

No method failed on any instance.

For comparison, PR 4 measured its backtracking solver `census/dcsolve.c` at
5.2–7.6 µs per graph stand-alone and 18 µs inside the Python pipeline, on a
2000-graph sample with $n = 12$ (`census/BENCHMARK.md`; a different run, so
compare orders of magnitude only).

**How often inheritance works.** In the $n \le 13$ census run
(`census/manifests/inherit-container-2026-12-07/`), for $n = 13$ the parent's
coloring stayed valid after coloring the new vertex in 99.73 % (for
$(0,0,0,3)$), 99.53 % ($(0,0,1,2)$) and 99.50 % ($(0,1,1,1)$) of the
triangulations; local repair handled every other case.

**Census run.** `METHOD=inherit SOLVER=dfs MAXN=13 SHARDS=4
census/reproduce_small.sh` certified every order $7 \le n \le 13$ for all
three vectors (84 shard reports, all passing the independent verifier) in 5.5
minutes of wall time on 4 cores, verification included. The coloring run used
76 CPU seconds for $n = 13$, generation included; PR 4's `--solver dfs` run
used 762 CPU seconds. (An earlier draft said 95 s: `make_tables.py` counted
part of the run twice because the three per-vector manifests of one run carry
slightly different finish times. That is fixed.)

**$n = 14$.** The same pipeline with 8 shards colored all 117,839,254
triangulations of order 14 for all three vectors. Each shard took about 315 s
of wall time and 128 CPU seconds, 1,026 CPU seconds in all, generation
included. No pair needed the exact solver; the parent's coloring was still
valid in 99.81 % ($(0,0,0,3)$), 99.71 % ($(0,0,1,2)$) and 99.69 %
($(0,1,1,1)$) of the cases, and local repair handled the rest. All 24 shard
reports pass the independent verifier, so `make_tables.py` now gives
$n_0 = 14$ for every vector. The first verification attempt ran out of memory
(about 3.5 GB per vector per process), so `verify_certificates.py` now streams
the input and the certificates in one pass; verifying $n = 14$ took 29 minutes
of wall time on 4 cores (8 shard jobs). Manifests and reports:
`census/manifests/inherit-container-2026-12-07/n14/`.

## 2. Random triangulations beyond the census

`sample_triangulations.py` has two samplers:

- **edge flips**: a Markov chain started at the circulant triangulation
  $C_n(1,2,3)$. It flips a uniformly random edge when the result is still
  simple with all degrees $\ge 3$. The proposal is symmetric, so the chain is
  uniform on vertex-labelled triangulations. Metropolis weights
  $e^{-\beta E}$ bias it, with $E$ = minimum degree (`mindeg`, $\beta > 0$
  favors low minimum degree) or $E = \sum_v \max(0, 6 - \deg v)$ (`curv`,
  $\beta > 0$ favors near-6-regular triangulations).
- **Delaunay**: $n$ uniform points on the flat torus $[0,1)^2$, periodic
  Delaunay triangulation; non-simple results are rejected and counted.

500 samples per row; selected rows of `results/sampling.md`:

| $n$ | sampler | mean min degree | min-degree histogram | degree-6 vertices | 6-regular |
|---|---|---|---|---|---|
| 13 | census (all 8,778,329) | 3.10 | 3: 89.8 %, 4: 10.1 %, 5: 0.1 % | 17.4 % | 2 graphs |
| 13 | flip, uniform | 3.11 | 3: 447, 4: 52, 5: 1 | 17.6 % | 0 |
| 13 | flip, `mindeg` $\beta=2$ | 3.01 | 3: 493, 4: 7 | 17.8 % | 0 |
| 13 | flip, `curv` $\beta=3$ | 4.81 | 3: 20, 4: 150, 5: 233, 6: 97 | 70.7 % | 19.4 % |
| 13 | Delaunay (332 rejected) | 4.09 | 3: 52, 4: 353, 5: 95 | 31.2 % | 0 |
| 30 | flip, uniform | 3.00 | 3: 500 | 12.1 % | 0 |
| 30 | flip, `curv` $\beta=3$ | 4.10 | 3: 89, 4: 276, 5: 131, 6: 4 | 65.0 % | 0.8 % |
| 30 | Delaunay | 3.75 | 3: 128, 4: 369, 5: 3 | 29.5 % | 0 |
| 52 | flip, uniform | 3.00 | 3: 500 | 11.8 % | 0 |
| 52 | flip, `curv` $\beta=3$ | 3.77 | 3: 161, 4: 292, 5: 47 | 63.6 % | 0 |
| 52 | Delaunay | 3.56 | 3: 220, 4: 280 | 29.7 % | 0 |

What this shows:

- At $n = 13$ the uniform flip chain reproduces the census statistics (mean
  minimum degree 3.11 against 3.10, degree-6 share 17.6 % against 17.4 %).
  That is a sanity check of the chain.
- Uniform random triangulations almost always have a degree-3 vertex, so
  biasing toward *low* minimum degree changes little. Such graphs are also
  the easy ones: a degree-3 vertex is always reducible (section 3).
- Delaunay samples are more regular than uniform ones (minimum degree 4 is
  typical, about 30 % of vertices have degree 6), but they are not 6-regular.
  Delaunay is a moderate bias toward high degree, not toward degree 6.
- To reach near-6-regular triangulations, which are the hard candidates, use
  `curv` with $\beta \approx 3$. Even that drifts back toward low degree as
  $n$ grows, so larger $\beta$ or a dedicated 6-regular generator is needed
  for $n \ge 30$.
- All 12,500 samples (up to $n = 52$) received all three colorings. The
  exact search was never needed, and every coloring passed the check in the
  script.

## 3. Could reducibility replace the search? (evidence, not proof)

`surftri` builds every torus triangulation from one of the 21 irreducible ones
by vertex splittings. The inverse is the contraction of an edge $uv$ in no
3-cycle other than its two faces. If every non-irreducible triangulation had a
*reducible* such edge, meaning every coloring of $G/uv$ extends to $G$, then
induction from the 21 irreducible triangulations would prove colorability
without search. `reducibility.py` tests this for each degree pair
$(\deg u, \deg v)$ against an adversary. The ring around $uv$ is the link
$x, p_1, \dots, p_a, y, q_1, \dots, q_b$. The adversary chooses its colors and
summarizes the outside by counts. CP-SAT then searches for a ring state from
which no extension exists.

- **Level 1, recolor only $u$ and $v$** (sound: "reducible" holds in every
  graph): for all three vectors, exactly the pairs with a degree-3 vertex,
  $(3, d)$ for $3 \le d \le 9$, are reducible. Every pair with both degrees
  $\ge 4$ is blocked. Example for $(0,0,0,3)$ and degrees $(4,4)$: ring
  $x, p_0, y, q_0$ colored $0, 2, 3, 2$, with $y$ already having three
  outside neighbors of color 3. Then $u$ can take only color 1, and $v$ then
  has no color left.
- **Level 2, also recolor the ring** (counterexample-guided refinement;
  assumes the ring is an induced cycle and lets a ring vertex take color $j$
  only if it has no outside neighbor of color $j$): every pair with
  $4 \le \deg u \le \deg v \le 6$ is still blocked for all three vectors. Each
  blocking state was confirmed by brute-force enumeration of all recolorings.

Reading. A local reduction at a single contractible edge does not work, even
allowing recoloring of the whole ring. The blocking states need ring vertices
with neighbors of every other color outside the configuration. That suggests
two directions for an actual proof. One is degree-labelled configurations, as
in the Four Color Theorem, where bounded ring degrees deny the adversary
these states. The other is global arguments, like the paper's proof of
$(0,0,0,3)$ via a shortest non-contractible cycle. In the census the
inheritance succeeds without any recoloring in about 99.5 % of the
splittings. So the blocking states are rare in practice, but they do occur
(about 0.5 % needed repair).

## Reproduce

```bash
make -C fastcolor dcfast && make -C surftri surftri surftri_dc
python fastcolor/benchmark.py --orders 7-12 --big 13 --sample 3000   # about 30 minutes
python fastcolor/sample_triangulations.py --orders 13,16,20,30,52 --samples 500 --census /tmp/t13.txt
python fastcolor/reducibility.py --maxdeg 9 --maxdeg2 6
```

`dcfast` reads `surftri -a` lines on standard input and prints, per graph and
defect vector, a token `<stage><coloring>`: `G` greedy, `W` previous graph,
`L` local search, `E` exact search. It prints `I` (proved non-colorable) or
`U` (undecided) otherwise. In the census pipeline (`run_census.py --method
fast|inherit`), `I` and `U` always go to the exact solver chosen with
`--solver`, so a non-colorability claim never rests on `dcfast` alone.
