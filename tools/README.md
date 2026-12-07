# split4 (J. Pastorek)

Generator of the simple triangulations of the torus **without a separating
triangle** (equivalently, the 4-connected ones), up to isomorphism of the
map including reflection. A triangle $abc$ is *separating* if deleting
$a, b, c$ disconnects the graph.

## Build and run

```bash
gcc -O3 -std=c99 tools/split4.c -o tools/split4
cd surftri                                 # genus1.alpha lives here
../tools/split4 11                         # count only (printed on stderr)
../tools/split4 16 count 0/128             # count part 0 of 128
../tools/split4 12 alpha > t12.txt         # surftri/plantri alphabetic lines
../tools/split4 16 code 0/128 > p0.bin     # headerless binary stream
```

The 21 irreducible torus triangulations are read from `$SPLIT4_ALPHA`, or
else from `tmp/surftri/genus1.alpha`, or else from `surftri/genus1.alpha`,
relative to the working directory. The file is Thom Sulanke's
`genus1.alpha`, identical to `surftri/genus1.alpha` in this repository.

The order range is $7 \le n \le 20$ (source limit `N`). Splitting into parts
is available for $n \ge 11$: the branches are numbered when they enter level
11 and selected by residue. For a complete result, run all residues
$0, \dots, \mathrm{mod}-1$ with the same modulus. Sanity checks: $n=7$ gives
$1$ and $n=11$ gives $9\,698$.

Binary stream (`code`): there is no header. Each record starts with the byte
$n$, followed by $n$ neighbour lists in rotation order. Vertices are numbered
from 1, and each list ends with a zero byte. On Windows, stdout is switched
to binary mode. The original version was Windows-only; this copy is portable
C99 and adds the `alpha` and `count` modes.

## Algorithm

```
for each irreducible base with at most n vertices:
    visit(base)

visit(G):
    at size 11, skip branches outside the chosen residue
    at the target size, count G and optionally write it
    otherwise, for each vertex v and each pair a, b of its neighbours:
        skip the pair if a, b are cyclically consecutive around v
        build H by splitting v along a, b; call the new edge e
        skip H if e is not in the canonical orbit of contractions
        skip H if the same key has already come from this parent
        visit(H)
```

1. **Before splitting.** The pair $a, b$ cuts the cycle of neighbours of $v$
   into two arcs. Both new vertices get $a$, $b$, the interior of their arc,
   and the edge between them. Each arc must have an interior neighbour. This
   leaves out the trivial splits and keeps the class without separating
   triangles.
2. **After splitting.** The new edge competes with the *legal* contractions.
   Edges are compared lexicographically by the pair (smaller degree, larger
   degree) of their end vertices. Worse pairs are skipped without the
   legality test. A better legal pair rejects $H$ at once.
3. **Legal contraction.** The ends $u, v$ must have exactly two common
   neighbours. For each edge $ij$ between an exclusive neighbour $i$ of $u$
   and an exclusive neighbour $j$ of $v$, the program tests whether $H$
   stays connected after deleting $u, v, i, j$. This detects new separating
   triangles without building the contracted graph.
4. **Ties in degree.** A rotation key rooted at the edge decides. A
   breadth-first search numbers the vertices following their rotations. The
   key is the minimum of the four codes given by the two directions of the
   edge and the two orientations of the rotation system.
5. **Before recursion.** The keys of accepted candidates are compared with
   the keys already accepted from the same parent. This removes equivalent
   results of different splits of the same map.

Edge-width and colourability play no part in the generator's decisions.

## Review and validation (this repository)

* **Nontrivial splits stay in the class.** Let $T$ have no separating
  triangle, and split $v$ into $v, z$ with both arcs non-empty. Every 3-cycle
  of the child through $v$ or $z$ is either one of the two new faces, or the
  image of a 3-cycle $vxy$ of $T$, with the same homotopy class: a face stays
  a face, and an essential cycle stays essential. Every 3-cycle avoiding
  $v, z$ is separating in the child if and only if it is in $T$ (see
  `fourconn/README.md`, Lemmas 2 and 3). Facial and essential triangles do
  not separate a torus triangulation, so the child has no separating
  triangle.
* **Legality test.** It is correct. In $T/uv$, the triangles through the
  merged vertex are either inherited from $u$ or $v$ (facial or essential,
  hence not separating) or new, coming from an edge $xy$ with $x$ exclusive
  to $u$ and $y$ exclusive to $v$. $T/uv$ minus such a triangle is
  $T - \{u, v, x, y\}$.
* **Canonicity.** The rooted key, minimised over both directions and both
  orientations, is a complete invariant of the map rooted at an edge
  (reflection included). So "accept iff the new edge has the minimum key
  among the legal edges of minimum degree-rank", together with removing
  duplicate keys among siblings, is a correct canonical construction path,
  *provided that every 4-connected triangulation other than the 21 bases has
  a legal contraction*.
* **Completeness assumption, checked.** `tools/check_reducible.c` builds
  $T/uv$ from scratch for every edge with two common neighbours and tests
  4-connectivity independently of split4. Every 4-connected toroidal
  triangulation with $n \le 17$ is irreducible or has a 4-connectivity-
  preserving contraction (482,638,809 graphs at $n = 16$ and
  3,699,372,970 at $n = 17$, 0 "stuck"). No
  theorem in the literature that guarantees this for all $n$ is cited here.
  D. Barnette, *Generating the 4-connected and strongly 4-connected
  triangulations on the torus and projective plane* (Discrete Math., 1990) is
  the relevant reference to check.
* **Agreement with the other generators** (`fourconn/compare_generators.py`):
  the same counts and the same isomorphism classes of maps (canonical codes)
  as `surftri_4c` and `surftri -m4` + filter for $n \le 13$, and the same
  counts at $n = 14$ (7,500,641) and $n = 16$ (482,638,809, all three
  generators; see `results/compare4c/summary.md`).

## Benchmarks (one core, $n = 14$, 7,500,641 maps)

| generator | time |
|---|---|
| `surftri_m4c -m4` (surftri's min-degree-4 generator + separating-triangle filter) | 14.5 s |
| `surftri_4c` (all triangulations, with pruning on separating triangles) | 120 s |
| `split4` | 136 s |

At $n = 13$ the times are 1.5 s, 11 s and 14 s. At $n = 16$ (CPU summed
over parts on PERUN): `surftri_m4c` 686 s, `split4` 8,366 s, `surftri_4c`
11,246 s. `surftri -m4` generates the
min-degree-4 triangulations directly, and only about 2–11 % of those
($n = 13$ to $17$) have a separating triangle, so filtering them is cheap.
