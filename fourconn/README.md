# 4-connected toroidal triangulations (`surftri_4c`)

`surftri_4c` is `surftri` built with the plugin `surftri/plugin_4conn.c`. It
outputs exactly the triangulations of the torus that are **4-connected**,
which (for $n \ge 5$) are the ones with no separating triangle and force
minimum degree at least $4$. It prunes the generation tree where that is
provably sound.

```bash
cd surftri
make surftri surftri_4c
./surftri_4c -a 12 1          > ../t4c_n12.txt    # alphabetic output
./surftri_4c -u 14 1 3/16                         # count part 3 of 16
```

All usual `surftri` switches work, including `res/mod` splitting. Two plugin
details:

* `-Z` turns the pruning of internal nodes off. Only the leaf test stays
  (and $E_3$ at the last level is still skipped, since it always creates a
  degree-3 vertex). It is meant for cross-checks.
* At the end, the plugin prints how many nodes it rejected on each level, and
  how many outputs a $\le 3$-vertex cut rejected that was *not* a separating
  triangle. The last number is expected to stay $0$ (see below).

The changes to `surftri.c` are three hooks in `scansimple()`
(`PRE_EXTEND_OK`, `PRE_CANON_OK`, and the existing `PRE_FILTER_SIMPLE`). They
default to no-ops, so plain `surftri` behaves exactly as before.

## Definitions

$T$ is a simplicial triangulation of the torus (what `surftri n 1` emits). A
*separating triangle* is a 3-cycle $\{a,b,c\}$ such that $T - \{a,b,c\}$ is
disconnected. A separating triangle is a 3-vertex cut, so a triangulation
with one is not 4-connected.

`surftri` builds every triangulation from an irreducible one (for the torus,
the 21 irreducible triangulations with $7$ to $10$ vertices) through a
canonical sequence of *vertex splittings*. Each extension $E_k$ adds one new
vertex $x$ of degree $k$, and contracting the edge $xu$ gives back the parent.
Here $u$ is the start of the extension edge, and for $E_4$ the other end $w$
of the deleted edge works too. The descendants of a node at level $n'$ are
therefore obtained from it by exactly $r = N - n'$ splittings, where $N$ is
the target order.

## Why pruning at *every* separating triangle is not sound

A splitting can destroy a separating triangle. If $v$ lies on the triangle
$vyz$, and the split sends $y$ to one copy of $v$ and $z$ to the other, the
triangle becomes a 4-cycle. On the sphere, for example, the octahedron is
4-connected, but every edge contraction of it gives the 5-vertex bipyramid,
which has separating triangles. So a node that has a separating triangle can
still have 4-connected descendants. Dropping all such nodes would lose
graphs. On the torus at $n=13$, the run with pruning on still expands
$605\,496 - 110\,641$ of the $605\,496$ nodes at level $12$, and only
$96\,049$ of those are 4-connected.

## What is pruned, and why it is sound

**Lemma 1 (facial triangles never separate).** Let $abc$ be a face. The link
of $a$ is a cycle through $b$ and $c$, so it minus $\{b,c\}$ is a path $P_a$,
and similarly for $P_b$ and $P_c$. The face across $ab$ has an apex in both
$P_a$ and $P_b$. The same holds for $bc$ and $ca$. So
$P_a \cup P_b \cup P_c = N(\{a,b,c\}) \setminus \{a,b,c\}$ lies in one
component of $T - \{a,b,c\}$. Any other component would have no neighbour in
$\{a,b,c\}$, so $T$ would be disconnected, which is impossible. Hence only
non-facial 3-cycles are tested.

**Lemma 2 (survival).** Let $T'$ be obtained from $T$ by splitting $v$ into
$v$ and a new vertex $x$. If $\Delta$ is a separating triangle of $T$ with
$v \notin \Delta$, then $\Delta$ is a separating triangle of $T'$.
*Proof.* $v$ and $x$ are adjacent, and $N_{T'}(v) \cup N_{T'}(x) =
N_T(v) \cup \{v, x\}$. The component of $T - \Delta$ that contains $v$
becomes that component plus $x$, and it is still connected. All other
components are unchanged, and no new edge joins two components.

**Lemma 3 (no change away from the split).** In the same situation, a
triangle $\Delta$ with $\Delta \cap \{v, x\} = \emptyset$ is separating in
$T'$ iff it is separating in $T$. One direction is Lemma 2. For the other,
contract $vx$, which lies inside one component of $T' - \Delta$.

**Pruning rule (internal nodes, `fc_keep`).** Let $\mathcal S$ be the set of
separating triangles of a node at level $n' = N - r$. A splitting destroys
only triangles that contain the split vertex. An original vertex keeps its
number after it is split, and new vertices are never on an original triangle.
So after $r$ splittings, every triangle of $\mathcal S$ that avoids the at
most $r$ original vertices that were split survives (Lemma 2). If no set of
$r$ vertices meets every triangle of $\mathcal S$ (that is, the minimum
hitting set is larger than $r$), then every descendant at level $N$ has a
separating triangle, and the node is pruned. The hitting-set test is exact,
and it runs for $r \le 6$. For $r = 1$, the node also stores
$H = \bigcap \mathcal S$, the vertices that a 4-connected child could split.

**Last level (`fc_ext_ok`, `fc_leaf_ok`).**
* An extension is skipped before it is made if it is $E_3$ (the child has a
  degree-3 vertex whose link is a separating triangle), or if neither split
  vertex ($u$, or $w$ for $E_4$) lies in $H$. In the latter case some
  separating triangle of the parent avoids the split vertex and survives by
  Lemma 2.
* For each remaining child, before `canon()`: by Lemma 3 it is enough to test
  the separating triangles through the split vertex and through $x$.

**Output (`fc_output_ok`, after `canon()`).** Every graph that is about to
be written is tested from scratch for vertex cuts of size $1$, $2$ and $3$
(BFS on $T - S$ for every $|S| \le 3$). So the output is exactly the
4-connected triangulations, whether or not "4-connected iff no separating
triangle" holds on the torus. The counter of outputs rejected by a cut that
is not a separating triangle has been $0$ in every run so far.

Every test is a deterministic function of the graph, so `res/mod` splitting
still partitions the output.

## Validation

`fourconn/validate_counts.py` runs the **unmodified** `surftri -a n 1`,
keeps the graphs whose vertex connectivity (computed by `igraph`) is $\ge 4$,
and compares the result with `surftri_4c -a n 1`. It checks that the counts
are equal, that every `surftri_4c` graph has connectivity $\ge 4$, and, for
$n \le 11$, that the two lists are equal as multisets of canonical codes of
the embedded graphs. A canonical code is the minimum BFS code over all darts
and both orientations, the plantri convention. The script was itself checked
on random relabellings and mirror images. Line-by-line equality is not
expected: surftri writes each graph by BFS from `firstedge[0]`, which depends
on which extensions were tried and undone at the node.

```bash
cd fourconn
python3 validate_counts.py 7 8 9 10 11 12 --mod 4      # parts 0..3 compared separately
```

Results so far (all match, also part by part with `mod 4` or `mod 8`):

| $n$ | all toroidal triangulations | 4-connected (`igraph` filter) | `surftri_4c` |
|---|---|---|---|
| 7 | 1 | 1 | 1 |
| 8 | 7 | 6 | 6 |
| 9 | 112 | 75 | 75 |
| 10 | 2109 | 886 | 886 |
| 11 | 37867 | 9698 | 9698 |
| 12 | 605496 | 96049 | 96049 |
| 13 | 8778329 | 875999 | 875999 |

Counts for larger $n$ are in `results/` (see `conjecture/README.md`).

## Performance, and how high the census can go

The leaf level dominates the cost. About $50$ children of each 4-connected
parent go through `canon()` (at $n=13$: $4.85$ million children of
$96\,049$ parents, of which $875\,999$ are accepted), and that work cannot be avoided without a
different canonical parent rule. Pruning removes almost all of the work below
parents that have separating triangles. Per level, `surftri_4c` costs about
the same as plain `surftri` (about $1.1\times$ at $n=13$) and writes roughly
$10\times$ fewer graphs, so all later per-graph work (colouring and SAT
checks) shrinks by that factor.

Going much further would need generation inside the class of 4-connected
triangulations, starting from the minimal 4-connected toroidal triangulations
(the torus analogue of plantri's `-c4` sphere generator). That list is not
part of the surftri distribution and would have to be determined first.
