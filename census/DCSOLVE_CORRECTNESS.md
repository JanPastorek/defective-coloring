# Why `dcsolve.c` is correct

Status: a written argument for the **algorithm**, plus tests for the **code**.
No program proves that the C code implements the algorithm. That gap is covered
by the tests and the mutation check in `BENCHMARK.md`.

## What the census needs from the solver

For the census only FEASIBLE answers matter, and every coloring the solver
returns is checked again by `verify_certificates.py`. That checker is short,
uses only the standard library and shares no code with the solver. So a wrong
solver could make an order fail to certify, but it cannot make a false
"every graph is colorable" claim certify. The argument below is needed only
when a run reports INFEASIBLE, and for the claim that the solver agrees with
CP-SAT.

## Setting

$G$ is a graph and $d_1,\dots,d_k \ge 0$. A partial coloring $\sigma$ is
*consistent* if every colored vertex $v$ has at most $d_{\sigma(v)}$ colored
neighbors of its own color. Colors $i$ and $j$ are *equivalent* if
$d_i = d_j$. Each equivalence class is ordered by color index.

At a node with partial coloring $\sigma$, color $c$ is **admissible** for an
uncolored vertex $w$ if

1. (defect at $w$) $w$ has at most $d_c$ neighbors colored $c$ in $\sigma$;
2. (defect at neighbors) every neighbor $u$ of $w$ with $\sigma(u) = c$ has at
   most $d_c - 1$ neighbors colored $c$ in $\sigma$;
3. (symmetry) the color just before $c$ in its class is used by $\sigma$, or
   $c$ is first in its class.

The search picks an uncolored vertex $w$, returns "no" at once if some uncolored
vertex has no admissible color, and otherwise tries every admissible color of
$w$ in turn.

## Invariants

**(I1) Every node is consistent.** Assigning an admissible color $c$ to $w$
keeps consistency. The count at $w$ is at most $d_c$ by rule 1. Each neighbor
$u$ colored $c$ gains one, so it stays at most $d_c$ by rule 2. Other counts
are unchanged.

**(I2) Within each class, the used colors form an initial segment.** Rule 3
introduces a new color only right after its predecessor. Backtracking undoes
assignments in reverse order, so a predecessor cannot become unused while a
later color is still in use.

## Soundness

When all vertices are colored, (I1) says the coloring is a
$(d_1,\dots,d_k)$-coloring. So FEASIBLE answers are correct, and the
certificate checker confirms each one anyway.

## Completeness

**Claim.** Let $\sigma$ be the partial coloring at a node. If some
$(d_1,\dots,d_k)$-coloring $\varphi$ extends $\sigma$, then the search below
that node finds a coloring.

*Swap lemma.* Let $\varphi$ extend $\sigma$ and let $w$ be uncolored in
$\sigma$. Then some $(d_1,\dots,d_k)$-coloring $\varphi'$ extends $\sigma$ and
$\varphi'(w)$ is admissible for $w$ at $\sigma$.

*Proof.* Let $c = \varphi(w)$. Rules 1 and 2 hold for $c$: the
same-color counts in $\sigma$ are at most those in $\varphi$, and $\varphi$
satisfies the defect bounds. (Rule 2: a neighbor $u$ with $\sigma(u) = c$ has
$w$ as a $c$-neighbor in $\varphi$ in addition to its $c$-neighbors in
$\sigma$.) If rule 3 holds, take $\varphi' = \varphi$. Otherwise $c$ is unused
in $\sigma$, and by (I2) so is every later color of its class. Let $c^*$ be
the first color of the class that is unused in $\sigma$; by (I2) it satisfies
rule 3, and $c^*$ comes before $c$. Let $\varphi'$ be $\varphi$ with $c$ and
$c^*$ exchanged. Neither color occurs in $\sigma$, so $\varphi'$ still extends
$\sigma$. Since $d_c = d_{c^*}$, $\varphi'$ is a
$(d_1,\dots,d_k)$-coloring. Now $\varphi'(w) = c^*$ satisfies rule 3, and
rules 1 and 2 by the argument above. $\square$

*Proof of the claim*, by induction on the number of uncolored vertices. If
there are none, the node returns the coloring. Otherwise:

- No uncolored vertex is dead: by the swap lemma each one has an admissible
  color. So the dead-vertex test does not cut this node.
- For the chosen $w$, the swap lemma gives $\varphi'$ extending $\sigma$ with
  $\varphi'(w) = c$ admissible. The search tries $c$; the child
  $\sigma \cup \{w \mapsto c\}$ is extended by $\varphi'$ and has one
  uncolored vertex fewer, so by induction the search finds a coloring below
  it (or an earlier sibling already did).

How $w$ is chosen (fewest admissible colors) does not matter for this
argument. $\square$

Applied at the root ($\sigma$ empty), the claim gives: if $G$ is
$(d_1,\dots,d_k)$-colorable, the solver returns FEASIBLE. With no node limit,
the search tree is finite, so the solver always stops, and INFEASIBLE is
correct. With a node limit the solver may stop early; it then returns UNKNOWN,
which is never read as infeasible.

## What connects this to the code

| rule | code (`dcsolve.c`) |
|---|---|
| rule 1 | `if (s->cnt[v][c] > s->d[c]) return 0;` |
| rule 2 | `if (s->col[u] == c && s->cnt[u][c] + 1 > s->d[c]) return 0;` |
| rule 3 | `if (s->grp_prev[c] >= 0 && s->used[s->grp_prev[c]] == 0) return 0;` and `grp_prev[c]` = the closest earlier color with equal defect |
| dead vertex | `if (a == 0) return 0;` |
| counts | `assign` / `unassign` change `cnt[u][c]` for every neighbor and `used[c]` |

Evidence that the code matches the algorithm (`BENCHMARK.md`). These are
tests, not proofs:

- It gives the same status as CP-SAT on every $n \le 9$ triangulation for seven
  vectors (CI), and on all 2109 triangulations with $n = 10$ for six vectors,
  1924 of them non-colorable.
- $K_7$ comes out INFEASIBLE for $(0,0,1,1)$ and $(0,0,0,2)$.
- All seven single-line mutations tried were caught.
