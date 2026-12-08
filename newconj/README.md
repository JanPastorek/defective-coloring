# New conjectures on matching defects and $(0,0,a,b)$-colourings of toroidal triangulations

Thread: "Propose and test new conjectures", 8 Dec 2026. Every claim below carries a
status: **proved** (written proof, no computation), **computer-assisted**,
**computer-checked to $n$** (evidence only, not a proof), **disproved**, or **open**.

## Notation

$T$ is a simple triangulation of the torus on $n$ vertices. For a 4-colouring
$c:V(T)\to\{0,1,2,3\}$ (not necessarily proper) let $\operatorname{mono}(c)$ be its
set of monochromatic edges, and

$$
m(T)=\min\{\,|\operatorname{mono}(c)| : \operatorname{mono}(c)\text{ is a matching}\,\}.
$$

So $m(T)\le t$ iff $\chi(T-M)\le 4$ for a matching $M$ with $|M|\le t$; this is the
"edge reading" of `conjecture/README.md`. The **matching conjecture** is
$m(T)\le 3$ for every $T$. The census in this repository (not re-run here) checks it
for all $T$ with $n\le 15$ and all 4-connected $T$ with $n\le 19$.

$C_n^3=C_n(1,2,3)$ is the circulant on $\mathbb Z_n$ with $x\sim x\pm1,x\pm2,x\pm3$.
For $n\ge 7$ it is the 6-regular triangulation $T(1,n,2)$ (the quotient of the
triangular lattice by the lattice with basis $(n,0),(3,1)$); $C_7^3=K_7$ and
$C_{11}^3=T_{11}$.

## Ranked list

| # | statement | status |
|---|---|---|
| 1 | $m(C_n^3)=n \bmod 4$ for all $n\ge 7$; every 4-colouring of $C_n^3$ has $\ge n\bmod 4$ monochromatic edges | **proved** (and independently computer-assisted) |
| 2 | $T$ is $(0,0,1,1)$-colourable $\iff$ $T\not\supseteq K_7$; the same for $(0,0,0,2)$ | "$\Rightarrow$" **proved**; "$\Leftarrow$" **computer-checked**, all $T$, $n\le 13$ |
| 3 | $T$ 6-regular $\Rightarrow$ $m(T)=0$ if $\chi(T)\le4$, and $m(T)=n\bmod 4$ if $\chi(T)\ge5$ | **proved** for $T(1,n,2)$ (item 1); **computer-checked**, all 6-regular $T$, $n\le 44$ |
| 4 | $T$ 4-connected, $n$ even $\Rightarrow$ $m(T)\le 2$ | **computer-checked** $n\le 18$ (repository census); no counterexample in a targeted split search to $n\le 20$; false without 4-connectivity |
| 5 | edge-width $\ge4\Rightarrow m(T)\le 2$ | **disproved** (6-regular, $n=19$, edge-width 5, $m=3$) |
| 6 | "all defects in one class": $T$ has a 4-colouring whose monochromatic edges form a matching inside one colour class | **disproved** (three 4-connected $T$ with $n=8$); for 6-regular $T$ it holds except $K_7,T_{11}$ by Kolačkovská et al., Thm 5.6 (cited) |

### 1. Cube of a cycle: exact defect count (proved)

**Theorem 1.** Let $n\ge 7$ and $r=n\bmod 4\in\{0,1,2,3\}$.
(a) Every map $c:\mathbb Z_n\to\{0,1,2,3\}$ has at least $r$ monochromatic edges in $C_n^3$.
(b) There is such a $c$ whose monochromatic edges form a matching of exactly $r$ edges.
Hence $m(C_n^3)=r$.

*Proof of (a).* Let $k_i=|c^{-1}(i)|$ and $a_i=n-4k_i$. Then $a_i\equiv n\equiv r\pmod 4$
and $\sum_i a_i=4n-4\sum_i k_i=0$. If $k_i\ge1$, list the vertices of colour $i$ in
cyclic order and let $g_{i,1},\dots,g_{i,k_i}\ge1$ be the cyclic gaps between
consecutive ones; $\sum_j g_{i,j}=n$, so $a_i=\sum_j (g_{i,j}-4)$. Call a gap *short* if
$g_{i,j}\le 3$ and let $s_i$ be the number of short gaps of colour $i$. A short gap is a
pair of vertices of colour $i$ at cyclic distance at most $3$, hence a monochromatic
edge ($n\ge7$). Different short gaps give different edges (for $k_i=2$ the two gaps
have lengths $g$ and $n-g$, and at most one of them is $\le 3$ because $n\ge7$).
So $|\operatorname{mono}(c)|\ge\sum_i s_i$. Each gap contributes at least $-3$
to $a_i$ if it is short and at least $0$ otherwise, so $a_i\ge -3s_i$, that is,
$s_i\ge\lceil -a_i/3\rceil$ whenever $a_i<0$. (If $k_i=0$ then $a_i=n>0$.)

It remains to show: if $a_1,\dots,a_4\equiv r\pmod 4$ with $r\ne0$ and $\sum a_i=0$, then
$F:=\sum_{a_i<0}\lceil |a_i|/3\rceil\ge r$. No $a_i$ is $0$. Let $N=\{i:a_i<0\}$ and
$P=\{i:a_i>0\}$; both are non-empty, each positive $a_i$ is $\ge r$, each negative one
has $|a_i|\equiv 4-r\pmod 4$, and $\sum_N|a_i|=\sum_P a_i\ge r|P|$.

* $r=1$: $|N|\ge1$, so $F\ge1$.
* $r=2$: if $|N|\ge2$ then $F\ge2$. If $|N|=1$ then $|a_i|\ge 2\cdot3=6$ and $F\ge 2$.
* $r=3$: $|a_i|\equiv1\pmod 4$. If $|N|=3$, $F\ge3$. If $|N|=1$, $|a_i|\ge 9$ and
  $F\ge3$. If $|N|=2$, the two values $x,y\equiv1\pmod 4$ satisfy $x+y\ge 6$ and
  $x+y\equiv 2\pmod 4$. If $x+y=6$ then $\{x,y\}=\{1,5\}$ and $F=1+2=3$; if $x+y\ge10$,
  $F\ge (x+y)/3>3$.

So $|\operatorname{mono}(c)|\ge F\ge r$ when $r\neq 0$, and trivially when $r=0$. $\square$

*Proof of (b).* Write $n=4q+r$. If $q\ge r$, take the cyclic word $B_0\,s_0\,B_1\,s_1\cdots B_{q-1}\,s_{q-1}$,
where every block $B_b$ is $0\,1\,2\,3$, and $s_b$ is one extra letter $0$ for $b<r$ and
empty for $b\ge r$. Its length is $n$. Consecutive occurrences of colour $0$ are at
cyclic distance $4$, except that each $s_b$ is followed at distance $1$ by the first
letter of $B_{b+1}$ (indices mod $q$). Consecutive occurrences of colours $1,2,3$ are at
distance $4$ or $5$. So the only pairs of equal colour at distance $\le 3$ are the $r$
pairs $\{s_b,\text{first letter of }B_{b+1}\}$; any two of them are at least $5$ apart,
so they form a matching. The only $n\ge7$ with $q<r$ are $n=7,11$; there $m=3$ is
witnessed by $0011223$ ($K_7$) and $11220331023$ ($C_{11}^3$), checked in the script. $\square$

**Computer-assisted cross-check** (`newconj/cube_cycle_automaton.py`, exits non-zero
on any failure). A colouring of $C_n^3$ with a monochromatic matching, $n\ge7$, is a
closed walk of length $n$ in a 512-state automaton (colours of the last three
vertices and "already matched" flags). Dijkstra on states $\times\mathbb Z_4$ gives, for
every state, the least weight of a closed walk of each length residue; the program
checks it is $\ge$ the residue (lower bound for every $n$), and checks the witnesses of
(b) for $7\le n\le 399$. Failure controls, each observed to exit 1: `plus-one` (demand
residue $+1$), `window2` (replace $C_n^3$ by $C_n^2$), `bad-witness` (recolour one vertex).

**Corollary 2 (proved).** For every $n\equiv 3\pmod 4$, $n\ge7$, $C_n^3$ is a 6-connected
toroidal triangulation with $m=3$. So the bound $3$ in the matching conjecture, if true,
is attained for infinitely many $n$, also within 4-connected triangulations.
(6-connectivity, $n\ge8$: a vertex cut of $C_n^3$ must contain two disjoint runs of $3$
consecutive vertices.) Before this, the repository knew 39 graphs with $m=3$ among
4-connected ones, all with $n\le19$.

*Not claimed:* a lower bound for other 6-regular triangulations; the argument uses
that every 4 cyclically consecutive vertices form a $K_4$.

### 2. $K_7$ characterises $(0,0,1,1)$ and $(0,0,0,2)$ (conjecture)

**Conjecture 2.** For a toroidal triangulation $T$ the following are equivalent:
(i) $T$ has no $K_7$ subgraph; (ii) $T$ is $(0,0,1,1)$-colourable; (iii) $T$ is
$(0,0,0,2)$-colourable.

*Proved part: (ii) $\Rightarrow$ (i) and (iii) $\Rightarrow$ (i).* In $K_7$, an independent
set has $1$ vertex, a set inducing maximum degree $\le1$ has $\le2$ vertices, and one
inducing maximum degree $\le2$ has $\le3$. So a $(0,0,1,1)$-colouring covers at most
$1+1+2+2=6$ and a $(0,0,0,2)$-colouring at most $1+1+1+3=6$ of its $7$ vertices.

*Remark (proved).* If $T\supseteq K_7$ then the edge-width of $T$ is $3$: the $K_7$
subgraph is embedded cellularly (it is not planar), so by Euler's formula it is a
triangulation of the torus with a non-contractible triangle, and that triangle is
non-contractible in $T$. Hence Conjecture 2 implies that every toroidal triangulation of
edge-width $\ge4$ is $(0,0,1,1)$- and $(0,0,0,2)$-colourable.

*Evidence* (`newconj/defect.py`, SAT with CaDiCaL, each witness colouring re-checked
in the program): all toroidal triangulations from `surftri`, $7\le n\le 13$
(9,423,921 graphs; $n=13$ in 64 `res/mod` parts by `run_n13_parts.sh`, totals 8,778,329 per vector). The non-colourable ones are exactly those containing $K_7$:
1, 1, 5, 28, 212, 1505, 11220 for $n=7,\dots,13$, for both vectors. These are the same numbers
as the $K_7$-containing counterexamples of the vertex reading in `results/summary.md`.
Failure control: $(0,0,0,1)$ has 45 non-colourable $K_7$-free graphs at $n=9$, so the
pipeline does report $K_7$-free failures when they exist.

*Context (cited, read through a fetch tool's extraction of the arXiv HTML, not in full).*
Kolačkovská, Maceková, Soták, Švecová, *Improper coloring of toroidal graphs*,
arXiv:2509.15870 (2025): $K_7$ is neither $(0,0,1,1)$- nor $(0,0,0,2)$-colourable;
Question 6.3 asks for optimal $a,b$ with every toroidal graph $(0,0,a,b)$-colourable;
Conjecture 6.1 is $(0,0,0,3)$; $(1,1,1,1)$ is stated as open. Conjecture 2 is a
proposed answer to Question 6.3 on $K_7$-free triangulations.
*Not claimed:* Conjecture 2 for toroidal graphs that are not triangulations
(adding edges can create a $K_7$).

### 3. 6-regular triangulations: $m=n\bmod 4$ (conjecture)

**Conjecture 3.** If $T$ is a 6-regular toroidal triangulation, then $m(T)=0$ when
$\chi(T)\le 4$ and $m(T)=n\bmod 4$ when $\chi(T)\ge 5$. In particular $m(T)\le 3$, and
$m(T)=3$ iff $\chi(T)\ge5$ and $n\equiv 3\pmod 4$.

*Evidence* (`newconj/sixreg.py`, `newconj/sixreg_m.py`, output
`newconj/results/sixreg_n7_44.txt`): every 6-regular triangulation with $7\le n\le 44$
(240 maps, as quotients $\mathbb Z^2/L$ up to the 12 lattice symmetries, edge-width
$\ge3$), with $\chi$ and $m$ computed exactly by SAT: 240 agree, 0 disagree. The
generator's counts match the 6-regular graphs in the `surftri` census for $n\le 12$
(1, 1, 2, 1, 1, 4). The 5-chromatic ones include edge-widths up to $7$
($n=37$, $m=1$). With $\chi\ge5$ and edge-width $\ge4$ there is one map with $m=3$:
$n=19$, edge-width $5$ (item 5).
Proved for $T(1,n,2)=C_n^3$ (Theorem 1). Combined with the 4-colourability
characterisation of Collins–Hutchinson, Yeh–Zhu and Sankarnarayanan (arXiv:2106.01037,
read through a fetch tool's extraction), the conjecture would give $m(T)$ explicitly for
every 6-regular $T$.
Consistent with Kolačkovská et al., Thm 5.6 (6-regular toroidal graphs other than
$K_7,T_{11}$ are $(0,0,0,1)$-colourable): in our table the one-class minimum exists for
all maps except $n=7,11$ and always equals $m$.

### 4. Even order and 4-connectivity (conjecture)

**Conjecture 4.** Every 4-connected toroidal triangulation with an even number of
vertices has $m(T)\le2$.

*Evidence.* Repository census (`results/summary.md`, `results/m4c_summary.md`; not
re-run here): the 4-connected $T$ with $m=3$ number 1, 0, 0, 0, 1, 0, 5, 0, 2, 0, 6, 0, 24
for $n=7,\dots,19$; none at even $n\le 18$. Targeted search
(`newconj/split_search.py`): every non-trivial vertex split of each of the 39 known
4-connected graphs with $m=3$ (7,137 graphs, even $n\le20$, 4-connected by the
splitting lemma in `tools/README.md`); none has $m=3$. Theorem 1 is consistent: $C_n^3$
has $m=3$ only for odd $n$.
4-connectivity is needed: $K_7$ plus a degree-3 vertex ($n=8$) has $m=3$, and the census
has $K_7$-free graphs with $m=3$ at $n=12$ and $14$.
*Not claimed:* any mechanism; no proof is attempted.

### 5. Edge-width $\ge4$ does not force $m\le 2$ (disproved)

The 6-regular quotient with lattice basis $(19,0),(8,1)$ (the circulant
$C_{19}(1,7,8)$; graph 30 of `results/extremal/all_M3_4c_props.tsv`) has $n=19$,
edge-width $5$, $\chi=5$ and $m=3$ (SAT, `sixreg_n7_44.txt`). Up to $n=44$ it is the
only 6-regular map with edge-width $\ge4$ and $m=3$.
Open: does edge-width $\ge 6$ force $m(T)\le2$?

### 6. One colour class (disproved)

"$T$ has a 4-colouring whose monochromatic edges form a matching contained in one colour
class" (with or without $|M|\le3$) fails for $K_7$ and for three 4-connected
triangulations with $n=8$. Over all triangulations with $n\le10$ the number of failures
(4, 50, 646 for $n=8,9,10$) equals the number of counterexamples of the "contract"
(induced-matching) reading. Monochromatic edges inside one class always form an induced
matching (an edge between two of them would itself be monochromatic), so one class
$\Rightarrow$ induced. Whether the converse holds is open; the counts agree for $n\le10$.

## Files

| file | content |
|---|---|
| `mtool.py` | SAT computation of $m(T)$ and of the one-class version |
| `defect.py` | SAT test of $(d_1,\dots,d_4)$-colourability, $K_7$ test, witness re-check |
| `run_file.py` | parallel driver for `mtool.py` on a file of alpha lines |
| `cube_cycle_automaton.py` | computer-assisted check of Theorem 1, with failure controls |
| `sixreg.py`, `sixreg_m.py` | 6-regular triangulations as lattice quotients; $\chi$, $m$ |
| `split_search.py` | vertex splits of given rotation systems, test $m\le2$ |
| `results/` | outputs quoted above |

Requirements: `python-sat`, `networkx`. Cross-check: `run_file.py` reproduces the edge
reading counts of the census for $n=9,10$ (6/54/47/5 and 165/1218/698/28).

All checks were run in one session by one AI assistant (Claude); none has been read by a
separate session yet. Nothing here is peer reviewed.
