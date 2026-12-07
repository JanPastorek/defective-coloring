# Computational section: text to use in the paper

Everything numeric below comes from `paper/generated/`, which
`census/make_tables.py` writes from the archived manifests. Do not type any of
these numbers by hand.

## 0–1 feasibility formulation (replaces "CSP system"; review item 12)

Let $[k] = \{1,\dots,k\}$. For a graph $G$ and a defect vector
$(d_1,\dots,d_k)$ introduce $x_{v,i} \in \{0,1\}$ for $v \in V(G)$ and
$i \in [k]$, and consider

$$
\sum_{i=1}^{k} x_{v,i} = 1 \quad (v \in V), \qquad
\sum_{u \in N(v)} x_{u,i} \le d_i + \deg(v)\,(1 - x_{v,i}) \quad (v \in V,\ i \in [k]).
$$

**Proposition.** $G$ is $(d_1,\dots,d_k)$-colorable if and only if this system
has a 0–1 solution.

*Proof.* Given a coloring $\varphi$, put $x_{v,i} = 1$ exactly when
$\varphi(v) = i$. If $x_{v,i} = 1$, the second inequality reads
$|N(v) \cap \varphi^{-1}(i)| \le d_i$, which is the defect condition at $v$;
if $x_{v,i} = 0$, the left-hand side is at most $\deg(v)$, which is at most the
right-hand side. Conversely, a solution defines $\varphi(v)$ as the unique $i$
with $x_{v,i} = 1$, and the inequality with that $i$ says that $v$ has at most
$d_i$ neighbours of color $i$. $\square$

## Solver description (replaces "default CP-SAT configuration")

> Each instance was solved with CP-SAT [ortools_cpsat] (version from
> `paper/generated/ortools_citation.bib`) using one search worker and a time
> limit of 30 s; instances that ended without a decision were rerun with a
> limit of 600 s. Every coloring found was checked by an independent program
> that does not use the solver.

Adjust the two limits if `summary.json` lists different values.

## Statement (replaces Theorem 5.2; review item 13)

Use `\input{generated/computational_proposition.tex}` and
`\input{generated/census_table.tex}`. The proposition is restricted to the
`surftri` census and to the largest order $n_0$ certified for every vector,
and it adds the consequence for subgraphs. Keep the existing remark that a
toroidal graph need not be a spanning subgraph of a simple toroidal
triangulation.

## Reproducibility paragraph

> The triangulations were generated with `surftri` 0.989 using
> `surftri -a n 1 res/mod`. The code, the per-shard manifests (input SHA-256,
> status counts, timings, software versions) and the verification reports are
> available at https://github.com/JanPastorek/defective-coloring; the
> coloring certificates are archived at [Zenodo DOI].
