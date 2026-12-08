#!/usr/bin/env python3
"""Test the induced-matching conjecture on toroidal triangulations.

Conjecture (J. Pastorek et al.): every toroidal triangulation T has an
induced matching M with |M| <= 3 such that chi(T - V(M)) <= 4.

Reads graphs in surftri/plantri alphabetic format (`surftri -a n 1`, or
`surftri_4c -a n 1`) from stdin or files, one per line, and for each graph
finds an induced matching M of minimum size (0, 1, 2 or 3) such that
T - V(M) is 4-colourable.

  * |M| = 0 is tried first with a DSATUR backtracking 4-colouring.
  * Otherwise a SAT model (python-sat, CaDiCaL) is solved for k = 1, 2, 3:
      m_e  : edge e is in M           d_v : v is deleted (covered by M)
      x_vc : v gets colour c (c = 0..3)
      d_v <-> OR_{e ni v} m_e;  at most one m_e at each v      (matching)
      d_u & d_v -> m_uv for every edge uv                      (induced)
      sum m_e <= k                                             (size)
      -d_v -> OR_c x_vc;  -x_uc | -x_vc for every edge, colour (colouring)
  * If k = 3 is UNSAT, the graph is a counterexample.  It is re-checked by an
    independent brute force (all induced matchings of size <= 3, each with a
    DSATUR 4-colouring test) and logged.

Output (one line per graph, optionally gzip-compressed): a certificate
    <alpha line> TAB <M as u-v;u-v or -> TAB <colouring: digit per vertex, '.' if deleted>
or, for a counterexample,
    <alpha line> TAB COUNTEREXAMPLE TAB -
Vertices are 0-based in the order of the alpha line (a=0, b=1, ...).
A summary (JSON) with counts by minimum |M| goes to stderr / --summary.
Check certificates with verify_matching_certs.py.
"""
import argparse
import gzip
import json
import sys
import time
from itertools import combinations

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver


def parse_alpha(line):
    head, body = line.split(None, 1)
    n = int(head)
    adj = [set() for _ in range(n)]
    for i, nbrs in enumerate(body.strip().split(",")):
        for c in nbrs:
            j = ord(c) - 97
            adj[i].add(j)
            adj[j].add(i)
    edges = sorted({(min(i, j), max(i, j)) for i in range(n) for j in adj[i]})
    return n, adj, edges


def four_colour(n, adj, removed=frozenset(), k=4):
    """DSATUR backtracking. Returns colour list (-1 for removed) or None."""
    col = [-1] * n
    verts = [v for v in range(n) if v not in removed]
    if not verts:
        return col
    # saturation sets
    sat = [0] * n  # bitmask of colours used by neighbours
    uncol = set(verts)
    full = (1 << k) - 1

    def pick():
        best, bkey = None, None
        for v in uncol:
            s = bin(sat[v]).count("1")
            key = (s, len(adj[v]))
            if bkey is None or key > bkey:
                best, bkey = v, key
        return best

    def rec(maxc):
        if not uncol:
            return True
        v = pick()
        avail = ~sat[v] & full
        if avail == 0:
            return False
        uncol.discard(v)
        for c in range(min(k, maxc + 2)):  # symmetry: new colour at most maxc+1
            if not (avail >> c) & 1:
                continue
            col[v] = c
            changed = []
            for w in adj[v]:
                if w in uncol and not (sat[w] >> c) & 1:
                    sat[w] |= 1 << c
                    changed.append(w)
            if rec(max(maxc, c)):
                return True
            for w in changed:
                sat[w] &= ~(1 << c)
        col[v] = -1
        uncol.add(v)
        return False

    return col if rec(-1) else None


def sat_witness(n, adj, edges, kmax=3, mode="vertex"):
    """Smallest k <= kmax with a witness, via SAT. Returns (k, M, col) or None.

    mode "vertex": chi(T - V(M)) <= 4, M an induced matching   (default)
    mode "edge-induced": chi(T - E(M)) <= 4, M an induced matching
    mode "edge": chi(T - E(M)) <= 4, M any matching
    In the edge modes every vertex is coloured and only edges of M may be
    monochromatic."""
    if mode != "vertex":
        return sat_witness_edge(n, adj, edges, kmax, induced=(mode == "edge-induced"))
    pool = IDPool()
    m = {e: pool.id(("m", e)) for e in edges}
    d = [pool.id(("d", v)) for v in range(n)]
    x = [[pool.id(("x", v, c)) for c in range(4)] for v in range(n)]
    inc = [[] for _ in range(n)]
    for e in edges:
        inc[e[0]].append(m[e]); inc[e[1]].append(m[e])
    clauses = []
    for v in range(n):
        clauses.append([-d[v]] + inc[v])
        for a in inc[v]:
            clauses.append([-a, d[v]])
        for a, b in combinations(inc[v], 2):
            clauses.append([-a, -b])
        clauses.append([d[v]] + x[v])
    for (u, v) in edges:
        clauses.append([-d[u], -d[v], m[(u, v)]])
        for c in range(4):
            clauses.append([-x[u][c], -x[v][c]])
    for k in range(1, kmax + 1):
        card = CardEnc.atmost(lits=list(m.values()), bound=k, vpool=pool,
                              encoding=EncType.seqcounter)
        with Solver(name="cadical153", bootstrap_with=clauses + card.clauses) as s:
            if s.solve():
                model = set(l for l in s.get_model() if l > 0)
                M = [e for e in edges if m[e] in model]
                col = []
                for v in range(n):
                    if d[v] in model:
                        col.append(-1)
                    else:
                        col.append(next(c for c in range(4) if x[v][c] in model))
                return k, M, col
    return None


def sat_witness_edge(n, adj, edges, kmax, induced):
    pool = IDPool()
    m = {e: pool.id(("m", e)) for e in edges}
    d = [pool.id(("d", v)) for v in range(n)]
    x = [[pool.id(("x", v, c)) for c in range(4)] for v in range(n)]
    inc = [[] for _ in range(n)]
    for e in edges:
        inc[e[0]].append(m[e]); inc[e[1]].append(m[e])
    clauses = []
    for v in range(n):
        clauses.append([-d[v]] + inc[v])
        for a in inc[v]:
            clauses.append([-a, d[v]])
        for a, b in combinations(inc[v], 2):
            clauses.append([-a, -b])
        clauses.append(x[v])
    for (u, v) in edges:
        if induced:
            clauses.append([-d[u], -d[v], m[(u, v)]])
        for c in range(4):
            clauses.append([-x[u][c], -x[v][c], m[(u, v)]])
    for k in range(1, kmax + 1):
        card = CardEnc.atmost(lits=list(m.values()), bound=k, vpool=pool,
                              encoding=EncType.seqcounter)
        with Solver(name="cadical153", bootstrap_with=clauses + card.clauses) as s:
            if s.solve():
                model = set(l for l in s.get_model() if l > 0)
                M = [e for e in edges if m[e] in model]
                col = [next(c for c in range(4) if x[v][c] in model) for v in range(n)]
                return k, M, col
    return None


def induced_matchings(n, adj, edges, kmax=3):
    """All induced matchings of size 1..kmax (as lists of edges)."""
    def ok(M, e):
        S = {v for f in M for v in f}
        if e[0] in S or e[1] in S:
            return False
        return not any(w in S for v in e for w in adj[v])

    def rec(start, M):
        if M:
            yield list(M)
        if len(M) == kmax:
            return
        for i in range(start, len(edges)):
            if ok(M, edges[i]):
                M.append(edges[i])
                yield from rec(i + 1, M)
                M.pop()
    yield from rec(0, [])


def brute_force(n, adj, edges, kmax=3):
    for M in induced_matchings(n, adj, edges, kmax):
        rem = frozenset(v for e in M for v in e)
        col = four_colour(n, adj, rem)
        if col is not None:
            return len(M), M, col
    return None


def fmt(line, M, col):
    ms = ";".join(f"{u}-{v}" for u, v in M) if M else "-"
    cs = "".join("." if c < 0 else str(c) for c in col)
    return f"{line}\t{ms}\t{cs}\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="*", help="alpha files (default stdin)")
    ap.add_argument("-o", "--out", help="certificate file (.gz ok); default none")
    ap.add_argument("--counterexamples", default=None,
                    help="append counterexample lines here")
    ap.add_argument("--summary", default=None, help="write JSON summary here")
    ap.add_argument("--label", default="", help="label stored in the summary")
    ap.add_argument("--mode", default="vertex", choices=["vertex", "edge-induced", "edge"],
                    help="reading of T \\ M (default: vertex deletion, as confirmed by Jan)")
    a = ap.parse_args()

    out = None
    if a.out:
        out = gzip.open(a.out, "wt") if a.out.endswith(".gz") else open(a.out, "w")
    cex = open(a.counterexamples, "a") if a.counterexamples else None

    stats = {"label": a.label, "mode": a.mode, "graphs": 0, "by_min_M": {"0": 0, "1": 0, "2": 0, "3": 0},
             "counterexamples": 0, "by_n": {}}
    t0 = time.time()
    streams = [open(f) for f in a.inputs] if a.inputs else [sys.stdin]
    for st in streams:
        for raw in st:
            line = raw.strip()
            if not line or line[0] == ">":
                continue
            n, adj, edges = parse_alpha(line)
            stats["graphs"] += 1
            bn = stats["by_n"].setdefault(str(n), {"graphs": 0, "0": 0, "1": 0, "2": 0, "3": 0, "cex": 0})
            bn["graphs"] += 1
            col = four_colour(n, adj)
            if col is not None:
                res = (0, [], col)
            else:
                res = sat_witness(n, adj, edges, mode=a.mode)
                if res is None and a.mode == "vertex":
                    res = brute_force(n, adj, edges)  # independent re-check
                    if res is not None:
                        print(f"WARNING: SAT said no witness but brute force found one: {line}",
                              file=sys.stderr)
            if res is None:
                stats["counterexamples"] += 1
                bn["cex"] += 1
                if out: out.write(f"{line}\tCOUNTEREXAMPLE\t-\n")
                if cex: cex.write(line + "\n"); cex.flush()
                print(f"COUNTEREXAMPLE: {line}", file=sys.stderr)
                continue
            k, M, col = res
            stats["by_min_M"][str(k)] += 1
            bn[str(k)] += 1
            if out:
                out.write(fmt(line, M, col))
    stats["seconds"] = round(time.time() - t0, 2)
    if out: out.close()
    s = json.dumps(stats, indent=1)
    if a.summary:
        with open(a.summary, "w") as f:
            f.write(s + "\n")
    print(s, file=sys.stderr)


if __name__ == "__main__":
    main()
