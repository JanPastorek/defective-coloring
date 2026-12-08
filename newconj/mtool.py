"""Exact (SAT) computation of matching-defect parameters of a graph.

m(G, k)        : least |M| over 4-colourings (k colours) whose monochromatic
                 edges form a matching M (None if > cap).
m1(G, k)       : same, but all monochromatic edges must lie in colour class 0
                 ("one-class" / (t,0,0,0) matching version).
Solved by incremental SAT (CaDiCaL via python-sat) for t = 0, 1, ..., cap.
"""
import sys, itertools
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool


def parse_alpha(line):
    parts = line.split()
    rows = parts[1] if len(parts) > 1 and parts[0].isdigit() else parts[0]
    rows = rows.split(',')
    n = len(rows)
    adj = [set() for _ in range(n)]
    for i, r in enumerate(rows):
        for ch in r:
            j = ord(ch) - 97
            adj[i].add(j); adj[j].add(i)
    edges = sorted({(min(i, j), max(i, j)) for i in range(n) for j in adj[i]})
    return n, edges


def build(n, edges, k, one_class, t):
    pool = IDPool()
    x = lambda v, c: pool.id(('x', v, c))
    y = lambda e: pool.id(('y', e))
    cl = []
    for v in range(n):
        cl.append([x(v, c) for c in range(k)])
        for a, b in itertools.combinations(range(k), 2):
            cl.append([-x(v, a), -x(v, b)])
    inc = [[] for _ in range(n)]
    for idx, (u, v) in enumerate(edges):
        for c in range(k):
            if one_class and c != 0:
                cl.append([-x(u, c), -x(v, c)])
            else:
                cl.append([-x(u, c), -x(v, c), y(idx)])
        inc[u].append(idx); inc[v].append(idx)
    for v in range(n):  # matching
        for a, b in itertools.combinations(inc[v], 2):
            cl.append([-y(a), -y(b)])
    if one_class or True:
        cl.append([x(0, 0)] if False else [])  # placeholder, removed below
    cl = [c for c in cl if c]
    ys = [y(i) for i in range(len(edges))]
    card = CardEnc.atmost(lits=ys, bound=t, vpool=pool, encoding=EncType.seqcounter)
    cl += card.clauses
    return cl, x


def solve(n, edges, k=4, one_class=False, t=3):
    cl, x = build(n, edges, k, one_class, t)
    with Cadical153(bootstrap_with=cl) as s:
        if not s.solve():
            return None
        model = set(l for l in s.get_model() if l > 0)
    col = [next(c for c in range(k) if x(v, c) in model) for v in range(n)]
    return col


def check(n, edges, col, one_class, t):
    mono = [(u, v) for u, v in edges if col[u] == col[v]]
    vs = [w for e in mono for w in e]
    assert len(vs) == len(set(vs)), 'not a matching'
    assert len(mono) <= t
    if one_class:
        assert all(col[u] == 0 for u, v in mono)
    return mono


def minimum(n, edges, k=4, one_class=False, cap=3):
    for t in range(cap + 1):
        col = solve(n, edges, k, one_class, t)
        if col is not None:
            mono = check(n, edges, col, one_class, t)
            assert len(mono) == t or t == 0 or True
            return len(mono), col
    return None, None


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--k', type=int, default=4)
    ap.add_argument('--one-class', action='store_true')
    ap.add_argument('--cap', type=int, default=3)
    a = ap.parse_args()
    for line in sys.stdin:
        if not line.strip():
            continue
        n, E = parse_alpha(line)
        m, col = minimum(n, E, a.k, a.one_class, a.cap)
        print(m if m is not None else f'>{a.cap}', ''.join(map(str, col)) if col else '-', line.strip(), sep='\t')
