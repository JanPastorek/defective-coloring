"""(d_1,...,d_k)-coloring as SAT, with value-symmetry breaking (benchmark baseline).

Variables x[v][i] (vertex v has colour i).  Clauses:
  * every vertex has exactly one colour;
  * d_i = 0:  not x[v][i] or not x[u][i] for every edge uv;
  * d_i > 0:  x[v][i] -> at most d_i of {x[u][i] : u in N(v)}, encoded with a
    sequential counter whose clauses all carry the literal not x[v][i].
Symmetry breaking: colours with equal defect are interchangeable.  Order the
vertices by decreasing degree as v_0, v_1, ...; within a class c_1 < c_2 < ...
of interchangeable colours, vertex v_t may use only c_1, ..., c_{t+1}.  Any
coloring can be permuted within each class so that the classes' colours are
used for the first time in increasing order, so this keeps a solution if one
exists.
"""
from __future__ import annotations

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver


def color_sat(adj, defects, solver="cd195"):
    n, k = len(adj), len(defects)
    pool = IDPool()
    x = [[pool.id(("x", v, i)) for i in range(k)] for v in range(n)]
    cls = []
    for v in range(n):
        cls.append(x[v][:])
        for i in range(k):
            for j in range(i + 1, k):
                cls.append([-x[v][i], -x[v][j]])
    for i, d in enumerate(defects):
        for v in range(n):
            if d >= len(adj[v]):
                continue
            if d == 0:
                for u in adj[v]:
                    if u > v:
                        cls.append([-x[v][i], -x[u][i]])
                continue
            enc = CardEnc.atmost([x[u][i] for u in adj[v]], bound=d, vpool=pool,
                                 encoding=EncType.seqcounter)
            for c in enc.clauses:
                cls.append([-x[v][i]] + c)
    order = sorted(range(n), key=lambda v: -len(adj[v]))
    groups = {}
    for i, d in enumerate(defects):
        groups.setdefault(d, []).append(i)
    for g in groups.values():
        for t, v in enumerate(order):
            for j in g[t + 1:]:
                cls.append([-x[v][j]])
    with Solver(name=solver, bootstrap_with=cls) as s:
        if not s.solve():
            return None
        m = set(l for l in s.get_model() if l > 0)
    return [next(i for i in range(k) if x[v][i] in m) for v in range(n)]
