#!/usr/bin/env python3
"""For graphs needing |M| = 3 (edge reading): in how few colour classes can the
monochromatic edges lie?

For c = 1, 2, 3 and a bound b on the number of monochromatic edges, decide by SAT
whether T has a 4-colouring in which the monochromatic edges form a matching of
at most b edges and all lie in colour classes 0..c-1 (classes c..3 are
independent sets). b = 3 is the conjecture's bound; b = None means no bound
(colour classes 0..c-1 induce matchings, i.e. a (1,..,1,0,..,0)-defective
colouring with c ones). Prints, per graph, the least c for b = 3 and for no bound,
and the realised defect vector (number of monochromatic edges per class).
"""
import sys
from itertools import combinations
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from draw_torus import parse  # noqa: E402


def solve(n, E, c, b):
    pool = IDPool()
    x = [[pool.id(("x", v, k)) for k in range(4)] for v in range(n)]
    m = {e: pool.id(("m", e)) for e in E}
    cl = [list(x[v]) for v in range(n)]
    for v in range(n):
        cl += [[-x[v][a], -x[v][d]] for a, d in combinations(range(4), 2)]
    inc = {v: [] for v in range(n)}
    for (u, v) in E:
        inc[u].append(m[(u, v)]); inc[v].append(m[(u, v)])
        for k in range(4):
            if k < c:
                cl.append([-x[u][k], -x[v][k], m[(u, v)]])
            else:
                cl.append([-x[u][k], -x[v][k]])
    for v in range(n):
        cl += [[-a, -d] for a, d in combinations(inc[v], 2)]
    if b is not None:
        cl += CardEnc.atmost(lits=list(m.values()), bound=b, vpool=pool, encoding=EncType.seqcounter).clauses
    with Solver(name="cadical153", bootstrap_with=cl) as s:
        if not s.solve():
            return None
        mod = set(l for l in s.get_model() if l > 0)
        col = [next(k for k in range(4) if x[v][k] in mod) for v in range(n)]
        vec = [0] * 4
        for (u, v) in E:
            if col[u] == col[v]:
                vec[col[u]] += 1
        return vec


def main():
    print("graph\tn\tleast_classes_with_|M|<=3\tdefect_vector\tleast_classes_unbounded\tdefect_vector_unbounded")
    for i, raw in enumerate(open(sys.argv[1])):
        al = raw.split("\t")[0]
        n, rot = parse(al)
        E = sorted({(min(u, v), max(u, v)) for u in range(n) for v in rot[u]})
        out = [str(i + 1), str(n)]
        for b in (3, None):
            for c in (1, 2, 3, 4):
                r = solve(n, E, c, b)
                if r is not None:
                    out += [str(c), "/".join(map(str, r))]
                    break
            else:
                out += ["none", "-"]
        print("\t".join(out)); sys.stdout.flush()


if __name__ == "__main__":
    main()
