"""Properties of the triangulations whose minimum |M| is 3 (edge reading).

For each certificate line (alpha \t M \t colours) this reports:
  chi       chromatic number (CP-SAT)
  m3        minimum number of monochromatic edges over 3-colourings in which the
            monochromatic edges form a matching ('-' if no such 3-colouring exists)
  d3        least d such that T has a 3-colouring with every monochromatic degree <= d
  m4        same as m3 for 4 colours (must equal 3: sanity check against the census)
  ew        edge-width: length of a shortest non-contractible cycle
  ntri      number of non-facial triangles (in a 4-connected triangulation these are
            exactly the non-contractible triangles; ew = 3 iff ntri > 0)
Homology classes come from the tree-cotree periods used in draw_defects.embed.
"""
import sys, itertools
from collections import deque
from ortools.sat.python import cp_model
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from draw_defects import embed


def solve(n, E, k, matching=True, maxdeg=None):
    m = cp_model.CpModel()
    x = [[m.NewBoolVar("") for _ in range(k)] for _ in range(n)]
    for v in range(n):
        m.AddExactlyOne(x[v])
    m.Add(x[0][0] == 1)
    mono = {}
    for u, w in E:
        b = m.NewBoolVar("")
        for c in range(k):
            m.AddBoolOr([x[u][c].Not(), x[w][c].Not(), b])
        mono[(u, w)] = b
    for v in range(n):
        inc = [b for (u, w), b in mono.items() if v in (u, w)]
        if matching:
            m.Add(sum(inc) <= 1)
        if maxdeg is not None:
            m.Add(sum(inc) <= maxdeg)
    m.Minimize(sum(mono.values()))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 600
    r = s.Solve(m)
    if r == cp_model.INFEASIBLE:
        return None
    assert r == cp_model.OPTIMAL, s.StatusName(r)
    return int(s.ObjectiveValue())


def edgewidth(n, rot, per):
    best, cyc = None, set()
    for s in range(n):
        dist = {(s, (0, 0)): 0}; q = deque([(s, (0, 0))]); par = {(s, (0, 0)): None}
        while q:
            v, h = q.popleft(); d = dist[(v, h)]
            if best is not None and d >= best:
                break
            for w in rot[v]:
                p = per(v, w); h2 = (h[0] + int(round(p[0])), h[1] + int(round(p[1])))
                st = (w, h2)
                if st in dist:
                    continue
                dist[st] = d + 1; par[st] = (v, h); q.append(st)
                if w == s and h2 != (0, 0):
                    L = d + 1
                    if best is None or L < best:
                        best, cyc = L, set()
                    if L == best:
                        path, t = [], st
                        while t is not None:
                            path.append(t[0]); t = par[t]
                        cyc.add(frozenset(path))
    return best, len(cyc)


def main():
    print("file\t#\tn\tdegrees\tchi\tm4\tm3\td3\tew\tntri")
    for fn in sys.argv[1:]:
        for i, line in enumerate(l for l in open(fn) if l.strip()):
            alpha = line.split("\t")[0]
            n, rot, E, faces, Z, lift = embed(alpha)
            import numpy as np
            # recover integer periods per directed edge from the lifts
            per = lambda u, w: np.linalg.solve(np.eye(2), lift[(u, w)] - Z[w])
            # lift - Z[w] is a lattice vector in the drawn basis (unimodular change of basis)
            chi = next(k for k in range(3, 8) if solve(n, E, k, matching=False) == 0)
            m4 = solve(n, E, 4)
            m3 = solve(n, E, 3)
            d3 = next(d for d in range(1, n) if solve(n, E, 3, matching=False, maxdeg=d) is not None)
            ew, _ = edgewidth(n, rot, per)
            adj = [set(r) for r in rot]
            tri = sum(1 for u, w in E for x in adj[u] & adj[w] if x > w)
            ns = tri - len(faces)  # non-facial triangles; all non-contractible here
            assert ew > 3 or ns > 0
            degs = sorted((len(r) for r in rot), reverse=True)
            ds = ",".join(f"{d}^{c}" if c > 1 else str(d) for d, c in
                          sorted(((d, degs.count(d)) for d in set(degs)), reverse=True))
            print(f"{fn.rsplit('/',1)[-1]}\t{i+1}\t{n}\t{ds}\t{chi}\t{m4}\t{'-' if m3 is None else m3}\t{d3}\t{ew}\t{ns}", flush=True)


if __name__ == "__main__":
    main()
