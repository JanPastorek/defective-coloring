#!/usr/bin/env python3
"""Properties of the toroidal triangulations that need |M| = 3 (edge reading).

Input: certificate lines (alpha TAB M TAB colouring) or bare alpha lines.
For each graph:
  chi       chromatic number (SAT, k = 3, 4, 5, ...)
  omega     clique number
  k=3:      minimum number of monochromatic edges in a 3-colouring whose
            monochromatic edges form a matching (each vertex has at most one
            neighbour of its own colour, i.e. a (1,1,1)-defective colouring),
            or 'none' if no such 3-colouring exists; also whether one with at
            most 3 such edges exists (= chi(T/M) <= 3 for a matching M, |M| <= 3)
  k=4:      the same for 4 colours (should be 3 for these graphs)
  ew        edge-width: length of a shortest non-contractible cycle of the
            embedding (BFS in the universal cover, using the lattice periods
            of draw_torus.embed)
  fw        face-width (representativity): least number of faces that a
            non-contractible closed curve meets = half the length of a
            shortest non-contractible cycle in the vertex-face incidence graph
Uses python-sat (CaDiCaL).
"""
import sys
from collections import deque
from itertools import combinations

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from draw_torus import parse, faces_of  # noqa: E402


def colour_sat(n, E, k, defect_matching=False, maxdef=None):
    """Smallest number of monochromatic edges (forming a matching) in a k-colouring,
    or None. Without defect_matching: proper k-colouring exists? (returns 0/None)."""
    pool = IDPool()
    x = [[pool.id(("x", v, c)) for c in range(k)] for v in range(n)]
    cl = [list(x[v]) for v in range(n)]
    for v in range(n):
        for a, b in combinations(range(k), 2):
            cl.append([-x[v][a], -x[v][b]])
    if not defect_matching:
        for (u, v) in E:
            for c in range(k):
                cl.append([-x[u][c], -x[v][c]])
        with Solver(name="cadical153", bootstrap_with=cl) as s:
            return 0 if s.solve() else None
    m = {e: pool.id(("m", e)) for e in E}
    inc = {v: [] for v in range(n)}
    for (u, v) in E:
        inc[u].append(m[(u, v)]); inc[v].append(m[(u, v)])
        for c in range(k):
            cl.append([-x[u][c], -x[v][c], m[(u, v)]])
    for v in range(n):
        for a, b in combinations(inc[v], 2):
            cl.append([-a, -b])
    best = None
    lo_hi = range(0, (maxdef if maxdef is not None else len(E)) + 1)
    for d in lo_hi:
        card = CardEnc.atmost(lits=list(m.values()), bound=d, vpool=pool, encoding=EncType.seqcounter)
        with Solver(name="cadical153", bootstrap_with=cl + card.clauses) as s:
            if s.solve():
                return d
        if d == 0:
            # feasibility without bound: if impossible at all, stop early
            with Solver(name="cadical153", bootstrap_with=cl) as s:
                if not s.solve():
                    return None
    return best


def chromatic(n, E):
    k = 1
    while colour_sat(n, E, k) is None:
        k += 1
    return k


def omega(n, adj):
    best = 1
    for k in range(2, 8):
        if any(all(b in adj[a] for a, b in combinations(S, 2)) for S in combinations(range(n), k)):
            best = k
        else:
            break
    return best


def periods(n, rot, faces):
    """Integer closed 1-cochains (pair per dart) spanning H^1 of the torus (tree-cotree)."""
    E = sorted({(min(u, v), max(u, v)) for u in range(n) for v in rot[u]})
    tree, seen, q = set(), {0}, deque([0])
    while q:
        u = q.popleft()
        for v in rot[u]:
            if v not in seen:
                seen.add(v); q.append(v); tree.add((min(u, v), max(u, v)))
    fid = {d: i for i, f in enumerate(faces) for d in f}
    cot, fs, q = set(), {0}, deque([0])
    while q:
        i = q.popleft()
        for (a, b) in faces[i]:
            e = (min(a, b), max(a, b))
            if e in tree:
                continue
            j = fid[(b, a)]
            if j not in fs:
                fs.add(j); q.append(j); cot.add(e)
    left = [e for e in E if e not in tree and e not in cot]
    assert len(left) == 2
    om = []
    for l in left:
        w = {e: 0 for e in E if e not in cot}
        w[l] = 1
        unk = set(cot)
        sg = lambda d: 1 if d[0] < d[1] else -1
        while unk:
            for f in faces:
                u_ = [d for d in f if (min(d), max(d)) in unk]
                if len(u_) == 1:
                    d = u_[0]
                    s = sum(w[(min(y), max(y))] * sg(y) for y in f if y != d)
                    w[(min(d), max(d))] = -s * sg(d); unk.discard((min(d), max(d)))
        om.append(w)
    return lambda u, v: tuple(o[(min(u, v), max(u, v))] * (1 if u < v else -1) for o in om)


def shortest_noncontractible(nbrs, per, roots):
    """BFS in the Z^2 cover from each root; length of a shortest closed walk with
    nonzero period (= shortest non-contractible cycle)."""
    best = 10 ** 9
    for r in roots:
        dist = {(r, (0, 0)): 0}
        q = deque([(r, (0, 0))])
        while q:
            v, p = q.popleft()
            dv = dist[(v, p)]
            if 2 * dv >= best:
                break
            for w in nbrs[v]:
                o = per(v, w); pw = (p[0] + o[0], p[1] + o[1])
                if (w, pw) not in dist:
                    dist[(w, pw)] = dv + 1; q.append((w, pw))
                    if w == r and pw != (0, 0):
                        best = min(best, dv + 1)
    return best


def widths(n, rot):
    faces = faces_of(n, rot)
    per = periods(n, rot, faces)
    ew = shortest_noncontractible([list(r) for r in rot], per, range(n))
    # radial graph: vertex v -- face f for v on f; a dart (v, w) of face f: give the
    # vertex-face edge v-f the period of a fixed path. Use: face node position = its
    # first dart's tail; edge v->f carries the period of the path along the face
    # boundary from v to that tail.
    F = len(faces)
    nb = [[] for _ in range(n + F)]
    pf = {}
    for i, f in enumerate(faces):
        t = f[0][0]
        acc = (0, 0)
        # walk the boundary from t: darts f[0], f[1], ...; after dart j we are at f[j][1]
        offs = {t: (0, 0)}
        for (a, b) in f[:-1]:
            o = per(a, b); acc = (acc[0] + o[0], acc[1] + o[1]); offs[b] = acc
        for v, ov in offs.items():
            # period of v -> face = period of path v -> t = -(t -> v)
            pf[(v, n + i)] = (-ov[0], -ov[1]); pf[(n + i, v)] = ov
            nb[v].append(n + i); nb[n + i].append(v)
    rp = lambda a, b: pf[(a, b)]
    fw2 = shortest_noncontractible(nb, rp, range(n))
    return ew, fw2 // 2


def main():
    print("n\tgraph\tchi\tomega\tk3_min_defects_matching\tk3_le3\tk4_min_defects\tedgewidth\tfacewidth\tdegrees")
    for idx, raw in enumerate(open(sys.argv[1]) if len(sys.argv) > 1 else sys.stdin):
        al = raw.split("\t")[0].strip()
        if not al:
            continue
        n, rot = parse(al)
        adj = [set(r) for r in rot]
        E = sorted({(min(u, v), max(u, v)) for u in range(n) for v in rot[u]})
        chi = chromatic(n, E)
        k3 = colour_sat(n, E, 3, defect_matching=True)
        k3le3 = k3 is not None and k3 <= 3
        k4 = colour_sat(n, E, 4, defect_matching=True)
        ew, fw = widths(n, rot)
        deg = sorted((len(r) for r in rot), reverse=True)
        print(f"{n}\t{idx+1}\t{chi}\t{omega(n, adj)}\t{'none' if k3 is None else k3}\t{k3le3}\t{k4}\t{ew}\t{fw}\t{deg}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
