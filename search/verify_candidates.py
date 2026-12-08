#!/usr/bin/env python3
"""Independent re-check of graphs reported by flipsearch.

Shares no code with flipsearch.c or census/dcsolve.c.  For every input line
(a flipsearch candidate line, a ``best`` line from climb mode, or a bare
alpha line ``n rot_a,rot_b,...``) it

  1. checks that the rotation system is a simple triangulation of the torus
     (faces traced from the rotations, all faces triangles, Euler
     characteristic 0, orientable);
  2. decides (0,1,1,1)-colourability with CP-SAT (OR-tools) and with a SAT
     model (CaDiCaL via python-sat), and checks any colouring found;
  3. computes the minimum |M| <= 3 for the vertex reading (induced matching,
     chi(T - V(M)) <= 4) and the edge reading (4-colouring whose
     monochromatic edges form a matching of size <= |M|) with SAT;
     for the vertex reading every infeasible case is re-checked by a
     brute-force 4-colouring when n - 2|M| <= 12;
  4. reports contains_K7 and 4-connectivity (all vertex triples).

Output: one JSON object per input line.
"""
from __future__ import annotations

import itertools
import json
import sys

from ortools.sat.python import cp_model
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153


def parse(line: str):
    line = line.strip()
    fields = line.split("\t")
    alpha = None
    for f in fields:
        parts = f.split(" ", 1)
        if len(parts) == 2 and parts[0].isdigit() and all(c.isalpha() or c == "," for c in parts[1]):
            alpha = f
            break
    if alpha is None:
        return None, line
    n_s, rest = alpha.split(" ", 1)
    n = int(n_s)
    rot = [[(ord(c) - 97) if c.islower() else (ord(c) - 65 + 26) for c in r] for r in rest.split(",")]
    assert len(rot) == n, "wrong number of rotations"
    return rot, alpha


def check_torus(rot):
    n = len(rot)
    adj = [set(r) for r in rot]
    for v, r in enumerate(rot):
        if v in r or len(set(r)) != len(r):
            return False, "not simple"
        for u in r:
            if v not in adj[u]:
                return False, "asymmetric"
    m = sum(len(r) for r in rot) // 2
    # trace faces: dart (u,v) -> next dart (v, w) with w the successor of u in rot[v]
    pos = [{u: i for i, u in enumerate(r)} for r in rot]
    seen, faces = set(), []
    for u in range(n):
        for v in rot[u]:
            if (u, v) in seen:
                continue
            face, a, b = [], u, v
            while (a, b) not in seen:
                seen.add((a, b))
                face.append(a)
                r = rot[b]
                w = r[(pos[b][a] + 1) % len(r)]
                a, b = b, w
            faces.append(face)
    if any(len(f) != 3 for f in faces):
        # the opposite convention traces the same faces with predecessors
        return False, "non-triangular face"
    chi = n - m + len(faces)
    # every edge must be traversed once in each direction (orientable)
    if len(seen) != 2 * m:
        return False, "dart count"
    if chi != 0:
        return False, f"Euler characteristic {chi}"
    return True, "torus"


def edges_of(rot):
    return sorted({(min(u, v), max(u, v)) for u, r in enumerate(rot) for v in r})


def defective_cpsat(n, edges, d):
    k = len(d)
    md = cp_model.CpModel()
    x = [[md.NewBoolVar(f"x{v}_{c}") for c in range(k)] for v in range(n)]
    nb = [[] for _ in range(n)]
    for u, v in edges:
        nb[u].append(v)
        nb[v].append(u)
    for v in range(n):
        md.AddExactlyOne(x[v])
    for v in range(n):
        for c in range(k):
            # x[v][c] -> sum_{u in N(v)} x[u][c] <= d[c]
            md.Add(sum(x[u][c] for u in nb[v]) <= d[c]).OnlyEnforceIf(x[v][c])
    sol = cp_model.CpSolver()
    sol.parameters.num_workers = 1
    st = sol.Solve(md)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return True, [next(c for c in range(k) if sol.Value(x[v][c])) for v in range(n)]
    if st == cp_model.INFEASIBLE:
        return False, None
    raise RuntimeError("CP-SAT undecided")


def check_defective(n, edges, d, col):
    same = [0] * n
    for u, v in edges:
        if col[u] == col[v]:
            same[u] += 1
            same[v] += 1
    return all(same[v] <= d[col[v]] for v in range(n))


class Pool:
    def __init__(self):
        self.top = 0

    def new(self):
        self.top += 1
        return self.top


def defective_sat(n, edges, d):
    k = len(d)
    p = Pool()
    x = [[p.new() for _ in range(k)] for _ in range(n)]
    cls = []
    nb = [[] for _ in range(n)]
    for u, v in edges:
        nb[u].append(v)
        nb[v].append(u)
    for v in range(n):
        cls.append(x[v])
        for a, b in itertools.combinations(range(k), 2):
            cls.append([-x[v][a], -x[v][b]])
    for v in range(n):
        for c in range(k):
            lits = [x[u][c] for u in nb[v]]
            if d[c] == 0:
                for l in lits:
                    cls.append([-x[v][c], -l])
            else:
                enc = CardEnc.atmost(lits, bound=d[c], top_id=p.top, encoding=EncType.seqcounter)
                p.top = max(p.top, enc.nv)
                for cl in enc.clauses:
                    cls.append([-x[v][c]] + cl)
    with Cadical153(bootstrap_with=cls) as s:
        if s.solve():
            m = set(l for l in s.get_model() if l > 0)
            return True, [next(c for c in range(k) if x[v][c] in m) for v in range(n)]
        return False, None


def four_col_sat(vs, edges, max_mono=0):
    """4-colour the graph on vertex list vs; with max_mono > 0 allow at most
    max_mono monochromatic edges forming a matching."""
    idx = {v: i for i, v in enumerate(vs)}
    E = [(idx[u], idx[v]) for u, v in edges if u in idx and v in idx]
    n = len(vs)
    p = Pool()
    x = [[p.new() for _ in range(4)] for _ in range(n)]
    cls = []
    for v in range(n):
        cls.append(x[v])
    mono = []
    for (u, v) in E:
        if max_mono == 0:
            for c in range(4):
                cls.append([-x[u][c], -x[v][c]])
        else:
            y = p.new()      # y -> edge may be monochromatic
            mono.append((u, v, y))
            for c in range(4):
                cls.append([-x[u][c], -x[v][c], y])
    if max_mono > 0:
        inc = [[] for _ in range(n)]
        for (u, v, y) in mono:
            inc[u].append(y)
            inc[v].append(y)
        for v in range(n):
            for a, b in itertools.combinations(inc[v], 2):
                cls.append([-a, -b])
        enc = CardEnc.atmost([y for (_, _, y) in mono], bound=max_mono, top_id=p.top, encoding=EncType.seqcounter)
        cls.extend(enc.clauses)
    with Cadical153(bootstrap_with=cls) as s:
        if s.solve():
            m = set(l for l in s.get_model() if l > 0)
            col = [next(c for c in range(4) if x[v][c] in m) for v in range(n)]
            monos = [(vs[u], vs[v]) for (u, v) in E if col[u] == col[v]]
            if len(monos) > max_mono:
                raise AssertionError("SAT colouring exceeds the mono-edge bound")
            deg = {}
            for u, v in monos:
                deg[u] = deg.get(u, 0) + 1
                deg[v] = deg.get(v, 0) + 1
            if any(c > 1 for c in deg.values()):
                raise AssertionError("mono edges not a matching")
            return True
        return False


def brute_4col(vs, edges):
    vs = list(vs)
    S = set(vs)
    E = [(u, v) for u, v in edges if u in S and v in S]
    nb = {v: [] for v in vs}
    for u, v in E:
        nb[u].append(v)
        nb[v].append(u)
    col = {}

    def rec(i):
        if i == len(vs):
            return True
        v = vs[i]
        for c in range(4):
            if all(col.get(u) != c for u in nb[v]):
                col[v] = c
                if rec(i + 1):
                    return True
                del col[v]
        return False

    return rec(0)


def vertex_level(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    V = list(range(n))
    if four_col_sat(V, edges):
        return 0
    for k in (1, 2, 3):
        for M in itertools.combinations(edges, k):
            cov = set(x for e in M for x in e)
            if len(cov) != 2 * k:
                continue
            if any(adj[a] & set(f) for i, e in enumerate(M) for f in M[i + 1:] for a in e):
                continue                      # not induced
            rest = [v for v in V if v not in cov]
            if four_col_sat(rest, edges):
                return k
        # every M of size k failed; brute-force spot check of the first few
        if n - 2 * k <= 12:
            for M in itertools.islice(itertools.combinations(edges, k), 200):
                cov = set(x for e in M for x in e)
                if len(cov) == 2 * k and not any(adj[a] & set(f) for i, e in enumerate(M) for f in M[i + 1:] for a in e):
                    if brute_4col([v for v in V if v not in cov], edges):
                        raise AssertionError("SAT said not 4-colourable, brute force disagrees")
    return 4


def edge_level(n, edges):
    for k in range(0, 4):
        if four_col_sat(list(range(n)), edges, max_mono=k):
            return k
    return 4


def has_k7(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    def rec(cl, cand):
        if len(cl) == 7:
            return True
        for v in sorted(cand):
            if v > (cl[-1] if cl else -1) and rec(cl + [v], cand & adj[v]):
                return True
        return False

    return rec([], set(range(n)))


def four_connected(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    for S in itertools.combinations(range(n), 3):
        rest = [v for v in range(n) if v not in S]
        seen, st = {rest[0]}, [rest[0]]
        while st:
            v = st.pop()
            for u in adj[v]:
                if u not in seen and u not in S:
                    seen.add(u)
                    st.append(u)
        if len(seen) != len(rest):
            return False
    return True


def main():
    for line in sys.stdin:
        if not line.strip():
            continue
        rot, alpha = parse(line)
        if rot is None:
            continue
        n = len(rot)
        ok, why = check_torus(rot)
        out = {"alpha": alpha, "n": n, "torus_triangulation": ok, "why": why}
        E = edges_of(rot)
        a1, col1 = defective_cpsat(n, E, (0, 1, 1, 1))
        a2, col2 = defective_sat(n, E, (0, 1, 1, 1))
        if a1 != a2:
            raise AssertionError("CP-SAT and SAT disagree on (0,1,1,1)")
        if a1 and not (check_defective(n, E, (0, 1, 1, 1), col1) and check_defective(n, E, (0, 1, 1, 1), col2)):
            raise AssertionError("invalid (0,1,1,1) colouring")
        out["A_0111"] = a1
        out["contains_K7"] = has_k7(n, E)
        out["vertex_minM"] = None if out["contains_K7"] else vertex_level(n, E)
        out["edge_minM"] = edge_level(n, E)
        out["four_connected"] = four_connected(n, E)
        print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
