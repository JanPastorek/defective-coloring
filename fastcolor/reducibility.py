#!/usr/bin/env python3
"""Exploration (evidence, not proof): which edge contractions are reducible?

surftri builds every torus triangulation from one of the 21 irreducible ones by
vertex splittings.  The inverse is the contraction of an edge uv that lies in
no 3-cycle except its two faces uvx and uvy (equivalently |N(u) & N(v)| = 2).
Call the degree pair (deg u, deg v) *reducible without recoloring* for a defect
vector D if EVERY D-coloring of G/uv extends to a D-coloring of G by choosing
colors for u and v only, whatever the rest of G looks like.  If every
non-irreducible triangulation had such an edge, induction from the 21
irreducible triangulations would prove D-colorability with no search.

Adversarial model.  Around uv the link is a cycle (the ring)
    x, p_1, ..., p_a, y, q_1, ..., q_b      a = deg u - 3, b = deg v - 3
with p_i adjacent to u only, q_j to v only, and x, y adjacent to both.  The
adversary picks
  * a color for every ring vertex and the color c_w of the contracted vertex w,
  * for every ring vertex r the number o_r of its same-colored neighbors
    outside {u, v} (at least its same-colored ring neighbors, at most d),
such that the coloring of G/uv is valid at w and at every ring vertex, and
such that NO pair (c_u, c_v) is valid in G.  Everything outside the ring is
summarised by o_r, so if the adversary has no such choice (CP-SAT proves the
model infeasible) the pair is reducible in every graph.  A feasible model only
shows the argument "recolor u and v only" fails for that pair; the ring state
might still never occur in a real triangulation.

The second part counts, over the census, how many triangulations contain a
contractible edge with a reducible degree pair.

    python fastcolor/reducibility.py --maxdeg 10 --maxdeg2 6 --census /tmp/t11.txt

Level 2 (below) also lets the ring be recolored.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys

from ortools.sat.python import cp_model

DEFECTS = [(0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]


def adversary(du, dv, D, time_limit=60.0):
    """Return None if (du, dv) is reducible for D, else a blocking ring state."""
    k = len(D)
    a, b = du - 3, dv - 3
    ring = ["x"] + [f"p{i}" for i in range(a)] + ["y"] + [f"q{j}" for j in range(b)]
    L = len(ring)
    nb_u = [r for r in ring if r[0] in "xyp"]
    nb_v = [r for r in ring if r[0] in "xyq"]
    m = cp_model.CpModel()
    c = {r: [m.NewBoolVar("") for _ in range(k)] for r in ring}
    for r in ring:
        m.AddExactlyOne(c[r])
    cw = [m.NewBoolVar("") for _ in range(k)]
    m.AddExactlyOne(cw)
    o = {r: m.NewIntVar(0, max(D), "") for r in ring}
    # o_r >= same-colored ring neighbours; o_r <= d_{col r}
    for t, r in enumerate(ring):
        for s in (ring[t - 1], ring[(t + 1) % L]):
            if s == r:
                continue
        for i in range(k):
            same = []
            for s in {ring[t - 1], ring[(t + 1) % L]} - {r}:
                z = m.NewBoolVar("")
                m.AddBoolAnd([c[r][i], c[s][i]]).OnlyEnforceIf(z)
                m.AddBoolOr([c[r][i].Not(), c[s][i].Not()]).OnlyEnforceIf(z.Not())
                same.append(z)
            m.Add(o[r] >= sum(same)).OnlyEnforceIf(c[r][i])
            m.Add(o[r] <= D[i]).OnlyEnforceIf(c[r][i])
            # valid in G/uv at r: o_r + [c_w = i] <= d_i
            m.Add(o[r] + cw[i] <= D[i]).OnlyEnforceIf(c[r][i])
    # valid at w
    for i in range(k):
        m.Add(sum(c[r][i] for r in ring) <= D[i]).OnlyEnforceIf(cw[i])
    # no extension: for every (cu, cv) some constraint is violated
    for cu in range(k):
        for cv in range(k):
            viol = []
            # at u
            z = m.NewBoolVar("")
            m.Add(sum(c[r][cu] for r in nb_u) + (cu == cv) >= D[cu] + 1).OnlyEnforceIf(z)
            viol.append(z)
            z = m.NewBoolVar("")
            m.Add(sum(c[r][cv] for r in nb_v) + (cu == cv) >= D[cv] + 1).OnlyEnforceIf(z)
            viol.append(z)
            for r in ring:
                add = (cu if r in nb_u else None, cv if r in nb_v else None)
                for i in range(k):
                    extra = (add[0] == i) + (add[1] == i)
                    if extra == 0:
                        continue
                    z = m.NewBoolVar("")
                    m.AddImplication(z, c[r][i])
                    m.Add(o[r] + extra >= D[i] + 1).OnlyEnforceIf(z)
                    viol.append(z)
            m.AddBoolOr(viol)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = 1
    st = s.Solve(m)
    if st == cp_model.INFEASIBLE:
        return None
    if st not in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        return "UNKNOWN"
    col = {r: next(i for i in range(k) if s.BooleanValue(c[r][i])) for r in ring}
    return {"ring": ring, "colors": [col[r] for r in ring], "outside_same": [s.Value(o[r]) for r in ring],
            "c_w": next(i for i in range(k) if s.BooleanValue(cw[i]))}


def contractible_pairs(line):
    n, rot = line.split()
    adj = [set(ord(ch) - 97 for ch in r) for r in rot.split(",")]
    out = set()
    for u in range(len(adj)):
        for v in adj[u]:
            if u < v and len(adj[u] & adj[v]) == 2:
                out.add(tuple(sorted((len(adj[u]), len(adj[v])))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maxdeg", type=int, default=10)
    ap.add_argument("--census", nargs="*", default=[], help="surftri -a files to scan")
    ap.add_argument("--maxdeg2", type=int, default=6, help="largest degree for level 2 (ring recoloring)")
    ap.add_argument("--max-iter", type=int, default=5000)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
    a = ap.parse_args()
    res = {}
    for D in DEFECTS:
        red, blocked = [], {}
        for du in range(3, a.maxdeg + 1):
            for dv in range(du, a.maxdeg + 1):
                r = adversary(du, dv, D)
                if r is None:
                    red.append((du, dv))
                else:
                    blocked[f"{du},{dv}"] = r
        res[",".join(map(str, D))] = {"reducible": red, "blocked": blocked}
        print(D, "reducible pairs:", red, file=sys.stderr)
    scan = {}
    for path in a.census:
        cnt = {k: [0, 0] for k in res}  # [graphs with a reducible contractible edge, graphs]
        no_contr = 0
        examples = {k: [] for k in res}
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                pairs = contractible_pairs(line)
                if not pairs:
                    no_contr += 1
                for k, v in res.items():
                    rs = set(map(tuple, v["reducible"]))
                    cnt[k][1] += 1
                    if pairs & rs:
                        cnt[k][0] += 1
                    elif len(examples[k]) < 3:
                        examples[k].append(line)
        scan[os.path.basename(path)] = {"irreducible_graphs": no_contr,
                                        "with_reducible_edge": {k: c[0] for k, c in cnt.items()},
                                        "graphs": next(iter(cnt.values()))[1],
                                        "examples_without": examples}
        print(path, json.dumps(scan[os.path.basename(path)]["with_reducible_edge"]),
              "of", scan[os.path.basename(path)]["graphs"], "irreducible:", no_contr, file=sys.stderr)
    lv2 = level2(a.maxdeg2, a.max_iter) if a.maxdeg2 >= 4 else {}
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "reducibility.json"), "w") as f:
        json.dump({"level1_recolor_u_v_only": {"maxdeg": a.maxdeg, "pairs": res},
                   "level2_recolor_ring_too": {"maxdeg": a.maxdeg2,
                                               "assumptions": "ring is an induced cycle; a ring vertex "
                                               "may change to color j only if it has no neighbour of "
                                               "color j outside the configuration", "pairs": lv2},
                   "census_scan": scan}, f, indent=1)



# ---------------------------------------------------------------------------
# Level 2: u, v AND the ring may be recolored (outside fixed).  Solved by
# counterexample-guided refinement: the adversary proposes a ring state, the
# extender looks for a recoloring, and every recoloring found is added to the
# adversary as "this recoloring must fail".  Assumptions (stated in the
# output): the ring is an induced cycle (no chords), and a ring vertex may
# change to color j only if it has no neighbor of color j outside the
# configuration (so the outside is never affected).  Both make the check
# conservative: "reducible" here is sound under the no-chord assumption.

def _ring(du, dv):
    a, b = du - 3, dv - 3
    ring = ["x"] + [f"p{i}" for i in range(a)] + ["y"] + [f"q{j}" for j in range(b)]
    nb_u = {r for r in ring if r[0] in "xyp"}
    nb_v = {r for r in ring if r[0] in "xyq"}
    return ring, nb_u, nb_v


def _extend(ring, nb_u, nb_v, D, st):
    """Find (new ring colors, cu, cv) valid for state st, or None."""
    k, L = len(D), len(ring)
    m = cp_model.CpModel()
    c = {r: [m.NewBoolVar("") for _ in range(k)] for r in ring}
    cu = [m.NewBoolVar("") for _ in range(k)]
    cv = [m.NewBoolVar("") for _ in range(k)]
    for r in ring:
        m.AddExactlyOne(c[r])
        for j in range(k):
            if j != st["col"][r] and st["z"][r][j]:
                m.Add(c[r][j] == 0)
    m.AddExactlyOne(cu)
    m.AddExactlyOne(cv)
    for t, r in enumerate(ring):
        nbs = {ring[t - 1], ring[(t + 1) % L]} - {r}
        for j in range(k):
            base = st["oo"][r] if j == st["col"][r] else 0
            same = [c[s][j] for s in nbs] + ([cu[j]] if r in nb_u else []) + ([cv[j]] if r in nb_v else [])
            m.Add(base + sum(same) <= D[j]).OnlyEnforceIf(c[r][j])
    for j in range(k):
        m.Add(sum(c[r][j] for r in nb_u) + cv[j] <= D[j]).OnlyEnforceIf(cu[j])
        m.Add(sum(c[r][j] for r in nb_v) + cu[j] <= D[j]).OnlyEnforceIf(cv[j])
    s = cp_model.CpSolver()
    s.parameters.num_workers = 1
    if s.Solve(m) not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    pick = lambda vs: next(j for j in range(k) if s.BooleanValue(vs[j]))
    return {r: pick(c[r]) for r in ring}, pick(cu), pick(cv)


def adversary_recolor(du, dv, D, max_iter=20000):
    """None if reducible with ring recoloring; else a blocking state; 'UNKNOWN' on max_iter."""
    k = len(D)
    ring, nb_u, nb_v = _ring(du, dv)
    L = len(ring)
    m = cp_model.CpModel()
    c = {r: [m.NewBoolVar("") for _ in range(k)] for r in ring}
    cw = [m.NewBoolVar("") for _ in range(k)]
    oo = {r: m.NewIntVar(0, max(D), "") for r in ring}
    z = {r: [m.NewBoolVar("") for _ in range(k)] for r in ring}
    m.AddExactlyOne(cw)
    for t, r in enumerate(ring):
        m.AddExactlyOne(c[r])
        nbs = {ring[t - 1], ring[(t + 1) % L]} - {r}
        for i in range(k):
            same = []
            for s_ in nbs:
                q = m.NewBoolVar("")
                m.AddMultiplicationEquality(q, [c[r][i], c[s_][i]])
                same.append(q)
            m.Add(oo[r] + sum(same) + cw[i] <= D[i]).OnlyEnforceIf(c[r][i])
            m.Add(z[r][i] == 0).OnlyEnforceIf(c[r][i])   # canonical: z only for other colors
    for i in range(k):
        m.Add(sum(c[r][i] for r in ring) <= D[i]).OnlyEnforceIf(cw[i])
    solver = cp_model.CpSolver()
    solver.parameters.num_workers = 1
    for it in range(max_iter):
        stt = solver.Solve(m)
        if stt == cp_model.INFEASIBLE:
            return None, it
        st = {"col": {r: next(i for i in range(k) if solver.BooleanValue(c[r][i])) for r in ring},
              "oo": {r: solver.Value(oo[r]) for r in ring},
              "z": {r: [solver.BooleanValue(z[r][i]) for i in range(k)] for r in ring},
              "cw": next(i for i in range(k) if solver.BooleanValue(cw[i]))}
        e = _extend(ring, nb_u, nb_v, D, st)
        if e is None:
            st["ring"] = ring
            return st, it
        newc, _, _ = e
        # add: this recoloring must fail
        viol = []
        for t, r in enumerate(ring):
            j = newc[r]
            nbs = {ring[t - 1], ring[(t + 1) % L]} - {r}
            kr = sum(newc[s_] == j for s_ in nbs) + (r in nb_u and e[1] == j) + (r in nb_v and e[2] == j)
            q1 = m.NewBoolVar("")
            m.AddImplication(q1, c[r][j])
            m.Add(oo[r] >= D[j] - kr + 1).OnlyEnforceIf(q1)
            q2 = m.NewBoolVar("")
            m.AddImplication(q2, z[r][j])
            m.AddImplication(q2, c[r][j].Not())
            viol += [q1, q2]
        m.AddBoolOr(viol)
    return "UNKNOWN", max_iter


def brute_force_blocked(du, dv, D, st):
    """Independent check of a level-2 blocking state by enumeration."""
    import itertools as it
    ring, nb_u, nb_v = _ring(du, dv)
    k, L = len(D), len(ring)
    for t, r in enumerate(ring):            # the state is a valid coloring of G/uv
        j = st["col"][r]
        same = sum(st["col"][s] == j for s in {ring[t - 1], ring[(t + 1) % L]} - {r})
        if st["oo"][r] + same + (st["cw"] == j) > D[j]:
            return False
    if sum(st["col"][r] == st["cw"] for r in ring) > D[st["cw"]]:
        return False
    for newc in it.product(range(k), repeat=L):
        nc = dict(zip(ring, newc))
        if any(nc[r] != st["col"][r] and st["z"][r][nc[r]] for r in ring):
            continue
        for cu in range(k):
            for cv in range(k):
                ok = sum(nc[r] == cu for r in nb_u) + (cv == cu) <= D[cu] and \
                     sum(nc[r] == cv for r in nb_v) + (cv == cu) <= D[cv]
                for t, r in enumerate(ring):
                    if not ok:
                        break
                    j = nc[r]
                    s = (st["oo"][r] if j == st["col"][r] else 0) + \
                        sum(nc[q] == j for q in {ring[t - 1], ring[(t + 1) % L]} - {r}) + \
                        (r in nb_u and cu == j) + (r in nb_v and cv == j)
                    ok = s <= D[j]
                if ok:
                    return False
    return True


def level2(maxdeg, max_iter):
    out = {}
    for D in DEFECTS:
        res = {}
        for du in range(4, maxdeg + 1):
            for dv in range(du, maxdeg + 1):
                st, it = adversary_recolor(du, dv, D, max_iter)
                key = f"{du},{dv}"
                if st is None:
                    res[key] = {"result": "reducible", "iterations": it}
                elif st == "UNKNOWN":
                    res[key] = {"result": "undecided", "iterations": it}
                else:
                    bf = brute_force_blocked(du, dv, D, st) if du + dv - 4 <= 8 else None
                    res[key] = {"result": "blocked", "iterations": it, "brute_force_confirms": bf,
                                "state": {"ring": st["ring"], "colors": [st["col"][r] for r in st["ring"]],
                                          "outside_same": [st["oo"][r] for r in st["ring"]],
                                          "outside_other_colors": [[j for j in range(len(D)) if st["z"][r][j]]
                                                                   for r in st["ring"]],
                                          "c_w": st["cw"]}}
                print(D, key, res[key]["result"], res[key].get("brute_force_confirms"), it,
                      file=sys.stderr, flush=True)
        out[",".join(map(str, D))] = res
    return out


if __name__ == "__main__":
    main()
