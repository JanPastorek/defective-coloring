#!/usr/bin/env python3
"""Random torus triangulations beyond the census, and how they color.

Two samplers (both produce simple triangulations of the torus):

  flip      Markov chain on triangulations with n vertices.  Start from the
            circulant triangulation C_n(1,2,3) (K_7 for n = 7), pick a uniformly
            random edge and flip it when the result is still simple and every
            degree stays >= 3.  The proposal is symmetric, so with beta = 0
            the chain is uniform on vertex-labelled triangulations.  With
            beta != 0 a flip is accepted with probability
            min(1, exp(-beta * (mindeg_new - mindeg_old))) (Metropolis), so the
            stationary law is proportional to exp(-beta * mindeg): beta > 0
            favours small minimum degree.  With the energy 'curv',
            E = sum_v max(0, 6 - deg v) (zero exactly for 6-regular
            triangulations), beta > 0 favours triangulations close to
            6-regular, i.e. large minimum degree.
  delaunay  n uniform points on the flat torus [0,1)^2, periodic Delaunay
            triangulation (scipy on the 3x3 tiling, faces whose centroid lies
            in the central cell).  Samples that are not simple triangulations
            are rejected and counted.

Every sample is checked to be a simple torus triangulation (|E| = 3n, every
edge in two faces, every vertex link one cycle).  Each sample is written in
surftri's ASCII format (labels a..z, A..Z, so n <= 52) and colored by
fastcolor/dcfast; every coloring is re-checked here.

    python fastcolor/sample_triangulations.py --orders 13,16,20,30,52 --samples 2000
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import subprocess
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
DEFECTS = [(0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]
LAB = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"


class Tri:
    """Oriented triangulation stored as half-edge (a, b) -> c for faces (a, b, c)."""

    def __init__(self, n, faces):
        self.n = n
        self.H = {}
        for a, b, c in faces:
            for e, t in (((a, b), c), ((b, c), a), ((c, a), b)):
                if e in self.H:
                    raise ValueError("half-edge used twice")
                self.H[e] = t
        self.adj = [set() for _ in range(n)]
        for a, b in self.H:
            self.adj[a].add(b)
        self.edges = sorted({(a, b) for a, b in self.H if a < b})
        self.eidx = {e: i for i, e in enumerate(self.edges)}
        self.deghist = Counter(len(s) for s in self.adj)

    def check(self):
        n = self.n
        if len(self.edges) != 3 * n or len(self.H) != 6 * n:
            return False
        for a, b in self.H:
            if a == b or (b, a) not in self.H:
                return False
        for v in range(n):
            nb = self.adj[v]
            if len(nb) < 3:
                return False
            w0 = next(iter(nb))
            w, seen = w0, 0
            while True:
                w = self.H[(v, w)]
                seen += 1
                if w == w0 or seen > len(nb):
                    break
            if w != w0 or seen != len(nb):
                return False
        return True

    def mindeg(self):
        return min(self.deghist)

    def ascii(self):
        rows = []
        for v in range(self.n):
            w0 = min(self.adj[v])
            r, w = [], w0
            while True:
                r.append(LAB[w])
                w = self.H[(v, w)]
                if w == w0:
                    break
            rows.append("".join(r))
        return f"{self.n} " + ",".join(rows)

    def energy(self, kind):
        h = self.deghist
        if kind == "mindeg":
            return min(k for k, c in h.items() if c > 0)
        return sum(c * max(0, 6 - k) for k, c in h.items())   # curv: distance from 6-regular

    def try_flip(self, u, v, rng, beta, kind="mindeg"):
        H, adj = self.H, self.adj
        x, y = H[(u, v)], H[(v, u)]
        if x == y or y in adj[x] or len(adj[u]) <= 3 or len(adj[v]) <= 3:
            return False
        if beta:
            old = self.energy(kind)
            h = self.deghist
            for z, d in ((u, -1), (v, -1), (x, 1), (y, 1)):
                h[len(adj[z])] -= 1
                h[len(adj[z]) + d] += 1
            new = self.energy(kind)
            if new != old and rng.random() >= math.exp(-beta * (new - old)):
                for z, d in ((u, -1), (v, -1), (x, 1), (y, 1)):
                    h[len(adj[z]) + d] -= 1
                    h[len(adj[z])] += 1
                return False
        else:
            h = self.deghist
            for z, d in ((u, -1), (v, -1), (x, 1), (y, 1)):
                h[len(adj[z])] -= 1
                h[len(adj[z]) + d] += 1
        for k in [k for k, c in h.items() if c == 0]:
            del h[k]
        # faces (u,v,x), (v,u,y)  ->  (x,u,y), (y,v,x)
        for e in ((u, v), (v, x), (x, u), (v, u), (u, y), (y, v)):
            del H[e]
        for a, b, c in ((x, u, y), (y, v, x)):
            H[(a, b)], H[(b, c)], H[(c, a)] = c, a, b
        adj[u].discard(v)
        adj[v].discard(u)
        adj[x].add(y)
        adj[y].add(x)
        i = self.eidx.pop((min(u, v), max(u, v)))
        self.edges[i] = (min(x, y), max(x, y))
        self.eidx[self.edges[i]] = i
        return True


def circulant(n):
    faces = []
    for i in range(n):
        faces.append((i, (i + 1) % n, (i + 3) % n))
        faces.append((i, (i + 3) % n, (i + 2) % n))
    return Tri(n, faces)


def flip_sampler(n, count, rng, beta, kind="mindeg", burn=None, thin=None):
    T = circulant(n)
    assert T.check()
    burn = burn or 200 * 3 * n
    thin = thin or 10 * 3 * n

    def steps(k):
        for _ in range(k):
            a, b = T.edges[rng.randrange(len(T.edges))]
            if rng.random() < 0.5:
                a, b = b, a
            T.try_flip(a, b, rng, beta, kind)

    steps(burn)
    out = []
    for _ in range(count):
        steps(thin)
        S = Tri(n, [(a, b, c) for (a, b), c in T.H.items() if a < b and a < c])
        if not S.check():
            raise RuntimeError("flip chain produced an invalid triangulation")
        out.append(S)
    return out, 0


def delaunay_sampler(n, count, rng):
    import numpy as np
    from scipy.spatial import Delaunay
    out, rejected = [], 0
    nprng = np.random.default_rng(rng.randrange(1 << 30))
    while len(out) < count:
        P = nprng.random((n, 2))
        shifts = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
        Q = np.concatenate([P + np.array(s) for s in shifts])
        D = Delaunay(Q)
        faces = []
        for s in D.simplices:
            c = Q[s].mean(axis=0)
            if not (0 <= c[0] < 1 and 0 <= c[1] < 1):
                continue
            a, b, cc = (int(t) % n for t in s)
            p0, p1, p2 = Q[s]
            if (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0:
                a, b = b, a
            faces.append((a, b, cc))
        try:
            T = Tri(n, faces)
            ok = T.check()
        except ValueError:
            ok = False
        if ok:
            out.append(T)
        else:
            rejected += 1
    return out, rejected


def check_coloring(T, col, d):
    return len(col) == T.n and all(
        0 <= col[v] < len(d) and sum(col[u] == col[v] for u in T.adj[v]) <= d[col[v]]
        for v in range(T.n))


def color_all(samples, seed):
    exe = os.environ.get("DCFAST", os.path.join(HERE, "dcfast"))
    inp = "\n".join(T.ascii() for T in samples) + "\n"
    t = time.time()
    p = subprocess.run([exe, "-m", "ls", "-s", str(seed)] + [",".join(map(str, d)) for d in DEFECTS],
                       input=inp, capture_output=True, text=True, check=True)
    wall = time.time() - t
    stats = json.loads(p.stderr.strip().splitlines()[-1])
    bad = 0
    for T, line in zip(samples, p.stdout.splitlines()):
        for d, tok in zip(DEFECTS, line.split("\t")):
            if tok[0] not in "GLE" or not check_coloring(T, [int(c) for c in tok[1:]], d):
                bad += 1
    return wall, stats, bad


def describe(samples):
    md = Counter(T.mindeg() for T in samples)
    deg = Counter()
    for T in samples:
        for s in T.adj:
            deg[len(s)] += 1
    tot = sum(deg.values())
    return {"mindeg_hist": dict(sorted(md.items())),
            "mean_mindeg": round(sum(k * v for k, v in md.items()) / len(samples), 3),
            "maxdeg_mean": round(sum(max(len(s) for s in T.adj) for T in samples) / len(samples), 2),
            "frac_deg6_vertices": round(deg[6] / tot, 4),
            "frac_6regular": round(sum(all(len(s) == 6 for s in T.adj) for T in samples) / len(samples), 4),
            "deg_hist": {k: round(v / tot, 4) for k, v in sorted(deg.items())}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orders", default="13,16,20,30,52")
    ap.add_argument("--samples", type=int, default=1000)
    ap.add_argument("--chains", default="mindeg:0,mindeg:2,curv:1,curv:3",
                    help="energy:beta pairs for the flip chain")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    ap.add_argument("--census", nargs="*", default=[],
                    help="surftri -a files whose degree statistics are added for comparison")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    rows = []
    for path in a.census:
        md, deg, n6, cnt, nn = Counter(), Counter(), 0, 0, None
        with open(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                nv, rot = line.split()
                ds = [len(r) for r in rot.split(",")]
                nn = int(nv)
                md[min(ds)] += 1
                deg.update(ds)
                n6 += all(d == 6 for d in ds)
                cnt += 1
        tot = sum(deg.values())
        row = {"n": nn, "sampler": f"census (all {cnt})", "samples": cnt, "rejected": 0,
               "mindeg_hist": dict(sorted(md.items())),
               "mean_mindeg": round(sum(k * v for k, v in md.items()) / cnt, 3),
               "frac_deg6_vertices": round(deg[6] / tot, 4), "frac_6regular": round(n6 / cnt, 6),
               "deg_hist": {k: round(v / tot, 4) for k, v in sorted(deg.items())},
               "stages": [], "failed": ""}
        rows.append(row)
        print(json.dumps(row), flush=True)
    for n in [int(t) for t in a.orders.split(",")]:
        samplers = []
        for spec in a.chains.split(","):
            kind, b = spec.split(":")
            label = "flip uniform" if float(b) == 0 else f"flip {kind} beta={b}"
            samplers.append((label, lambda b=b, kind=kind: flip_sampler(n, a.samples, rng, float(b), kind)))
        samplers.append(("delaunay", lambda: delaunay_sampler(n, a.samples, rng)))
        for name, f in samplers:
            t = time.time()
            S, rej = f()
            tgen = time.time() - t
            wall, stats, bad = color_all(S, a.seed)
            row = {"n": n, "sampler": name, "samples": len(S), "rejected": rej,
                   "gen_s": round(tgen, 2), "color_s": round(wall, 3), "failed": bad,
                   "stages": stats["vectors"], **describe(S)}
            rows.append(row)
            print(json.dumps(row), flush=True)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "sampling.json"), "w") as f:
        json.dump(rows, f, indent=1)
    with open(os.path.join(a.out, "sampling.md"), "w") as f:
        f.write("| $n$ | sampler | samples | rejected | mean min degree | min-degree histogram "
                "| degree-6 vertices | 6-regular | greedy / local search / exact, per vector | failed |\n"
                "|---|---|---|---|---|---|---|---|---|---|\n")
        for r in rows:
            gle = " · ".join(f"{s['G']}/{s['L']}/{s['E']}" for s in r["stages"]) or "(not colored here)"
            f.write(f"| {r['n']} | {r['sampler']} | {r['samples']} | {r['rejected']} | {r['mean_mindeg']} "
                    f"| {r['mindeg_hist']} | {100 * r['frac_deg6_vertices']:.1f} % "
                    f"| {100 * r['frac_6regular']:.2f} % | {gle} | {r['failed']} |\n")


if __name__ == "__main__":
    main()
