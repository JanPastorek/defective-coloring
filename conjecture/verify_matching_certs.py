#!/usr/bin/env python3
"""Independent verifier for certificates written by imcheck / induced_matching.py.

Usage: verify_matching_certs.py --mode vertex|edge|contract CERT [CERT ...] [--expect N]

For every line  <alpha line> TAB <M> TAB <colouring>  it checks, using only
the alpha line itself:
  * the graph is a simple triangulation of the torus with E = 3V and
    every rotation consistent (u in rot(v) iff v in rot(u));
  * M is a set of edges of T, pairwise vertex-disjoint, |M| <= 3;
  * mode vertex: M is induced (no edge of T joins two different edges of M),
    exactly the vertices of M are uncoloured ('.'), and the colouring with
    colours 0..3 is proper on T - V(M);
  * mode edge: every vertex is coloured 0..3 and every monochromatic edge is
    in M.
  * mode contract: as mode edge, and in addition M is induced and every edge
    of M is monochromatic.  Then giving each contracted vertex the common
    colour of its edge is a proper 4-colouring of T / M.
Lines marked COUNTEREXAMPLE are counted (and listed) but not "verified";
re-check them with induced_matching.py (SAT + brute force).
With --expect N, the number of lines must equal N (e.g. the surftri count),
which guards against truncated runs.  Files may be gzip-compressed.
"""
import argparse
import gzip
import sys


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def check(line, mode):
    alpha, ms, cs = line.rstrip("\n").split("\t")
    head, body = alpha.split(None, 1)
    n = int(head)
    rot = [[ord(c) - 97 for c in r] for r in body.split(",")]
    assert len(rot) == n
    E = set()
    for u, r in enumerate(rot):
        assert len(set(r)) == len(r) and u not in r
        for w in r:
            assert u in rot[w], "asymmetric"
            E.add((min(u, w), max(u, w)))
    assert len(E) == 3 * n, "E != 3V"
    if ms == "COUNTEREXAMPLE":
        return "cex", n
    M = [] if ms == "-" else [tuple(sorted(map(int, p.split("-")))) for p in ms.split(";")]
    assert len(M) <= 3
    for e in M:
        assert e in E, "M edge not in T"
    cov = [v for e in M for v in e]
    assert len(set(cov)) == len(cov), "M not a matching"
    assert len(cs) == n
    col = [None if c == "." else int(c) for c in cs]
    assert all(c is None or 0 <= c <= 3 for c in col)
    if mode == "vertex":
        S = set(cov)
        Ms = set(M)
        for (u, v) in E:
            if u in S and v in S:
                assert (u, v) in Ms, "M not induced"
        for v in range(n):
            assert (col[v] is None) == (v in S), "wrong deleted set"
        for (u, v) in E:
            if col[u] is not None and col[v] is not None:
                assert col[u] != col[v], "improper"
    else:
        assert all(c is not None for c in col)
        Ms = set(M)
        if mode == "contract":
            S = set(cov)
            for (u, v) in E:
                if u in S and v in S:
                    assert (u, v) in Ms, "M not induced"
            for (u, v) in M:
                assert col[u] == col[v], "M edge not monochromatic"
            # explicit check on T / M: each M edge becomes one vertex
            rep = list(range(n))
            for (u, v) in M:
                rep[v] = u
            for (u, v) in E:
                if (u, v) not in Ms:
                    assert rep[u] != rep[v] and col[rep[u]] != col[rep[v]], "improper on T/M"
        for (u, v) in E:
            if col[u] == col[v]:
                assert (u, v) in Ms, "monochromatic edge not in M"
    return "ok", n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("certs", nargs="+")
    ap.add_argument("--mode", required=True, choices=["vertex", "edge", "contract"])
    ap.add_argument("--expect", type=int)
    a = ap.parse_args()
    ok = cex = bad = 0
    for p in a.certs:
        with opener(p) as f:
            for i, line in enumerate(f):
                try:
                    r, n = check(line, a.mode)
                except Exception as exc:  # noqa
                    bad += 1
                    print(f"FAIL {p}:{i+1}: {exc}: {line.strip()}", file=sys.stderr)
                    continue
                if r == "ok":
                    ok += 1
                else:
                    cex += 1
                    print(f"counterexample {p}:{i+1}: {line.split(chr(9))[0]}")
    total = ok + cex + bad
    print(f"lines={total} verified={ok} counterexamples={cex} failed={bad}")
    if a.expect is not None and total != a.expect:
        print(f"LINE COUNT MISMATCH: expected {a.expect}", file=sys.stderr)
        sys.exit(1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
