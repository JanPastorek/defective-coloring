#!/usr/bin/env python3
"""Independent check of `flipsearch --mode certify` output (shares no code with it).

For each line  alpha TAB k TAB u-v;... TAB colours  it checks that the rotation
system is a torus triangulation, that the listed edges are edges of T forming
a matching of size k, that the colouring is a proper 4-colouring of T except
on exactly those edges (so it is a proper colouring of T/M), and, with
--minimal, that no 4-colouring with a monochromatic matching of size k-1
exists (SAT, CaDiCaL).  Prints a summary; exits 1 on any failure."""
import argparse, collections, sys
from verify_candidates import parse, edges_of, check_torus, four_col_sat

ap = argparse.ArgumentParser()
ap.add_argument("files", nargs="+")
ap.add_argument("--minimal", action="store_true")
a = ap.parse_args()
cnt, bad = collections.Counter(), 0
for fn in a.files:
    op = __import__("gzip").open if fn.endswith(".gz") else open
    for line in op(fn, "rt"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        rot, alpha = parse(f[0])
        n, E, k = len(rot), set(edges_of(rot)), int(f[1])
        if k < 0 or f[3] == "-":               # flipsearch could not decide this graph
            cnt[(n, k, False)] += 1
            bad += 1
            continue
        ok = k >= 0 and check_torus(rot)[0]
        M = [] if f[2] == "-" else [tuple(sorted(map(int, e.split("-")))) for e in f[2].split(";")]
        col = [int(c) for c in f[3]]
        ok = ok and len(M) == k and all(e in E for e in M) and len({x for e in M for x in e}) == 2 * k
        ok = ok and len(col) == n and all(0 <= c < 4 for c in col)
        ok = ok and {e for e in E if col[e[0]] == col[e[1]]} == set(M)
        if ok and a.minimal and k > 0:
            ok = not four_col_sat(list(range(n)), sorted(E), max_mono=k - 1)
        cnt[(n, k, ok)] += 1
        bad += not ok
for (n, k, ok), c in sorted(cnt.items()):
    print(f"n={n} k={k} {'OK' if ok else 'FAIL'} {c}")
print("failures:", bad)
sys.exit(1 if bad else 0)
