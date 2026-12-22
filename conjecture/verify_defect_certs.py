#!/usr/bin/env python3
"""Independent check of defect-colouring certificates.

Usage: verify_defect_certs.py GRAPHS.tsv CERTS.tsv d1 d2 d3 d4
GRAPHS.tsv: "n rotation ..." lines (whitespace-separated) (rotation as in all_M3_4c.tsv).
CERTS.tsv:  "graph<TAB>n<TAB>colouring" lines, graph numbered from 1 in GRAPHS order.
Checks, from the edge set alone, that every graph has a certificate, that it uses
colours 0..3 on all n vertices, and that every vertex of colour k has at most d_k
neighbours of colour k. Prints "OK <count>" and exits 0 only if all pass.
"""
import sys


def edges(rot):
    lists = rot.split(",")
    E = set()
    for u, s in enumerate(lists):
        for ch in s:
            v = ord(ch) - 97
            if not 0 <= v < len(lists) or v == u:
                raise ValueError("bad vertex")
            E.add((min(u, v), max(u, v)))
    return len(lists), E


def main(gpath, cpath, d):
    graphs = [l.split() for l in open(gpath) if l.strip()]
    certs = {}
    for l in open(cpath):
        if l.strip():
            g, n, c = l.rstrip("\n").split("\t")
            certs[int(g)] = (int(n), c)
    if sorted(certs) != list(range(1, len(graphs) + 1)):
        print("FAIL: certificate list does not match graph list"); return 1
    for i, f in enumerate(graphs, 1):
        n, E = edges(f[1])
        cn, c = certs[i]
        if n != int(f[0]) or cn != n or len(c) != n or set(c) - set("0123"):
            print(f"FAIL graph {i}: malformed"); return 1
        cnt = [0] * n
        for u, v in E:
            if c[u] == c[v]:
                cnt[u] += 1; cnt[v] += 1
        for v in range(n):
            if cnt[v] > d[int(c[v])]:
                print(f"FAIL graph {i}: vertex {v} colour {c[v]} has {cnt[v]} same-coloured neighbours"); return 1
    print(f"OK {len(graphs)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3:7]]))
