#!/usr/bin/env python3
"""Independent check of results/extremal/all_M3_4c_0011.tsv.

Usage: verify_0011_certs.py ORIGINAL.tsv NEW.tsv
Checks that NEW lists the same graphs as ORIGINAL in the same order, that the K7
line is unchanged, and that for every other graph M is a matching of three edges
of the graph, the monochromatic edges of the colouring are exactly M, and the
colouring is (0,0,1,1)-defective (colours 0, 1 independent; 2, 3 induce matchings).
Prints "OK <count>" and exits 0 only if everything passes.
"""
import sys

D = (0, 0, 1, 1)


def parse(line):
    head, M, c = line.rstrip("\n").split("\t")
    n, rot = head.split()
    lists = rot.split(",")
    E = set()
    for u, s in enumerate(lists):
        for ch in s:
            v = ord(ch) - 97
            if not (0 <= v < len(lists)) or v == u:
                raise ValueError("bad rotation")
            E.add((min(u, v), max(u, v)))
    if int(n) != len(lists):
        raise ValueError("bad n")
    Ml = [tuple(sorted(map(int, e.split("-")))) for e in M.split(";")]
    return head, E, Ml, c, int(n)


def main(orig, new):
    A = [l for l in open(orig) if l.strip()]
    B = [l for l in open(new) if l.strip()]
    if len(A) != len(B):
        print("FAIL: different number of graphs"); return 1
    for i, (a, b) in enumerate(zip(A, B), 1):
        ha, *_ = parse(a)
        hb, E, M, c, n = parse(b)
        if ha != hb:
            print(f"FAIL graph {i}: graph differs from original"); return 1
        if n == 7:
            if a != b:
                print("FAIL: K7 line changed"); return 1
            continue
        if len(c) != n or set(c) - set("0123"):
            print(f"FAIL graph {i}: malformed colouring"); return 1
        ends = [x for e in M for x in e]
        if len(M) != 3 or len(set(ends)) != 6 or not set(M) <= E:
            print(f"FAIL graph {i}: M is not a 3-edge matching of the graph"); return 1
        mono = {e for e in E if c[e[0]] == c[e[1]]}
        if mono != set(M):
            print(f"FAIL graph {i}: monochromatic edges are not M"); return 1
        deg = [0] * n
        for u, v in mono:
            deg[u] += 1; deg[v] += 1
        if any(deg[v] > D[int(c[v])] for v in range(n)):
            print(f"FAIL graph {i}: not (0,0,1,1)"); return 1
    print(f"OK {len(B)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
