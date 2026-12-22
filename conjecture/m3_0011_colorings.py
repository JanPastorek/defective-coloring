#!/usr/bin/env python3
"""For each graph of results/extremal/all_M3_4c.tsv other than K7, find a
(0,0,1,1)-defective 4-colouring with exactly three monochromatic edges.

Classes 0 and 1 are independent, classes 2 and 3 induce matchings, and the
monochromatic edges number at most 3 (so they form a matching M with |M| <= 3,
and |M| = 3 because these graphs need three). Exact backtracking. K7 is not
(0,0,1,1)-colourable; its line is copied unchanged. Output has the same format as
the input: "n rotation<TAB>M<TAB>colouring". Exit code 1 if a graph has none.
"""
import sys

DEFECT = (0, 0, 1, 1)
MAXMONO = 3


def adjacency(rot):
    return [sorted({ord(ch) - 97 for ch in s}) for s in rot.split(",")]


def find(adj):
    n = len(adj)
    order, seen = [0], {0}
    for v in order:
        for w in adj[v]:
            if w not in seen:
                seen.add(w); order.append(w)
    col, same, mono = [-1] * n, [0] * n, [0]

    def rec(i):
        if i == n:
            return True
        v = order[i]
        for k in range(4):
            nb = [w for w in adj[v] if col[w] == k]
            if len(nb) > DEFECT[k] or any(same[w] >= DEFECT[k] for w in nb) or mono[0] + len(nb) > MAXMONO:
                continue
            col[v], same[v] = k, len(nb); mono[0] += len(nb)
            for w in nb:
                same[w] += 1
            if rec(i + 1):
                return True
            for w in nb:
                same[w] -= 1
            col[v], same[v] = -1, 0; mono[0] -= len(nb)
        return False

    return col if rec(0) else None


def main(path):
    bad = 0
    for line in open(path):
        if not line.strip():
            continue
        head, M, c = line.rstrip("\n").split("\t")
        n, rot = head.split()
        if n == "7":
            print(line.rstrip("\n")); continue
        adj = adjacency(rot)
        col = find(adj)
        if col is None:
            bad += 1; print(f"{head}\tNONE\tNONE"); continue
        E = sorted({(min(u, v), max(u, v)) for u in range(len(adj)) for v in adj[u] if col[u] == col[v]})
        print(f"{head}\t{';'.join(f'{u}-{v}' for u, v in E)}\t{''.join(map(str, col))}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
