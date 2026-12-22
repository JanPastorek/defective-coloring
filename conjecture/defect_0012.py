#!/usr/bin/env python3
"""Find a (0,0,1,2)-defective colouring of each graph in a TSV of triangulations.

Input: lines "n rotation ..." (whitespace-separated) as in results/extremal/all_M3_4c.tsv
(rotation = comma-separated neighbour lists, vertices named a, b, c, ...).
Classes 0 and 1 must be independent, class 2 must induce maximum degree <= 1,
class 3 maximum degree <= 2. Exact backtracking (vertices in BFS order, so the
search is complete). Output: "graph<TAB>n<TAB>colouring" with one digit per vertex,
or "graph<TAB>n<TAB>NONE" if no colouring exists. Exit code 1 if any graph has none.
"""
import sys

DEFECT = (0, 0, 1, 2)


def adjacency(rot):
    nb = [[ord(ch) - ord("a") for ch in s] for s in rot.split(",")]
    return [sorted(set(x)) for x in nb]


def find(adj):
    n = len(adj)
    order, seen = [0], {0}
    for v in order:
        for w in adj[v]:
            if w not in seen:
                seen.add(w); order.append(w)
    order += [v for v in range(n) if v not in seen]
    col = [-1] * n
    same = [0] * n  # same-coloured neighbours among coloured vertices

    def rec(i):
        if i == n:
            return True
        v = order[i]
        for k in range(4):
            nbrs = [w for w in adj[v] if col[w] == k]
            if len(nbrs) > DEFECT[k] or any(same[w] + 1 > DEFECT[k] for w in nbrs):
                continue
            col[v] = k; same[v] = len(nbrs)
            for w in nbrs:
                same[w] += 1
            if rec(i + 1):
                return True
            for w in nbrs:
                same[w] -= 1
            col[v] = -1; same[v] = 0
        return False

    return "".join(map(str, col)) if rec(0) else None


def main(path):
    bad = 0
    for g, line in enumerate(l for l in open(path) if l.strip()):
        f = line.split()
        adj = adjacency(f[1])
        assert len(adj) == int(f[0])
        c = find(adj)
        bad += c is None
        print(f"{g + 1}\t{f[0]}\t{c or 'NONE'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
