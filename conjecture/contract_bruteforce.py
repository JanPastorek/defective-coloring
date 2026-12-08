#!/usr/bin/env python3
"""Independent brute force for the contraction reading of the conjecture.

For each graph (surftri alpha lines on stdin or in files) it finds the minimum
k <= 3 such that some induced matching M of T with |M| = k gives a
4-colourable T / M.  T / M is built explicitly: the two ends of every edge of
M are merged into one vertex, parallel edges are merged; no loops arise since
M is a matching.  4-colourability is tested by plain backtracking (no SAT, no
shared code with imcheck.c or induced_matching.py).

Prints one JSON summary in the format of imcheck (by_min_M, counterexamples,
by K7) and, with --cex, each graph without a witness.
"""
import argparse
import json
import sys
from itertools import combinations


def parse(line):
    head, body = line.split(None, 1)
    n = int(head)
    adj = [set() for _ in range(n)]
    for i, r in enumerate(body.strip().split(",")):
        for c in r:
            j = ord(c) - 97
            adj[i].add(j); adj[j].add(i)
    return n, adj


def colourable(nv, nbr):
    order = sorted(range(nv), key=lambda v: -len(nbr[v]))
    col = [-1] * nv

    def rec(i, maxc):
        if i == nv:
            return True
        v = order[i]
        used = {col[w] for w in nbr[v]}
        for c in range(min(4, maxc + 2)):
            if c not in used:
                col[v] = c
                if rec(i + 1, max(maxc, c)):
                    return True
        col[v] = -1
        return False
    # order by greedy connectivity for speed
    seen, ordr = set(), []
    for s in order:
        if s in seen:
            continue
        stack = [s]
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v); ordr.append(v)
            stack.extend(sorted(nbr[v] - seen, key=lambda w: len(nbr[w])))
    order[:] = ordr
    return rec(0, -1)


def contract(n, adj, M):
    rep = list(range(n))
    for (u, v) in M:
        rep[v] = u
    ids = {r: i for i, r in enumerate(sorted(set(rep)))}
    nbr = [set() for _ in ids]
    for u in range(n):
        for w in adj[u]:
            a, b = ids[rep[u]], ids[rep[w]]
            if a != b:
                nbr[a].add(b); nbr[b].add(a)
    return len(ids), nbr


def induced_matchings(n, adj, k):
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    for M in combinations(edges, k):
        S = [x for e in M for x in e]
        if len(set(S)) < 2 * k:
            continue
        Ss = set(S); Ms = set(M)
        if any((min(a, b), max(a, b)) not in Ms for a in Ss for b in adj[a] if b in Ss):
            continue
        yield M


def has_k7(n, adj):
    def rec(cand, need):
        if need == 0:
            return True
        cand = list(cand)
        for i, v in enumerate(cand):
            if rec(set(cand[i + 1:]) & adj[v], need - 1):
                return True
        return False
    return rec(set(range(n)), 7)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="*")
    ap.add_argument("--cex")
    ap.add_argument("--label", default="")
    a = ap.parse_args()
    st = {"label": a.label, "mode": "contract-bruteforce", "graphs": 0,
          "by_min_M": {str(k): 0 for k in range(4)}, "counterexamples": 0,
          "counterexamples_containing_K7": 0}
    cx = open(a.cex, "a") if a.cex else None
    streams = [open(f) for f in a.inputs] if a.inputs else [sys.stdin]
    for s in streams:
        for raw in s:
            line = raw.strip()
            if not line or not line[0].isdigit():
                continue
            n, adj = parse(line)
            st["graphs"] += 1
            found = None
            for k in range(4):
                if any(colourable(*contract(n, adj, M)) for M in induced_matchings(n, adj, k)):
                    found = k
                    break
            if found is None:
                st["counterexamples"] += 1
                if has_k7(n, adj):
                    st["counterexamples_containing_K7"] += 1
                if cx:
                    cx.write(line + "\n")
            else:
                st["by_min_M"][str(found)] += 1
    print(json.dumps(st))


if __name__ == "__main__":
    main()
