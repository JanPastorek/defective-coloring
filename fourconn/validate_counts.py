#!/usr/bin/env python3
"""Validate surftri_4c against an independent filter of the full surftri output.

For each n, runs the unmodified generator `surftri -a n 1 [res/mod]`, keeps the
graphs whose vertex connectivity (igraph, computed from scratch) is >= 4, and
compares with the output of `surftri_4c -a n 1 [res/mod]`:

  * counts must be equal;
  * every surftri_4c graph must itself have vertex connectivity >= 4;
  * for n <= --canon-max, the two lists must be equal as multisets of
    canonical codes of the embedded graphs (min over all darts and both
    orientations of a BFS code, as in plantri), i.e. the same isomorphism
    classes of embeddings, each exactly once.

(Line-by-line equality is not expected: surftri writes the code by BFS from
firstedge[0], and firstedge[] depends on which extensions were tried and
undone at the node, which the plugin changes.  The embedding is the same.)

Usage: validate_counts.py --surftri-dir ../surftri 7 8 9 10 11 12 [--mod M]
With --mod M, each n is split into M parts (res = 0..M-1), run in parallel,
and the parts are compared separately (this also checks that res/mod splitting
is still a partition when the plugin prunes).
"""
import argparse
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import igraph as ig


def parse_alpha(line):
    head, body = line.split(None, 1)
    n = int(head)
    edges = set()
    for i, nbrs in enumerate(body.strip().split(",")):
        for c in nbrs:
            j = ord(c) - ord("a")
            if i == j:
                raise ValueError("loop")
            edges.add((min(i, j), max(i, j)))
    return n, sorted(edges)


def is_4connected(line):
    n, edges = parse_alpha(line)
    assert len(edges) == 3 * n, "not a torus triangulation (E != 3V)"
    g = ig.Graph(n=n, edges=edges)
    return g.vertex_connectivity() >= 4


def rotation(line):
    head, body = line.split(None, 1)
    return [[ord(c) - 97 for c in nb] for nb in body.strip().split(",")]


def canonical_code(line):
    rot = rotation(line)
    pos = [{w: k for k, w in enumerate(r)} for r in rot]
    best = None
    for u0 in range(len(rot)):
        for v0 in rot[u0]:
            for o in (1, -1):
                number = {u0: 1, v0: 2}
                order = [u0, v0]
                back = {u0: v0, v0: u0}
                out = []
                i = 0
                while i < len(order):
                    u = order[i]; i += 1
                    r = rot[u]; d = len(r); k = pos[u][back[u]]
                    for _ in range(d):
                        w = r[k]
                        if w not in number:
                            number[w] = len(order) + 1
                            order.append(w)
                            back[w] = u
                        out.append(number[w])
                        k = (k + o) % d
                    out.append(0)
                    if best is not None and out > best[:len(out)]:
                        break
                else:
                    if best is None or out < best:
                        best = out
    return tuple(best)


def run(cmd, cwd):
    out = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=True)
    return [l for l in out.stdout.splitlines() if l.strip()], out.stderr


def one_part(args):
    sdir, n, res, mod, canon_max = args
    tail = [f"{res}/{mod}"] if mod > 1 else []
    full, _ = run(["./surftri", "-a", str(n), "1", *tail], sdir)
    four, err = run(["./surftri_4c", "-a", str(n), "1", *tail], sdir)
    filt = [l for l in full if is_4connected(l)]
    same = len(filt) == len(four) and all(is_4connected(l) for l in four)
    if same and n <= canon_max:
        same = sorted(map(canonical_code, filt)) == sorted(map(canonical_code, four))
    return n, res, len(full), len(filt), len(four), same


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ns", type=int, nargs="+")
    ap.add_argument("--surftri-dir", default="../surftri")
    ap.add_argument("--mod", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--canon-max", type=int, default=11)
    a = ap.parse_args()
    tasks = [(a.surftri_dir, n, r, a.mod, a.canon_max) for n in a.ns for r in range(a.mod)]
    ok = True
    tot = {}
    with ProcessPoolExecutor(a.jobs) as ex:
        for n, res, nf, nfilt, n4, same in ex.map(one_part, tasks):
            t = tot.setdefault(n, [0, 0, 0, True])
            t[0] += nf; t[1] += nfilt; t[2] += n4; t[3] &= same
    print("n\tall_triangulations\tfilter(conn>=4)\tsurftri_4c\tmatch")
    for n in sorted(tot):
        nf, nfilt, n4, same = tot[n]
        print(f"{n}\t{nf}\t{nfilt}\t{n4}\t{same}")
        ok &= same and nfilt == n4
    print("ALL MATCH" if ok else "MISMATCH")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
