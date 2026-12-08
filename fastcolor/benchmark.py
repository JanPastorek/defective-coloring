#!/usr/bin/env python3
"""Benchmark the coloring methods on the surftri torus census.

    python fastcolor/benchmark.py --orders 7-12 --big 13 --out fastcolor/results

For every order n and method it reports the number of graphs, the wall time
on one core, graphs per second (a graph counts once and is colored for all
defect vectors), and the fraction of (graph, vector) instances that fell back
to an exact solver.  Every coloring produced is checked with
census/verify_certificates.check_coloring (standard library only, independent
of the solvers); a missing or invalid coloring counts as a failure, and an
undecided instance is never counted as a success.

Methods
  cpsat    CP-SAT on the 0-1 model (census/dc_core.solve), one worker
  sat      SAT with value-symmetry breaking (fastcolor/sat_color.py, CaDiCaL)
  exact    dcfast -m exact: C backtracking only
  ls       dcfast -m ls: greedy, then tabu local search, exact search on failure
  warm     dcfast -m warm: start from the previous graph's coloring in the stream
  inherit  surftri_dc: inherit the parent's coloring in surftri's generation
           tree and repair it locally (time includes generating the graphs;
           the 'surftri alone' row gives the generation time)
The Python methods are run on a random sample when the census is large.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import random
import subprocess
import sys
import time
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "census"))
sys.path.insert(0, os.path.join(ROOT, "fastcolor"))
import verify_certificates as vc  # noqa: E402

DEFECTS = [(0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]
SURFTRI = os.path.join(ROOT, "surftri")


def gen(n, path):
    t = time.time()
    with open(path, "w") as f:
        subprocess.run(["./surftri", "-a", str(n), "1"], cwd=SURFTRI, stdout=f,
                       stderr=subprocess.DEVNULL, check=True)
    return time.time() - t


def _check_chunk(args):
    lines, toks = args
    bad = 0
    for line, tl in zip(lines, toks):
        nv, adj = vc.read_graph(line, 1)
        for d, tok in zip(DEFECTS, tl.split("\t")):
            if not (tok[:1] in "GWLPRE" and len(tok) > 1 and vc.check_coloring(nv, adj, tok[1:], list(d))):
                bad += 1
    return bad


def verify_stream(lines, toks, jobs):
    assert len(lines) == len(toks)
    step = 20000
    chunks = [(lines[i:i + step], toks[i:i + step]) for i in range(0, len(lines), step)]
    with Pool(jobs) as p:
        return sum(p.imap_unordered(_check_chunk, chunks))


def run_python(method, lines):
    from dc_core import parse_surftri_ascii, solve, FEASIBLE
    if method == "sat":
        from sat_color import color_sat
    bad = 0
    t = time.time()
    for line in lines:
        adj = parse_surftri_ascii(line)
        for d in DEFECTS:
            if method == "cpsat":
                st, col = solve(adj, d, 30.0)
                col = col if st == FEASIBLE else None
            else:
                col = color_sat(adj, d)
            if col is None or not vc.check_coloring(len(adj), adj, "".join(map(str, col)), list(d)):
                bad += 1
    return time.time() - t, bad


def run_c(method, path, n):
    if method == "inherit":
        cmd = ["./surftri_dc", "-a", str(n), "1"]
        t = time.time()
        p = subprocess.run(cmd, cwd=SURFTRI, capture_output=True, text=True, check=True)
        wall = time.time() - t
        out = p.stdout.splitlines()
        toks = [l[3:] for l in out if l.startswith("#@ ")]
        glines = [l for l in out if l and not l.startswith("#")]
        stats = json.loads(next(l for l in p.stderr.splitlines() if l.startswith("{")))["plugin_dcolor"]
    else:
        with open(path) as f:
            t = time.time()
            p = subprocess.run([os.path.join(ROOT, "fastcolor", "dcfast"), "-m", method]
                               + [",".join(map(str, d)) for d in DEFECTS],
                               stdin=f, capture_output=True, text=True, check=True)
            wall = time.time() - t
        toks = p.stdout.splitlines()
        glines = None
        stats = json.loads(p.stderr.strip().splitlines()[-1])["vectors"]
    fallback = sum(s.get("E", 0) + s.get("I", 0) + s.get("U", 0) for s in stats)
    if method == "exact":
        fallback = sum(s["E"] + s["I"] + s["U"] for s in stats)
    undecided = sum(s.get("I", 0) + s.get("U", 0) for s in stats)
    return wall, toks, glines, fallback, undecided, stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orders", default="7-12")
    ap.add_argument("--big", default="13", help="orders run with the C methods only ('' for none)")
    ap.add_argument("--sample", type=int, default=3000,
                    help="graphs per order for cpsat/sat when the census is larger")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="verification processes")
    ap.add_argument("--out", default=os.path.join(ROOT, "fastcolor", "results"))
    ap.add_argument("--tmp", default="/tmp")
    a = ap.parse_args()
    lo, hi = (int(t) for t in a.orders.split("-"))
    big = [int(t) for t in a.big.split(",") if t]
    os.makedirs(a.out, exist_ok=True)
    rows = []

    def emit(r):
        rows.append(r)
        print(json.dumps(r), flush=True)

    for n in list(range(lo, hi + 1)) + big:
        path = os.path.join(a.tmp, f"bench_t{n}.txt")
        tgen = gen(n, path)
        with open(path) as f:
            lines = [l.strip() for l in f if l.strip()]
        N = len(lines)
        emit({"n": n, "method": "surftri alone", "graphs": N, "wall_s": round(tgen, 3),
              "graphs_per_s": round(N / tgen) if tgen else None})
        methods = ["exact", "ls", "warm", "inherit"]
        if n not in big:
            methods = ["cpsat", "sat"] + methods
        for m in methods:
            if m in ("cpsat", "sat"):
                sample = lines if N <= a.sample else random.Random(n).sample(lines, a.sample)
                wall, bad = run_python(m, sample)
                emit({"n": n, "method": m, "graphs": len(sample), "sampled": len(sample) < N,
                      "wall_s": round(wall, 3), "graphs_per_s": round(len(sample) / wall, 1),
                      "us_per_instance": round(wall / len(sample) / 3 * 1e6, 1),
                      "exact_fallback_frac": 1.0, "failed": bad})
                continue
            wall, toks, glines, fb, und, stats = run_c(m, path, n)
            if glines is not None and glines != lines:
                raise SystemExit(f"n={n}: surftri_dc graph lines differ from surftri")
            bad = verify_stream(lines, toks, a.jobs)
            emit({"n": n, "method": m, "graphs": len(toks), "sampled": False,
                  "wall_s": round(wall, 3), "graphs_per_s": round(len(toks) / wall),
                  "us_per_instance": round(wall / len(toks) / 3 * 1e6, 2),
                  "exact_fallback": fb, "exact_fallback_frac": fb / (3 * len(toks)),
                  "undecided": und, "failed": bad, "stages": stats})
        del lines
        os.remove(path)

    meta = {"platform": platform.platform(), "python": platform.python_version(),
            "cpu": subprocess.run(["sh", "-c", "grep -m1 'model name' /proc/cpuinfo"],
                                  capture_output=True, text=True).stdout.strip(),
            "defects": DEFECTS}
    with open(os.path.join(a.out, "benchmark.json"), "w") as f:
        json.dump({"meta": meta, "rows": rows}, f, indent=1)
    with open(os.path.join(a.out, "benchmark.md"), "w") as f:
        f.write("| $n$ | method | graphs | wall (s) | graphs/s | µs per (graph, vector) "
                "| exact fallback | failed |\n|---|---|---|---|---|---|---|---|\n")
        for r in rows:
            fb = r.get("exact_fallback_frac")
            f.write(f"| {r['n']} | {r['method']}{' (sample)' if r.get('sampled') else ''} | {r['graphs']} "
                    f"| {r['wall_s']} | {r['graphs_per_s']} | {r.get('us_per_instance', '')} "
                    f"| {'' if fb is None else f'{100 * fb:.4f} %'} | {r.get('failed', '')} |\n")
        f.write(f"\nOne core of: {meta['cpu']}. Defect vectors: {DEFECTS}. "
                "'failed' counts (graph, vector) instances without a coloring that passes "
                "census/verify_certificates.check_coloring.\n")


if __name__ == "__main__":
    main()
