#!/usr/bin/env python3
"""Benchmark and cross-check decision procedures for (d_1,...,d_k)-colorability.

Methods
  cpsat        dc_core.solve: the 0-1 model of the paper, CP-SAT, 1 worker (the census default)
  cpsat_enf    same model written with enforcement literals (sum_{u in N(v)} x_{u,i} <= d_i
               only if x_{v,i}), presolve off, 1 worker
  sat          the same 0-1 model as CNF (sequential-counter cardinality encoding,
               every clause guarded by -x_{v,i}), solved with CaDiCaL 1.9.5 via PySAT
  dfs          census/dcsolve.c (exact backtracking) through ctypes, Python parsing included
  dfs_stream   census/dcsolve.c stand-alone, reading surftri lines directly (no Python)

Usage
  surftri -a 12 1 > n12.txt
  python census/bench_solvers.py --input n12.txt --sample 2000 --seed 1 \
      --defects 0,1,1,1 0,0,1,2 --methods cpsat cpsat_enf sat dfs dfs_stream --json out.json

With --crosscheck every method is run on every sampled graph and the statuses
must agree; every coloring returned is re-checked with an independent check.
The program exits 1 on any disagreement or invalid coloring.
"""
from __future__ import annotations

import argparse
import ctypes
import json
import os
import platform
import random
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from dc_core import FEASIBLE, INFEASIBLE, UNKNOWN, parse_surftri_ascii, solve as cpsat_solve  # noqa: E402


# ---------------------------------------------------------------- helpers
def valid(adj, col, d):
    return col is not None and len(col) == len(adj) and all(
        0 <= col[v] < len(d) and sum(col[u] == col[v] for u in adj[v]) <= d[col[v]]
        for v in range(len(adj)))


def build_dcsolve(outdir):
    src = os.path.join(HERE, "dcsolve.c")
    so, exe = os.path.join(outdir, "libdcsolve.so"), os.path.join(outdir, "dcsolve")
    subprocess.run(["gcc", "-O2", "-shared", "-fPIC", "-DDC_LIBRARY", "-o", so, src], check=True)
    subprocess.run(["gcc", "-O2", "-o", exe, src], check=True)
    return so, exe


# ---------------------------------------------------------------- methods
def m_cpsat_enf(adj, d, time_limit=30.0):
    from ortools.sat.python import cp_model
    n, k = len(adj), len(d)
    m = cp_model.CpModel()
    x = [[m.NewBoolVar("") for _ in range(k)] for _ in range(n)]
    for v in range(n):
        m.AddExactlyOne(x[v])
        for i in range(k):
            if d[i] < len(adj[v]):
                m.Add(sum(x[u][i] for u in adj[v]) <= d[i]).OnlyEnforceIf(x[v][i])
    s = cp_model.CpSolver()
    s.parameters.num_workers = 1
    s.parameters.cp_model_presolve = False
    s.parameters.max_time_in_seconds = time_limit
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return FEASIBLE, [next(i for i in range(k) if s.BooleanValue(x[v][i])) for v in range(n)]
    return (INFEASIBLE, None) if st == cp_model.INFEASIBLE else (UNKNOWN, None)


def m_sat(adj, d):
    from pysat.card import CardEnc, EncType
    from pysat.formula import IDPool
    from pysat.solvers import Solver
    n, k = len(adj), len(d)
    pool = IDPool()
    x = [[pool.id(("x", v, i)) for i in range(k)] for v in range(n)]
    cls = []
    for v in range(n):
        cls.append(x[v][:])
        for i in range(k):
            for j in range(i + 1, k):
                cls.append([-x[v][i], -x[v][j]])
    for v in range(n):
        for i in range(k):
            if d[i] >= len(adj[v]):
                continue
            lits = [x[u][i] for u in adj[v]]
            if d[i] == 0:
                cls.extend([-x[v][i], -l] for l in lits)
                continue
            enc = CardEnc.atmost(lits=lits, bound=d[i], vpool=pool, encoding=EncType.seqcounter)
            cls.extend([-x[v][i]] + c for c in enc.clauses)
    with Solver(name="cadical195", bootstrap_with=cls) as s:
        if not s.solve():
            return INFEASIBLE, None
        model = set(l for l in s.get_model() if l > 0)
        return FEASIBLE, [next(i for i in range(k) if x[v][i] in model) for v in range(n)]


class DFS:
    def __init__(self, so):
        self.lib = ctypes.CDLL(so)
        f = self.lib.dc_solve
        P = ctypes.POINTER
        f.argtypes = [ctypes.c_int, P(ctypes.c_int), P(ctypes.c_int), ctypes.c_int, P(ctypes.c_int),
                      P(ctypes.c_int), ctypes.c_longlong, P(ctypes.c_longlong)]
        f.restype = ctypes.c_int

    def __call__(self, adj, d, node_limit=0):
        n = len(adj)
        off = [0]
        nb = []
        for a in adj:
            nb.extend(a)
            off.append(len(nb))
        Off = (ctypes.c_int * len(off))(*off)
        Nb = (ctypes.c_int * max(1, len(nb)))(*nb)
        D = (ctypes.c_int * len(d))(*d)
        col = (ctypes.c_int * max(1, n))()
        nodes = ctypes.c_longlong(0)
        r = self.lib.dc_solve(n, Off, Nb, len(d), D, col, node_limit, ctypes.byref(nodes))
        if r == 1:
            return FEASIBLE, list(col[:n])
        if r == 0:
            return INFEASIBLE, None
        if r == -1:
            return UNKNOWN, None
        raise ValueError("bad input to dc_solve")


# ---------------------------------------------------------------- driver
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="surftri -a output")
    ap.add_argument("--sample", type=int, default=0, help="random sample size (0 = all graphs)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--defects", nargs="+", default=["0,1,1,1", "0,0,1,2"])
    ap.add_argument("--methods", nargs="+", default=["cpsat", "cpsat_enf", "sat", "dfs", "dfs_stream"])
    ap.add_argument("--crosscheck", action="store_true", help="require identical statuses across methods")
    ap.add_argument("--genus", type=int, default=1)
    ap.add_argument("--json", default="")
    a = ap.parse_args(argv)

    lines = [s.strip() for s in open(a.input) if s.strip() and not s.startswith("#")]
    if a.sample and a.sample < len(lines):
        lines = random.Random(a.seed).sample(lines, a.sample)
    graphs = [parse_surftri_ascii(s, genus=a.genus) for s in lines]
    defects = [tuple(int(t) for t in s.split(",")) for s in a.defects]
    tmp = tempfile.mkdtemp()
    so, exe = build_dcsolve(tmp)
    dfs = DFS(so)
    fns = {"cpsat": lambda g, d: cpsat_solve(g, d, 30.0), "cpsat_enf": m_cpsat_enf,
           "sat": m_sat, "dfs": dfs}

    results = {"input": os.path.basename(a.input), "n_graphs": len(lines), "seed": a.seed,
               "sample": a.sample, "python": platform.python_version(), "cpu": platform.processor(),
               "rows": []}
    try:
        import ortools, pysat
        results["ortools"], results["pysat"] = ortools.__version__, pysat.__version__
    except ImportError:
        pass
    statuses = {}
    bad = 0
    for d in defects:
        for m in a.methods:
            t0, c0 = time.perf_counter(), time.process_time()
            cnt = {FEASIBLE: 0, INFEASIBLE: 0, UNKNOWN: 0}
            st_list = []
            if m == "dfs_stream":
                with tempfile.NamedTemporaryFile("w", delete=False) as f:
                    f.write("\n".join(lines) + "\n")
                t0, c0 = time.perf_counter(), time.process_time()
                out = subprocess.run([exe, ",".join(map(str, d))], stdin=open(f.name), capture_output=True,
                                     text=True, check=True).stdout.split("\n")[:-1]
                wall = time.perf_counter() - t0
                cpu = wall  # single-threaded child; wall time is the honest figure here
                for g, tok in zip(graphs, out):
                    if tok == "I":
                        st = INFEASIBLE
                    elif tok == "U":
                        st = UNKNOWN
                    else:
                        st = FEASIBLE
                        if not valid(g, [int(c) for c in tok], d):
                            bad += 1
                    cnt[st] += 1
                    st_list.append(st)
                os.unlink(f.name)
            else:
                fn = fns[m]
                for g in graphs:
                    st, col = fn(g, d)
                    if st == FEASIBLE and not valid(g, col, d):
                        bad += 1
                    cnt[st] += 1
                    st_list.append(st)
                wall, cpu = time.perf_counter() - t0, time.process_time() - c0
            statuses[(d, m)] = st_list
            row = {"defects": list(d), "method": m, "counts": cnt, "wall_s": round(wall, 4),
                   "us_per_graph": round(1e6 * wall / len(graphs), 1)}
            results["rows"].append(row)
            print(f"{','.join(map(str, d)):>9} {m:>10}: {row['us_per_graph']:>10.1f} us/graph  {cnt}",
                  flush=True)
    disagree = 0
    if a.crosscheck:
        for d in defects:
            ref = statuses[(d, a.methods[0])]
            for m in a.methods[1:]:
                for i, (s1, s2) in enumerate(zip(ref, statuses[(d, m)])):
                    if s1 != s2 and UNKNOWN not in (s1, s2):
                        disagree += 1
                        print(f"DISAGREE {d} graph {i}: {a.methods[0]}={s1} {m}={s2}", file=sys.stderr)
    results["invalid_colorings"], results["disagreements"] = bad, disagree
    if a.json:
        with open(a.json, "w") as f:
            json.dump(results, f, indent=1)
    if bad or disagree:
        print(f"FAIL invalid_colorings={bad} disagreements={disagree}")
        return 1
    print(f"OK invalid_colorings=0 disagreements=0 graphs={len(graphs)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
