#!/usr/bin/env python3
"""Check (d_1,...,d_k)-colorability of every graph in a surftri ASCII stream and
write coloring certificates plus a manifest per defect vector.

Typical use (one shard of the n=14 torus census, piped straight from surftri):

    surftri -a 14 1 3/200 | python census/run_census.py --order 14 --shard 3/200 \
        --source-cmd "surftri -a 14 1 3/200" --defects 0,1,1,1 0,0,1,2 0,0,0,3 \
        --out-dir results --jobs 8

Outputs, for each defect vector D (written as e.g. d0012):
  results/n14/d0012/shard0003-0200.cert.gz   one line per input graph, in input
                                             order: the coloring as a digit
                                             string, or '-' if none was found
  results/n14/d0012/shard0003-0200.json      manifest (counts, hashes, versions,
                                             timings, parameters)
  results/n14/d0012/shard0003-0200.nonfeasible.jsonl
                                             every graph whose final status is
                                             INFEASIBLE or UNKNOWN
UNKNOWN (time limit reached) is always reported separately and never counted
as infeasible.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import platform
import resource
import socket
import subprocess
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_core import FEASIBLE, INFEASIBLE, UNKNOWN, parse_surftri_ascii, solve  # noqa: E402

_CFG = {}


def _init(cfg):
    _CFG.update(cfg)


def _work(item):
    idx, line = item
    adj = parse_surftri_ascii(line, genus=_CFG["genus"])
    out = []
    if _CFG["solver"] == "dfs":
        from dc_fast import solve as dfs_solve
        for d in _CFG["defects"]:
            st, col = dfs_solve(adj, d, _CFG["node_limit"])
            out.append((st, "".join(map(str, col)) if col else None, False))
        return idx, line, out
    for d in _CFG["defects"]:
        st, col = solve(adj, d, _CFG["time_limit"])
        retried = False
        if st == UNKNOWN and _CFG["retry_time_limit"] > _CFG["time_limit"]:
            retried = True
            st, col = solve(adj, d, _CFG["retry_time_limit"])
        out.append((st, "".join(map(str, col)) if col else None, retried))
    return idx, line, out


def dname(d):
    return "d" + "".join(map(str, d))


def versions():
    import networkx  # noqa: F401  (recorded because the legacy script used it)
    import ortools
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                                cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip()
    except OSError:
        commit = ""
    return {
        "python": platform.python_version(),
        "ortools": ortools.__version__,
        "networkx": networkx.__version__,
        "platform": platform.platform(),
        "hostname": socket.gethostname(),
        "git_commit": commit,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", default="-", help="surftri -a output file, or - for stdin")
    ap.add_argument("--order", type=int, required=True, help="number of vertices n")
    ap.add_argument("--genus", type=int, default=1, help="orientable genus (Euler check); default 1")
    ap.add_argument("--shard", default="0/1", help="res/mod label of this slice (as passed to surftri)")
    ap.add_argument("--source-cmd", default="", help="exact command that produced the input")
    ap.add_argument("--surftri-version", default="0.989", help="surftri version string")
    ap.add_argument("--defects", nargs="+", required=True, help="defect vectors such as 0,0,1,2")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--time-limit", type=float, default=30.0, help="CP-SAT limit per solve (s)")
    ap.add_argument("--retry-time-limit", type=float, default=600.0,
                    help="second attempt for UNKNOWN results (s); <= time-limit disables")
    ap.add_argument("--solver", choices=["cpsat", "dfs"], default="cpsat",
                    help="cpsat: 0-1 model with CP-SAT; dfs: exact backtracking (census/dcsolve.c)")
    ap.add_argument("--node-limit", type=int, default=0,
                    help="dfs only: search-node limit per solve, 0 = none (exhaustive)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--chunksize", type=int, default=200)
    a = ap.parse_args(argv)

    defects = [tuple(int(t) for t in s.split(",")) for s in a.defects]
    res, mod = (int(t) for t in a.shard.split("/"))
    tag = f"shard{res:04d}-{mod:04d}"
    paths = {}
    for d in defects:
        dd = os.path.join(a.out_dir, f"n{a.order}", dname(d))
        os.makedirs(dd, exist_ok=True)
        paths[d] = os.path.join(dd, tag)

    fin = sys.stdin if a.input == "-" else open(a.input)
    in_hash = hashlib.sha256()
    n_graphs = 0

    def items():
        nonlocal n_graphs
        for line in fin:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            in_hash.update((s + "\n").encode())
            yield n_graphs, s
            n_graphs += 1

    certs = {d: gzip.open(paths[d] + ".cert.gz.part", "wt", compresslevel=6) for d in defects}
    nonf = {d: open(paths[d] + ".nonfeasible.jsonl.part", "w") for d in defects}
    counts = {d: {FEASIBLE: 0, INFEASIBLE: 0, UNKNOWN: 0} for d in defects}
    retried = {d: 0 for d in defects}
    t0 = time.time()
    cfg = {"defects": defects, "time_limit": a.time_limit,
           "retry_time_limit": a.retry_time_limit, "genus": a.genus,
           "solver": a.solver, "node_limit": a.node_limit}
    with Pool(a.jobs, initializer=_init, initargs=(cfg,)) as pool:
        for idx, line, out in pool.imap(_work, items(), chunksize=a.chunksize):
            for d, (st, col, rt) in zip(defects, out):
                counts[d][st] += 1
                retried[d] += rt
                certs[d].write((col or "-") + "\n")
                if st != FEASIBLE:
                    nonf[d].write(json.dumps({"index": idx, "status": st, "graph": line}) + "\n")
                    nonf[d].flush()
    wall = time.time() - t0
    ru_s, ru_c = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = ru_s.ru_utime + ru_s.ru_stime + ru_c.ru_utime + ru_c.ru_stime

    ver = versions()
    if a.solver == "dfs":
        from dc_fast import source_sha256
        solver_detail = {"source": "census/dcsolve.c", "source_sha256": source_sha256(),
                         "node_limit": a.node_limit}
    else:
        solver_detail = {"time_limit_s": a.time_limit, "retry_time_limit_s": a.retry_time_limit}
    for d in defects:
        certs[d].close()
        nonf[d].close()
        os.replace(paths[d] + ".cert.gz.part", paths[d] + ".cert.gz")
        os.replace(paths[d] + ".nonfeasible.jsonl.part", paths[d] + ".nonfeasible.jsonl")
        with gzip.open(paths[d] + ".cert.gz", "rb") as f:
            cert_hash = hashlib.sha256(f.read()).hexdigest()
        man = {
            "schema": 1,
            "order": a.order, "genus": a.genus, "shard": a.shard, "defects": list(d),
            "source_cmd": a.source_cmd, "surftri_version": a.surftri_version,
            "input_sha256": in_hash.hexdigest(), "n_graphs": n_graphs,
            "counts": counts[d], "retried_after_unknown": retried[d],
            "cert_file": os.path.basename(paths[d] + ".cert.gz"),
            "cert_sha256_uncompressed": cert_hash,
            "time_limit_s": a.time_limit, "retry_time_limit_s": a.retry_time_limit,
            "solver": a.solver,
            "solver_detail": solver_detail,
            "cpsat_workers_per_solve": 1, "jobs": a.jobs,
            "wall_time_s": round(wall, 2),
            "cpu_time_s_all_defects": round(cpu, 2),
            "versions": ver,
            "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        }
        with open(paths[d] + ".json", "w") as f:
            json.dump(man, f, indent=1)
        print(f"n={a.order} {a.shard} {d}: {n_graphs} graphs {counts[d]} retried={retried[d]}",
              file=sys.stderr)
    bad = any(counts[d][FEASIBLE] != n_graphs for d in defects)
    return 2 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
