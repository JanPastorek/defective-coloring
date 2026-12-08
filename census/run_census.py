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

Methods (--method):
  exact    the exact solver chosen by --solver (cpsat or dfs) on every graph
           (the original checker; default).
  fast     the C program fastcolor/dcfast (greedy, tabu local search, then
           exact backtracking); --solver is called only for graphs that dcfast
           did not color.  Reads a plain `surftri -a` stream.
  inherit  reads the stream of surftri_dc (surftri with plugin_dcolor.c),
           which colors every triangulation by inheriting its parent's
           coloring in the generation tree and repairing it locally; the
           colorings arrive as '#@' comment lines before each graph line.
           --solver is called only for graphs the plugin did not color.
           The graph lines (all non-comment lines) are the plain `surftri -a`
           output, so input_sha256 is the same as for the other methods.
In every method a coloring counts only if it passes the check in this script
and, afterwards, census/verify_certificates.py.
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


def _solve_one(adj, d, cfg):
    """The exact solver chosen by --solver; returns (status, coloring, retried, stage)."""
    if cfg["solver"] == "dfs":
        from dc_fast import solve as dfs_solve
        st, col = dfs_solve(adj, d, cfg["node_limit"])
        if st != UNKNOWN:
            return st, ("".join(map(str, col)) if col else None), False, "dfs"
        # The deterministic backtracking has a heavy tail: some instances
        # exhaust the node limit although CP-SAT colors them in milliseconds.
        # Hand them to CP-SAT before reporting UNKNOWN.
    st, col = solve(adj, d, cfg["time_limit"])
    retried = False
    if st == UNKNOWN and cfg["retry_time_limit"] > cfg["time_limit"]:
        retried = True
        st, col = solve(adj, d, cfg["retry_time_limit"])
    return st, ("".join(map(str, col)) if col else None), retried, "cpsat"


def _work(item):
    idx, line = item
    adj = parse_surftri_ascii(line, genus=_CFG["genus"])
    return idx, line, [_solve_one(adj, d, _CFG) for d in _CFG["defects"]]


# stage tags written by fastcolor/dcfast and surftri/plugin_dcolor.c
STAGES = {"G": "greedy", "W": "warm", "L": "local_search", "P": "inherited",
          "R": "inherited_repaired", "E": "exact_backtracking"}


def _valid(adj, d, col):
    return all(sum(col[u] == col[v] for u in adj[v]) <= d[col[v]] for v in range(len(adj)))


def _from_tokens(idx, line, toks, cfg):
    """Turn dcfast / plugin tokens into results; CP-SAT for the undecided ones.

    The C programs check every coloring before printing it, and
    verify_certificates.py checks it again independently; with --recheck this
    script checks it a third time (slower)."""
    if len(toks) != len(cfg["defects"]):
        raise RuntimeError(f"graph {idx}: expected {len(cfg['defects'])} tokens, got {toks!r}")
    nv = int(line.split(None, 1)[0])
    adj = None
    out = []
    for d, tok in zip(cfg["defects"], toks):
        tag, colstr = tok[:1], tok[1:]
        if tag in STAGES:
            if len(colstr) != nv:
                raise RuntimeError(f"graph {idx}: coloring {tok!r} has the wrong length")
            if cfg["recheck"]:
                if adj is None:
                    adj = parse_surftri_ascii(line, genus=cfg["genus"])
                col = [int(c) for c in colstr]
                if max(col) >= len(d) or not _valid(adj, d, col):
                    raise RuntimeError(f"graph {idx}: invalid coloring {tok!r} for {d}")
            out.append((FEASIBLE, colstr, False, tag))
        elif tag in ("I", "U"):
            # dcfast's own exact search is not trusted for INFEASIBLE: --solver decides
            if adj is None:
                adj = parse_surftri_ascii(line, genus=cfg["genus"])
            out.append(_solve_one(adj, d, cfg))
        else:
            raise RuntimeError(f"graph {idx}: bad token {tok!r}")
    return out


def _dcfast_path():
    here = os.path.dirname(os.path.abspath(__file__))
    return os.environ.get("DCFAST", os.path.join(here, "..", "fastcolor", "dcfast"))


def iter_fast(items, cfg, seed):
    """Pipe the graph lines through dcfast; yield (idx, line, results)."""
    import collections
    import threading
    cmd = [_dcfast_path(), "-m", "ls", "-s", str(seed)] + [",".join(map(str, d)) for d in cfg["defects"]]
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    pending = collections.deque()
    lock = threading.Lock()

    def feed():
        try:
            for idx, line in items:
                with lock:
                    pending.append((idx, line))
                p.stdin.write(line + "\n")
        finally:
            p.stdin.close()

    th = threading.Thread(target=feed, daemon=True)
    th.start()
    for outline in p.stdout:
        with lock:
            idx, line = pending.popleft()
        yield idx, line, _from_tokens(idx, line, outline.rstrip("\n").split("\t"), cfg)
    th.join()
    if p.wait() != 0 or pending:
        raise RuntimeError(f"dcfast failed (exit {p.returncode}, {len(pending)} graphs unanswered)")


def iter_inherit(fin, cfg, hasher, counter):
    """Read a surftri_dc stream; yield (idx, line, results)."""
    toks = None
    header = None
    for raw in fin:
        s = raw.strip()
        if not s:
            continue
        if s.startswith("# dcolor defects"):
            header = [tuple(int(t) for t in v.split(",")) for v in s.split()[3:]]
            if header != list(cfg["defects"]):
                raise RuntimeError(f"stream colors {header}, but --defects is {cfg['defects']}")
            continue
        if s.startswith("#@"):
            toks = raw.rstrip("\n")[3:].split("\t")
            continue
        if s.startswith("#"):
            continue
        if header is None or toks is None:
            raise RuntimeError("graph line without a preceding '#@' line: is this a surftri_dc stream?")
        hasher.update((s + "\n").encode())
        idx = counter[0]
        counter[0] += 1
        yield idx, s, _from_tokens(idx, s, toks, cfg)
        toks = None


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
    ap.add_argument("--method", choices=["exact", "fast", "inherit"], default="exact",
                    help="exact: run --solver on every graph (default); fast, inherit: heuristic "
                         "first, --solver only for the graphs the heuristic did not color")
    ap.add_argument("--seed", type=int, default=1, help="random seed of the local search (fast)")
    ap.add_argument("--generate", default="",
                    help="run this generator command (e.g. 'surftri_dc -a 13 1 0/4') and read its "
                         "output instead of --input; its CPU time is then included in the manifest")
    ap.add_argument("--generate-cwd", default=None, help="working directory for --generate")
    ap.add_argument("--recheck", action="store_true",
                    help="fast/inherit: re-check every coloring in Python as well (slower)")
    a = ap.parse_args(argv)

    defects = [tuple(int(t) for t in s.split(",")) for s in a.defects]
    res, mod = (int(t) for t in a.shard.split("/"))
    tag = f"shard{res:04d}-{mod:04d}"
    paths = {}
    for d in defects:
        dd = os.path.join(a.out_dir, f"n{a.order}", dname(d))
        os.makedirs(dd, exist_ok=True)
        paths[d] = os.path.join(dd, tag)

    gen = None
    if a.generate:
        import shlex
        gen = subprocess.Popen(shlex.split(a.generate), stdout=subprocess.PIPE, text=True,
                               cwd=a.generate_cwd, bufsize=1 << 20)
        fin = gen.stdout
        if not a.source_cmd:
            a.source_cmd = a.generate
    else:
        fin = sys.stdin if a.input == "-" else open(a.input)
    in_hash = hashlib.sha256()
    n_graphs = 0
    counter = [0]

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
    stages = {d: {} for d in defects}
    t0 = time.time()
    cfg = {"defects": defects, "time_limit": a.time_limit,
           "retry_time_limit": a.retry_time_limit, "genus": a.genus,
           "solver": a.solver, "node_limit": a.node_limit, "recheck": a.recheck}
    pool = None
    if a.method == "exact":
        pool = Pool(a.jobs, initializer=_init, initargs=(cfg,))
        stream = pool.imap(_work, items(), chunksize=a.chunksize)
    elif a.method == "fast":
        stream = iter_fast(items(), cfg, a.seed)
    else:
        stream = iter_inherit(fin, cfg, in_hash, counter)
    try:
        for idx, line, out in stream:
            for d, (st, col, rt, stg) in zip(defects, out):
                counts[d][st] += 1
                retried[d] += rt
                stages[d][stg] = stages[d].get(stg, 0) + 1
                certs[d].write((col or "-") + "\n")
                if st != FEASIBLE:
                    nonf[d].write(json.dumps({"index": idx, "status": st, "graph": line}) + "\n")
                    nonf[d].flush()
    finally:
        if pool is not None:
            pool.close()
            pool.join()
    if gen is not None:
        fin.close()
        if gen.wait() != 0:
            raise RuntimeError(f"generator exited with status {gen.returncode}")
    if a.method == "inherit":
        n_graphs = counter[0]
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
            "method": a.method,
            "stage_counts": dict(sorted(stages[d].items())),
            "exact_fallback": (stages[d].get("E", 0) + stages[d].get("cpsat", 0) + stages[d].get("dfs", 0))
            if a.method != "exact" else n_graphs,
            "cert_file": os.path.basename(paths[d] + ".cert.gz"),
            "cert_sha256_uncompressed": cert_hash,
            "time_limit_s": a.time_limit, "retry_time_limit_s": a.retry_time_limit,
            "solver": a.solver,
            "solver_detail": solver_detail,
            "cpsat_workers_per_solve": 1, "jobs": a.jobs if a.method == "exact" else 1,
            "seed": a.seed if a.method == "fast" else None,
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
