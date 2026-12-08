#!/usr/bin/env python3
"""Build the census summary and the paper's LaTeX snippets from the raw
per-shard manifests (run_census.py) and verification reports
(verify_certificates.py).  Nothing in the output is typed by hand.

    python census/make_tables.py census/manifests/cpsat-perun-2026-12-07 --out paper/generated

Writes
  <out>/summary.json                    one record per (n, defect vector)
  <out>/census_table.tex                table of counts, statuses and times
  <out>/computational_proposition.tex   statement with n_0 filled in
  <out>/ortools_citation.bib            versioned software reference
  <out>/census_methods.tex              sentence naming the solvers and limits that
                                        produced the archived manifests

A pair (n, defect vector) is *certified* when its shards are exactly
0/M, ..., (M-1)/M for one M, the total graph count equals the surftri census
size, every graph is FEASIBLE, and every shard has a verification report with
"ok": true.  n_0 is the largest n such that every order 7..n is certified for
the defect vector.
"""
from __future__ import annotations

import argparse
import sys
import glob
import json
import os
from collections import defaultdict

# `surftri -v -u n 1`, surftri 0.989
CENSUS = {7: 1, 8: 7, 9: 112, 10: 2109, 11: 37867, 12: 605496,
          13: 8778329, 14: 117839254}


def fmt_int(x: int) -> str:
    return f"{x:,}".replace(",", "\\,")


def vec(d) -> str:
    return "(" + ",".join(map(str, d)) + ")"


def load(root):
    mans = []
    for p in glob.glob(os.path.join(root, "**", "shard*.json"), recursive=True):
        with open(p) as f:
            m = json.load(f)
        m["_path"] = p
        mans.append(m)
    ver = {}
    for p in glob.glob(os.path.join(root, "**", "verify*.jsonl"), recursive=True):
        with open(p) as f:
            for line in f:
                if line.strip():
                    r = json.loads(line)
                    key = (tuple(r["defects"]), os.path.basename(r["manifest"]),
                           os.path.basename(os.path.dirname(os.path.dirname(r["manifest"]))))
                    ver[key] = ver.get(key, True) and bool(r["ok"])
    return mans, ver


def summarize(mans, ver):
    groups = defaultdict(list)
    for m in mans:
        groups[(m["order"], tuple(m["defects"]))].append(m)
    out = []
    for (n, d), ms in sorted(groups.items()):
        mods = {int(m["shard"].split("/")[1]) for m in ms}
        ress = sorted(int(m["shard"].split("/")[0]) for m in ms)
        complete = len(mods) == 1 and ress == list(range(next(iter(mods))))
        tot = sum(m["n_graphs"] for m in ms)
        c = {k: sum(m["counts"][k] for m in ms) for k in ("FEASIBLE", "INFEASIBLE", "UNKNOWN")}
        verified = all(ver.get((d, os.path.basename(m["_path"]), f"n{n}"), False) for m in ms)
        cert = complete and tot == CENSUS.get(n) and c["FEASIBLE"] == tot and verified
        out.append({
            "n": n, "defects": list(d), "shards": len(ms), "complete_shard_set": complete,
            "graphs": tot, "census_size": CENSUS.get(n), **c,
            "retried_after_unknown": sum(m["retried_after_unknown"] for m in ms),
            "methods": sorted({m.get("method", "exact") for m in ms}),
            "exact_fallback": sum(m.get("exact_fallback", m["n_graphs"]) for m in ms),
            "verified": verified, "certified": cert,
            "wall_time_s_sum": round(sum(m["wall_time_s"] for m in ms), 1),
            "source_cmds": sorted({m["source_cmd"] for m in ms}),
            "input_sha256": {m["shard"]: m["input_sha256"] for m in ms},
            "versions": sorted({json.dumps({k: v for k, v in m["versions"].items()
                                            if k in ("python", "ortools", "networkx", "git_commit")},
                                           sort_keys=True) for m in ms}),
            "solvers": sorted({m.get("solver", "cpsat") for m in ms}),
            "time_limit_s": sorted({m["time_limit_s"] for m in ms}),
            "retry_time_limit_s": sorted({m["retry_time_limit_s"] for m in ms}),
        })
    # CPU time is measured per run over all defect vectors of that run
    cpu = defaultdict(float)
    seen = set()
    for m in mans:
        # one run writes one manifest per vector, seconds apart, with the
        # same wall and CPU times; key on those, not on finished_utc
        key = (m["order"], m["shard"], m["input_sha256"], m.get("method", "exact"),
               m["wall_time_s"], m["cpu_time_s_all_defects"])
        if key not in seen:
            seen.add(key)
            cpu[m["order"]] += m["cpu_time_s_all_defects"]
    return out, dict(cpu)


def n0_for(rows, d):
    ok = {r["n"] for r in rows if tuple(r["defects"]) == d and r["certified"]}
    n0 = None
    for n in sorted(CENSUS):
        if n in ok:
            n0 = n
        else:
            break
    return n0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", help="directory containing manifests and verify reports")
    ap.add_argument("--out", default="paper/generated")
    a = ap.parse_args(argv)
    mans, ver = load(a.root)
    rows, cpu = summarize(mans, ver)
    os.makedirs(a.out, exist_ok=True)
    defects = sorted({tuple(r["defects"]) for r in rows}, reverse=True)
    n0 = {d: n0_for(rows, d) for d in defects}
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump({"rows": rows, "cpu_time_s_by_order": cpu,
                   "n0": {vec(d): v for d, v in n0.items()}}, f, indent=1)

    # ---- table ----
    orders = sorted({r["n"] for r in rows})
    by = {(r["n"], tuple(r["defects"])): r for r in rows}
    # the exact-solver column only says something when a heuristic stage ran
    show_ex = any(set(r["methods"]) - {"exact"} for r in rows)
    for r in rows:
        if r["graphs"] > CENSUS.get(r["n"], r["graphs"]):
            print(f"warning: n={r['n']} {vec(tuple(r['defects']))}: {r['graphs']} graphs exceed the census "
                  f"size {CENSUS[r['n']]}; are manifests of more than one run under {a.root}?",
                  file=sys.stderr)
    L = [r"\begin{table}[ht]", r"\centering", r"\small",
         r"\begin{tabular}{r r " + " ".join(["c"] * len(defects)) + (" r" if show_ex else "") + r" r}",
         r"\hline",
         r"$n$ & triangulations & " + " & ".join(f"${vec(d)}$" for d in defects)
         + (r" & exact solver" if show_ex else "") + r" & CPU time (h) \\", r"\hline"]
    for n in orders:
        cells = []
        for d in defects:
            r = by.get((n, d))
            if r is None:
                cells.append("--")
            elif r["certified"]:
                cells.append(r"\checkmark")
            else:
                cells.append(f"{r['FEASIBLE']}/{r['INFEASIBLE']}/{r['UNKNOWN']}")
        g = max(by[(n, d)]["graphs"] for d in defects if (n, d) in by)
        ex = sum(by[(n, d)]["exact_fallback"] for d in defects if (n, d) in by)
        L.append(f"{n} & {fmt_int(g)} & " + " & ".join(cells)
                 + (f" & {fmt_int(ex)}" if show_ex else "") + f" & {cpu.get(n, 0) / 3600:.1f} \\\\")
    L += [r"\hline", r"\end{tabular}",
          r"\caption{Exhaustive check of the \texttt{surftri} census of triangulations of the torus. "
          r"A \checkmark{} means that every triangulation of that order received a coloring with the "
          r"given defect vector and that every coloring was confirmed by the independent checker; "
          r"otherwise the entry gives the numbers of feasible, infeasible and undecided instances. "
          + (r"`Exact solver' counts the pairs (triangulation, defect vector) for which the coloring "
             r"came from an exact solver rather than from the heuristic stage. " if show_ex else "")
          + r"CPU time is the processes' user plus system time, summed over all shards and defect "
            r"vectors.}",
          r"\label{tab:census}", r"\end{table}"]
    with open(os.path.join(a.out, "census_table.tex"), "w") as f:
        f.write("\n".join(L) + "\n")

    # ---- proposition ----
    cert = [d for d in defects if n0[d] is not None]
    with open(os.path.join(a.out, "computational_proposition.tex"), "w") as f:
        if not cert:
            f.write("% No defect vector is certified yet; see summary.json.\n")
        else:
            common = min(n0[d] for d in cert)
            items = [f"a ${vec(d)}$-coloring" for d in cert]
            parts = items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]
            f.write("\\begin{proposition}[computational]\\label{prop:census}\n"
                    f"Every triangulation of the torus on at most ${common}$ vertices in the "
                    "\\texttt{surftri} census (Table~\\ref{tab:census}) admits " + parts + ".\n"
                    "Consequently, every subgraph of such a triangulation admits these colorings.\n"
                    "\\end{proposition}\n")
            if any(n0[d] != common for d in cert):
                f.write("% Per-vector n_0: " + ", ".join(f"{vec(d)}: {n0[d]}" for d in cert) + "\n")

    # ---- methods sentence (solvers actually used in the manifests) ----
    def _exact_used(m):
        return m.get("method", "exact") in ("exact", "cpsat") or m.get("exact_fallback", 0) > 0
    used = sorted({m.get("solver", "cpsat") for m in mans if _exact_used(m)})
    heur = sorted({m.get("method") for m in mans if m.get("method") in ("fast", "inherit")})
    hparts = []
    if "inherit" in heur:
        hparts.append("inheriting, along the generation tree of \\texttt{surftri}, the coloring of the "
                      "parent triangulation, coloring the new vertex greedily and repairing any conflict "
                      "by tabu local search (\\texttt{surftri/plugin\\_dcolor.c})")
    if "fast" in heur:
        hparts.append("a greedy coloring followed by tabu local search (\\texttt{fastcolor/dcfast.c})")
    hsent = ""
    if hparts:
        nfb = sum(m.get("exact_fallback", 0) for m in mans if m.get("method") in ("fast", "inherit"))
        ntot = sum(m["n_graphs"] for m in mans if m.get("method") in ("fast", "inherit"))
        hsent = ("Colorings were first sought by " + "; or by ".join(hparts) + ". "
                 f"Of the {fmt_int(ntot)} pairs (triangulation, defect vector) treated this way, "
                 f"{fmt_int(nfb)} needed an exact solver. ")
    parts = []
    if "dfs" in used:
        nl = sorted({(m.get("solver_detail") or {}).get("node_limit", 0) for m in mans
                     if m.get("solver") == "dfs"})
        lim = ("without a node limit, so it never stops undecided" if nl == [0]
               else "with node limit(s) " + ", ".join(map(str, nl)))
        parts.append("an exact backtracking search (\\texttt{census/dcsolve.c}) that branches on a "
                     "vertex with the fewest admissible colors and breaks the symmetry between colors "
                     "of equal defect; it was run " + lim)
    if "cpsat" in used:
        tl = sorted({m["time_limit_s"] for m in mans if m.get("solver", "cpsat") == "cpsat"})
        rl = sorted({m["retry_time_limit_s"] for m in mans if m.get("solver", "cpsat") == "cpsat"})
        orv = sorted({m["versions"]["ortools"] for m in mans if m.get("solver", "cpsat") == "cpsat"})
        parts.append("the system \\eqref{eq:onecolor}--\\eqref{eq:binary} solved by CP-SAT "
                     f"\\cite{{ortools_cpsat}} (OR-Tools {', '.join(orv)}) with one search worker, a time "
                     f"limit of {'/'.join(f'{t:g}' for t in tl)}\\,s and a second attempt with "
                     f"{'/'.join(f'{t:g}' for t in rl)}\\,s for undecided instances")
    with open(os.path.join(a.out, "census_methods.tex"), "w") as f:
        if parts:
            f.write(hsent + ("The instances in \\cref{tab:census} were decided by " if not hsent else
                             "The exact solver was ") + "; and ".join(parts) + ".\n")
        else:
            f.write(hsent.strip() + "\n")

    # ---- citation ----
    orv = sorted({json.loads(v)["ortools"] for r in rows for v in r["versions"]
                  if "cpsat" in r["solvers"]}) or ["(not used)"]
    with open(os.path.join(a.out, "ortools_citation.bib"), "w") as f:
        f.write("@software{ortools_cpsat,\n"
                "  author  = {Perron, Laurent and Didier, Fr{\\'e}d{\\'e}ric},\n"
                "  title   = {{CP-SAT}},\n"
                "  organization = {Google},\n"
                f"  version = {{{', '.join(orv)}}},\n"
                "  url     = {https://developers.google.com/optimization/cp/cp_solver},\n"
                "  note    = {Part of Google OR-Tools, https://github.com/google/or-tools}\n"
                "}\n")
    print(json.dumps({vec(d): n0[d] for d in defects}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
