#!/usr/bin/env python3
"""Merge flipsearch run directories into one summary.

usage: merge_runs.py RUNDIR [RUNDIR ...] --md out.md --json out.json --best best.txt --cand cand.txt
Groups *.summary.json by tag (the file name without the seed), sums counts,
collects every candidate line and every `best` line (climb mode)."""
import argparse, glob, json, os, re, collections

ap = argparse.ArgumentParser()
ap.add_argument("dirs", nargs="+")
ap.add_argument("--md", required=True)
ap.add_argument("--json", required=True)
ap.add_argument("--best", required=True)
ap.add_argument("--cand", required=True)
a = ap.parse_args()

rows = {}
cands, bests = [], []
for d in a.dirs:
    for f in sorted(glob.glob(os.path.join(d, "*.summary.json"))):
        tag = os.path.basename(f)[: -len(".summary.json")]
        s = json.load(open(f))
        r = rows.setdefault(tag, collections.Counter())
        r["runs"] += 1
        r["evals"] += s["evals"]
        r["seconds"] += s["seconds"]
        for k, v in s["A"].items(): r["A_" + k] += v
        r["chi_ge_5"] += s["chi_ge_5"]; r["contains_K7"] += s["contains_K7"]
        for k, v in s["vertex_minM"].items(): r["V_" + k] += v
        for k, v in s["edge_minM"].items(): r["E_" + k] += v
        for k, v in s["min_degree"].items(): r["mindeg_" + k] += v
        r["undecided"] += s["undecided"]; r["candidates"] += s["candidates"]; r["crosschecks"] += s["crosschecks"]
        r["A_nodes_max"] = max(r["A_nodes_max"], s["A_nodes_max"])
        c = f[: -len(".summary.json")] + ".cand.txt"
        if os.path.exists(c):
            cands += [tag + "\t" + l for l in open(c) if l.strip()]
        o = f[: -len(".summary.json")] + ".out"
        if os.path.exists(o):
            bests += [tag + "\t" + l for l in open(o) if l.startswith("best")]

def key(t):
    m = re.match(r"(\w+?)_n(\d+)(.*)", t)
    return (m.group(1), int(m.group(2)), m.group(3)) if m else (t, 0, "")

tot = collections.Counter()
for r in rows.values(): tot.update(r)
json.dump({"configs": {k: dict(v) for k, v in sorted(rows.items(), key=lambda kv: key(kv[0]))},
           "total": dict(tot)}, open(a.json, "w"), indent=1)
with open(a.md, "w") as f:
    f.write("| config | graphs evaluated | (0,1,1,1) not colourable | $\\chi\\ge5$ | contain $K_7$ | vertex $|M|$=0/1/2/3/none | edge $|M|$=0/1/2/3/none | undecided |\n|---|---|---|---|---|---|---|---|\n")
    for k, r in sorted(rows.items(), key=lambda kv: key(kv[0])):
        f.write(f"| {k} | {r['evals']} | {r['A_infeasible']} | {r['chi_ge_5']} | {r['contains_K7']} | "
                f"{r['V_0']}/{r['V_1']}/{r['V_2']}/{r['V_3']}/{r['V_none']} | "
                f"{r['E_0']}/{r['E_1']}/{r['E_2']}/{r['E_3']}/{r['E_none']} | {r['undecided']} |\n")
    f.write(f"| **total** | {tot['evals']} | {tot['A_infeasible']} | {tot['chi_ge_5']} | {tot['contains_K7']} | "
            f"{tot['V_0']}/{tot['V_1']}/{tot['V_2']}/{tot['V_3']}/{tot['V_none']} | "
            f"{tot['E_0']}/{tot['E_1']}/{tot['E_2']}/{tot['E_3']}/{tot['E_none']} | {tot['undecided']} |\n")
open(a.cand, "w").writelines(cands)
open(a.best, "w").writelines(bests)
print(f"{len(rows)} configs, {tot['evals']} evaluations, {len(cands)} candidate lines, {len(bests)} best lines")
