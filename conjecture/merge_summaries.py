#!/usr/bin/env python3
"""Sum per-part summaries from run_part.sh into one table.

Usage: merge_summaries.py OUTDIR [OUTDIR ...] [--json merged.json] [--md table.md]

Groups by (generator, n, mode). Also checks that the number of graphs checked
equals the count surftri printed in each part's .gen.txt, and that every
part of 0..MOD-1 is present.
"""
import argparse
import glob
import json
import os
import re
import sys
from collections import defaultdict

PAT = re.compile(r"(surftri(?:_4c|_m4c)?)_n(\d+)_(\d+)of(\d+)\.(vertex|edge|contract)\.summary\.json$")


def gen_count(path):
    try:
        txt = open(path).read()
    except OSError:
        return None
    m = re.search(r"(\d+) triangulations (?:written|generated)", txt)
    return int(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--json")
    ap.add_argument("--md")
    a = ap.parse_args()
    groups = defaultdict(lambda: {"parts": set(), "mod": None, "graphs": 0, "gen": 0,
                                  "by_min_M": [0, 0, 0, 0], "cex": 0, "k7": 0, "k7cex": 0,
                                  "k7free": [0, 0, 0, 0], "cpu": 0.0, "problems": []})
    for d in a.dirs:
        for p in glob.glob(os.path.join(d, "*.summary.json")):
            m = PAT.search(os.path.basename(p))
            if not m:
                continue
            gen, n, res, mod, mode = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)), m.group(5)
            s = json.load(open(p))
            g = groups[(gen, n, mode)]
            if res in g["parts"]:
                continue
            g["parts"].add(res)
            if g["mod"] not in (None, mod):
                g["problems"].append("mixed mod values")
            g["mod"] = mod
            g["graphs"] += s["graphs"]
            for k in range(4):
                g["by_min_M"][k] += s["by_min_M"][str(k)]
                g["k7free"][k] += s["K7_free_by_min_M"][str(k)]
            g["cex"] += s["counterexamples"]; g["k7"] += s["contain_K7"]
            g["k7cex"] += s["counterexamples_containing_K7"]
            g["cpu"] += s["cpu_seconds"]
            gc = gen_count(p.replace(f".{mode}.summary.json", ".gen.txt"))
            if gc is None:
                g["problems"].append(f"part {res}: no generator count")
            else:
                g["gen"] += gc
                if gc != s["graphs"]:
                    g["problems"].append(f"part {res}: checked {s['graphs']} != generated {gc}")
    rows = []
    for (gen, n, mode), g in sorted(groups.items()):
        missing = sorted(set(range(g["mod"])) - g["parts"])
        if missing:
            g["problems"].append(f"missing parts {missing[:10]}{'...' if len(missing) > 10 else ''}")
        rows.append({"generator": gen, "n": n, "mode": mode, "mod": g["mod"],
                     "graphs": g["graphs"], "generated": g["gen"], "by_min_M": g["by_min_M"],
                     "counterexamples": g["cex"], "contain_K7": g["k7"],
                     "counterexamples_containing_K7": g["k7cex"],
                     "K7_free_by_min_M": g["k7free"], "checker_cpu_seconds": round(g["cpu"], 1),
                     "complete": not g["problems"], "problems": g["problems"]})
    if a.json:
        json.dump(rows, open(a.json, "w"), indent=1)
    lines = ["| generator | n | reading | graphs | min M=0 | 1 | 2 | 3 | counterexamples | of which contain K7 | complete |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        b = r["by_min_M"]
        lines.append(f"| {r['generator']} | {r['n']} | {r['mode']} | {r['graphs']} | {b[0]} | {b[1]} | {b[2]} | {b[3]} | "
                     f"{r['counterexamples']} | {r['counterexamples_containing_K7']} | {'yes' if r['complete'] else '; '.join(r['problems'])} |")
    md = "\n".join(lines) + "\n"
    if a.md:
        open(a.md, "w").write(md)
    print(md)
    sys.exit(0 if all(r["complete"] for r in rows) else 1)


if __name__ == "__main__":
    main()
