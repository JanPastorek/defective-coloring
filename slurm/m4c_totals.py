#!/usr/bin/env python3
"""Totals for the surftri_m4c edge-reading runs: checks every part is present
and checked == generated; sums min-|M| counts, CPU, rejected graphs."""
import glob, json, re, sys
for n, mod in ((18, 4096), (19, 16384)):
    tot = [0] * 4; graphs = gen = cex = rej = 0; cpu_c = cpu_g = 0.0; bad = []
    for r in range(mod):
        t = f"results/raw/surftri_m4c_n{n}_{r}of{mod}"
        try:
            s = json.load(open(t + ".edge.summary.json")); g = open(t + ".gen.txt").read()
        except OSError:
            bad.append(r); continue
        m = re.search(r"(\d+) triangulations written to stdout; cpu=([\d.]+)", g)
        if not m or int(m.group(1)) != s["graphs"]:
            bad.append(r); continue
        graphs += s["graphs"]; gen += int(m.group(1)); cpu_g += float(m.group(2)); cpu_c += s["cpu_seconds"]
        cex += s["counterexamples"]; rej += int(re.search(r"rejected (\d+)", g).group(1))
        for k in range(4): tot[k] += s["by_min_M"][str(k)]
    m3 = sum(1 for f in glob.glob(f"results/raw/surftri_m4c_n{n}_*of{mod}.edge.min3.txt") for _ in open(f))
    print(f"n={n} parts={mod - len(bad)}/{mod} bad={bad[:10]} graphs={graphs} generated={gen} "
          f"min|M|={tot} cex={cex} min3_lines={m3} rejected_sep={rej} cpu_gen_h={cpu_g/3600:.1f} cpu_check_h={cpu_c/3600:.1f}")
