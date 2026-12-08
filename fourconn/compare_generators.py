#!/usr/bin/env python3
"""Compare the three 4-connected generators on the same orders.

  surftri_4c          (plugin_4conn.c: pruning on separating triangles)
  surftri_m4c -m4     (surftri's min-degree-4 generator + separating-triangle filter)
  tools/split4 alpha  (J. Pastorek's direct generator by nontrivial vertex splits)

For each n: counts must agree; for n <= --canon-max the outputs must agree as
multisets of canonical codes of the embedded graphs (isomorphism classes of
maps, mirror images identified), and no generator may output two isomorphic
maps.  Run from the repo root after `make -C surftri surftri_4c surftri_m4c`
and `gcc -O3 -o tools/split4 tools/split4.c`.
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_counts import canonical_code  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SDIR = os.path.join(ROOT, "surftri")


def gen(name, n):
    if name == "surftri_4c":
        cmd, cwd, env = ["./surftri_4c", "-a", str(n), "1"], SDIR, None
    elif name == "surftri_m4c":
        cmd, cwd, env = ["./surftri_m4c", "-m4", "-a", str(n), "1"], SDIR, None
    else:
        cmd, cwd = [os.path.join(ROOT, "tools", "split4"), str(n), "alpha"], SDIR
        env = dict(os.environ, SPLIT4_ALPHA=os.path.join(SDIR, "genus1.alpha"))
    out = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, check=True).stdout
    return [l for l in out.splitlines() if l.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ns", type=int, nargs="+")
    ap.add_argument("--canon-max", type=int, default=11)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    names = ["surftri_4c", "surftri_m4c", "split4"]
    ok = True
    print("n\t" + "\t".join(names) + "\tsame_maps")
    for n in a.ns:
        outs = {k: gen(k, n) for k in names}
        counts = [len(outs[k]) for k in names]
        same = len(set(counts)) == 1
        if same and n <= a.canon_max:
            with ProcessPoolExecutor(a.jobs) as ex:
                codes = {k: sorted(ex.map(canonical_code, outs[k], chunksize=256)) for k in names}
            same = all(codes[k] == codes[names[0]] for k in names) and \
                len(set(codes[names[0]])) == len(codes[names[0]])
            tag = str(same)
        else:
            tag = str(same) + ("" if n <= a.canon_max else " (counts only)")
        ok &= same
        print(f"{n}\t" + "\t".join(map(str, counts)) + f"\t{tag}")
    print("ALL MATCH" if ok else "MISMATCH")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
