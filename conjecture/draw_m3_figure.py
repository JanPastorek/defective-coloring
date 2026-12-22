#!/usr/bin/env python3
"""Paper figure: every 4-connected torus triangulation (n <= 19) that needs |M| = 3.

Reads results/extremal/all_M3_4c.tsv (39 certificate lines), checks each line
(M is a matching of 3 edges of T, the colouring uses 4 colours and its
monochromatic edges are exactly a subset of M) and draws all of them on one page,
6 per row, with the periodic Tutte embedding of draw_defects.py.

Usage: python3 conjecture/draw_m3_figure.py [OUT.pdf]
"""
import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("draw_defects", HERE / "draw_defects.py")
dd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dd)

PAL = ["#4C78A8", "#F2B701", "#54A24B", "#B279A2"]
MK = ["o", "s", "^", "D"]


def check(cert):
    alpha, ms, cs = cert.split("\t")
    n = int(alpha.split()[0])
    rot = [[ord(c) - 97 for c in r] for r in alpha.split(None, 1)[1].split(",")]
    E = {(min(u, w), max(u, w)) for u in range(n) for w in rot[u]}
    M = {tuple(sorted(map(int, p.split("-")))) for p in ms.split(";")}
    col = [int(c) for c in cs]
    if not (len(col) == n and set(col) <= set(range(4))):
        raise SystemExit(f"bad colouring: {cert}")
    if not (len(M) == 3 and M <= E and len({v for e in M for v in e}) == 6):
        raise SystemExit(f"M is not a 3-edge matching of T: {cert}")
    if not {e for e in E if col[e[0]] == col[e[1]]} <= M:
        raise SystemExit(f"monochromatic edge outside M: {cert}")
    return n


def draw(ax, cert):
    alpha, ms, cs = cert.split("\t")
    n, rot, E, faces, Z, lift = dd.embed(alpha)
    M = {tuple(sorted(map(int, p.split("-")))) for p in ms.split(";")}
    col = [int(c) for c in cs]
    clip = Polygon([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True, transform=ax.transData)
    shifts = [np.array([dx, dy], float) for dx in range(-2, 3) for dy in range(-2, 3)]
    for sh in shifts:
        for (u, w) in E:
            p, q = Z[u] + sh, lift[(u, w)] + sh
            if (u, w) in M:
                for lw, c, z in ((3.4, "black", 3), (2.2, PAL[col[u]], 4)):
                    ln, = ax.plot([p[0], q[0]], [p[1], q[1]], lw=lw, color=c,
                                  solid_capstyle="butt", zorder=z)
                    ln.set_clip_path(clip)
            else:
                ln, = ax.plot([p[0], q[0]], [p[1], q[1]], lw=0.35, color="#9a9a9a", zorder=2)
                ln.set_clip_path(clip)
    ax.add_patch(Polygon([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True, fill=False, lw=0.5,
                         ec="black", ls=(0, (3, 2)), zorder=6))
    Zm = Z % 1.0
    for v in range(n):
        ax.plot(*Zm[v], marker=MK[col[v]], ms=3.2 if MK[col[v]] == "D" else 3.6,
                mfc=PAL[col[v]], mec="black", mew=0.4, ls="", zorder=7)
    ax.set_xlim(-0.04, 1.04); ax.set_ylim(-0.04, 1.04); ax.set_aspect("equal"); ax.axis("off")
    return n


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "M3_4c_colorings.pdf"
    src = HERE.parent / "results" / "extremal" / "all_M3_4c.tsv"
    certs = [l.rstrip("\n") for l in open(src) if l.strip()]
    ns = [check(c) for c in certs]
    print(len(certs), {n: ns.count(n) for n in sorted(set(ns))})
    plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42})
    cols = 6
    rows = (len(certs) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(6.3, 1.12 * rows + 0.35), squeeze=False)
    cnt = {}
    for i, c in enumerate(certs):
        ax = axes[i // cols][i % cols]
        n = draw(ax, c)
        cnt[n] = cnt.get(n, 0) + 1
        ax.set_title(f"$n={n}$, no. {cnt[n]}" if n != 7 else "$n=7$ ($K_7$)", fontsize=7, pad=1.5)
    for j in range(len(certs), rows * cols):
        axes[j // cols][j % cols].axis("off")
    h = [Line2D([], [], marker=MK[i], ls="", mfc=PAL[i], mec="black", mew=0.4, ms=4.5,
                label=f"colour {i + 1}") for i in range(4)]
    h += [Line2D([], [], lw=2.2, color="#555555", label="edge of $M$ (monochromatic)"),
          Line2D([], [], lw=0.5, color="#9a9a9a", label="other edge")]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, fontsize=7,
               handlelength=1.6, columnspacing=1.0, bbox_to_anchor=(0.5, -0.005))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.985, bottom=0.05, wspace=0.08, hspace=0.22)
    fig.savefig(out, bbox_inches="tight")


if __name__ == "__main__":
    main()
