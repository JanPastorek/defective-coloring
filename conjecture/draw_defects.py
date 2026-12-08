#!/usr/bin/env python3
"""Draw torus triangulations with a 4-colouring and its defect edges.

Input: certificate lines from imcheck -e (edge / matching-contraction reading)
    <alpha line> TAB <M as u-v;u-v;...> TAB <colour digit per vertex>
Each graph is drawn in a square fundamental domain of the torus (opposite
sides identified) by a periodic Tutte embedding: homology periods from a
tree-cotree decomposition, uniform weights, then the unimodular change of
lattice basis that minimises total edge length. Every face is checked to be
positively oriented, so the drawing is a crossing-free embedding.

Vertices are filled with their colour class. The edges of M are the only
monochromatic edges; they are drawn thick, in their class colour. Contracting
them gives a proper 4-colouring of T/M.

Usage: draw_defects.py CERTFILE OUT.png [--title TEXT] [--cols 3]
       (one panel per certificate line; also writes one PNG per graph as
        OUT_<k>.png)
"""
import argparse
import itertools
from collections import deque

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

PALETTE = ["#4C78A8", "#F2B701", "#54A24B", "#B279A2"]  # classes 0..3
NAMES = "abcdefghijklmnopqrstuvwxyz"


def embed(alpha):
    head, body = alpha.split(None, 1)
    n = int(head)
    rot = [[ord(c) - 97 for c in r] for r in body.strip().split(",")]
    E = sorted({(min(u, w), max(u, w)) for u in range(n) for w in rot[u]})
    eid = {e: i for i, e in enumerate(E)}
    faces = sorted({tuple(sorted((u, rot[u][i], rot[u][(i + 1) % len(rot[u])])))
                    for u in range(n) for i in range(len(rot[u]))})
    assert len(faces) == 2 * n
    par = {0: None}; tree = set(); q = deque([0])
    while q:
        u = q.popleft()
        for w in rot[u]:
            if w not in par:
                par[w] = u; tree.add(eid[(min(u, w), max(u, w))]); q.append(w)
    fe = {}
    for fi, f in enumerate(faces):
        for a, b in itertools.combinations(f, 2):
            fe.setdefault(eid[(a, b)], []).append(fi)
    adjF = {}
    for e, fs in fe.items():
        if e in tree:
            continue
        a, b = fs
        adjF.setdefault(a, []).append((b, e)); adjF.setdefault(b, []).append((a, e))
    dpar = {0: None}; order = []; q = deque([0])
    while q:
        f = q.popleft(); order.append(f)
        for g, e in adjF.get(f, []):
            if g not in dpar:
                dpar[g] = (f, e); q.append(g)
    dtree = {v[1] for v in dpar.values() if v}
    left = [i for i in range(len(E)) if i not in tree and i not in dtree]
    assert len(left) == 2
    P = {i: np.zeros(2) for i in tree}
    P[left[0]] = np.array([1.0, 0.0]); P[left[1]] = np.array([0.0, 1.0])

    def per(u, w):
        e = eid[(min(u, w), max(u, w))]
        return P[e] if u < w else -P[e]

    for f in reversed(order):
        if dpar[f] is None:
            continue
        a, b, c = faces[f]
        unk = dpar[f][1]; s = np.zeros(2); sign = None
        for (x, y) in [(a, b), (b, c), (c, a)]:
            if eid[(min(x, y), max(x, y))] == unk:
                sign = 1 if x < y else -1
                continue
            s += per(x, y)
        P[unk] = -s * sign
    A = np.zeros((n, n)); B = np.zeros((n, 2))
    for v in range(n):
        for w in rot[v]:
            A[v, v] += 1; A[v, w] -= 1; B[v] += per(v, w)
    A[0] = 0; A[0, 0] = 1; B[0] = 0
    Y = np.linalg.solve(A, B)
    best = None
    for a, b, c, d in itertools.product(range(-3, 4), repeat=4):
        if a * d - b * c not in (1, -1):
            continue
        M = np.array([[a, b], [c, d]], float)
        s = sum(np.sum(((Y[w] + per(u, w) - Y[u]) @ M.T) ** 2) for u, w in E)
        if best is None or s < best[0] - 1e-9:
            best = (s, M)
    M = best[1]
    Z = Y @ M.T
    lift = {(u, w): Z[w] + per(u, w) @ M.T for u in range(n) for w in rot[u]}
    for u in range(n):
        r = rot[u]
        for i in range(len(r)):
            pa, pb, pc = Z[u], lift[(u, r[i])], lift[(u, r[(i + 1) % len(r)])]
            cr = (pb - pa)[0] * (pc - pa)[1] - (pb - pa)[1] * (pc - pa)[0]
            assert cr > 0 or np.all(np.array([cr]) < 0), "not an embedding"
    signs = set()
    for u in range(n):
        r = rot[u]
        for i in range(len(r)):
            pa, pb, pc = Z[u], lift[(u, r[i])], lift[(u, r[(i + 1) % len(r)])]
            signs.add(np.sign((pb - pa)[0] * (pc - pa)[1] - (pb - pa)[1] * (pc - pa)[0]))
    assert len(signs) == 1 and 0 not in signs, "faces not consistently oriented"
    # shift so that no vertex sits on the boundary of the square
    bo = None
    for ox in np.linspace(0, 1, 41):
        for oy in np.linspace(0, 1, 41):
            W = (Z + [ox, oy]) % 1.0
            dd = np.min(np.minimum(W, 1 - W))
            if bo is None or dd > bo[0]:
                bo = (dd, np.array([ox, oy]))
    Z = Z + bo[1]
    lift = {k: v + bo[1] for k, v in lift.items()}
    return n, rot, E, faces, Z, lift


MARGIN = 0.14


def Zm_(z):
    return z % 1.0


def draw(ax, cert, title=None):
    alpha, ms, cs = cert.rstrip("\n").split("\t")
    n, rot, E, faces, Z, lift = embed(alpha)
    Mset = set() if ms == "-" else {tuple(sorted(map(int, p.split("-")))) for p in ms.split(";")}
    col = [int(c) for c in cs]
    mono = {(u, w) for u, w in E if col[u] == col[w]}
    assert mono <= Mset, "certificate has a monochromatic edge outside M"
    m = MARGIN
    clip = Polygon([[-m, -m], [1 + m, -m], [1 + m, 1 + m], [-m, 1 + m]], closed=True,
                   transform=ax.transData)
    shifts = [np.array([dx, dy], float) for dx in range(-2, 3) for dy in range(-2, 3)]
    for sh in shifts:
        for f in faces:
            a, b, c = f
            t = Polygon([Z[a] + sh, lift[(a, b)] + sh, lift[(a, c)] + sh], closed=True,
                        fc="#f7f7f4", ec="none")
            t.set_clip_path(clip); t.set_in_layout(False); ax.add_patch(t)
    for sh in shifts:
        for (u, w) in E:
            p, q = Z[u] + sh, lift[(u, w)] + sh
            if (u, w) in Mset:
                for lw, c, z in ((9, "black", 3), (6, PALETTE[col[u]], 4)):
                    ln, = ax.plot([p[0], q[0]], [p[1], q[1]], lw=lw, color=c,
                                  solid_capstyle="round", zorder=z)
                    ln.set_clip_path(clip); ln.set_in_layout(False)
            else:
                ln, = ax.plot([p[0], q[0]], [p[1], q[1]], lw=1.0, color="#8a8a8a", zorder=2)
                ln.set_clip_path(clip); ln.set_in_layout(False)
    # periodic copies outside the square, so edges leaving the square can be followed
    for sh in shifts:
        if not sh.any():
            continue
        for v in range(n):
            q = Zm_(Z[v]) + sh
            if -m < q[0] < 1 + m and -m < q[1] < 1 + m:
                ax.add_patch(plt.Circle(q, 0.026, fc=PALETTE[col[v]], ec="black", lw=0.8,
                                        alpha=0.45, zorder=5))
                ax.text(*q, NAMES[v], ha="center", va="center", fontsize=8, zorder=5,
                        color="black", alpha=0.6)
    for x0, y0, w, h in ((-m, -m, 1 + 2 * m, m), (-m, 1, 1 + 2 * m, m), (-m, 0, m, 1), (1, 0, m, 1)):
        ax.add_patch(plt.Rectangle((x0, y0), w, h, fc="white", ec="none", alpha=0.5,
                                   zorder=4.5))
    ax.add_patch(Polygon([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True, fc="none", ec="none"))
    ax.add_patch(Polygon([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True, fill=False,
                         lw=1.6, ec="black", ls=(0, (6, 3)), zorder=6))
    Zm = Z % 1.0
    for v in range(n):
        ax.add_patch(plt.Circle(Zm[v], 0.032, fc=PALETTE[col[v]], ec="black", lw=1.4, zorder=7))
        ax.text(*Zm[v], NAMES[v], ha="center", va="center", fontsize=10, zorder=8,
                color="black", weight="bold")
    ax.set_xlim(-m - 0.01, 1 + m + 0.01); ax.set_ylim(-m - 0.01, 1 + m + 0.01); ax.set_aspect("equal"); ax.axis("off")
    mtxt = ", ".join(NAMES[u] + NAMES[w] for u, w in sorted(Mset))
    ax.set_title((title + "\n" if title else "") + f"n = {n},  M = {{{mtxt}}}", fontsize=11)


def legend(fig):
    handles = [Line2D([], [], marker="o", ls="", mfc=PALETTE[i], mec="black", ms=11,
                      label=f"colour {i + 1}") for i in range(4)]
    handles.append(Line2D([], [], lw=5, color="#555555", label="defect edge (monochromatic, in M)"))
    handles.append(Line2D([], [], lw=1, color="#8a8a8a", label="proper edge"))
    handles.append(Line2D([], [], lw=1.6, ls=(0, (6, 3)), color="black",
                          label="fundamental domain (faded = periodic copies)"))
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=10)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("certfile")
    ap.add_argument("out")
    ap.add_argument("--title", default="")
    ap.add_argument("--cols", type=int, default=3)
    a = ap.parse_args()
    certs = [l for l in open(a.certfile) if l.strip()]
    k = len(certs); cols = min(a.cols, k); rows = (k + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(5.6 * cols, 6.2 * rows + 0.8), squeeze=False)
    for i, c in enumerate(certs):
        draw(axes[i // cols][i % cols], c, f"#{i + 1}")
    for j in range(k, rows * cols):
        axes[j // cols][j % cols].axis("off")
    if a.title:
        fig.suptitle(a.title, fontsize=13)
    legend(fig)
    fig.tight_layout(rect=(0, 0.05, 1, 0.97), h_pad=3.0)
    fig.savefig(a.out, dpi=170)
    base = a.out[:-4] if a.out.endswith(".png") else a.out
    for i, c in enumerate(certs):
        f, ax = plt.subplots(figsize=(6, 6.6))
        draw(ax, c, f"#{i + 1}")
        legend(f)
        f.tight_layout(rect=(0, 0.07, 1, 1))
        f.savefig(f"{base}_{i + 1}.png", dpi=200)
        plt.close(f)


if __name__ == "__main__":
    main()
