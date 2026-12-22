#!/usr/bin/env python3
"""Paper figure: every 4-connected torus triangulation (n <= 19) that needs |M| = 3.

Reads results/extremal/all_M3_4c_0011.tsv (39 certificate lines), checks each line
(M is a matching of 3 edges of T, the colouring uses 4 colours and its
monochromatic edges are exactly a subset of M; for every graph other than K7 no
monochromatic edge has colour 1 or 2, so the colouring is (0,0,1,1)-defective)
and draws all of them on one page,
6 per row. Each layout starts from the periodic Tutte embedding (as in
draw_defects.py) and is then relaxed: vertices move to bring edges near a common
length and to keep vertices apart, and a step is refused if it would flip a face
or shrink the smallest face below a bound, so every drawing stays a
crossing-free embedding of the torus (checked again at the end).

Usage: python3 conjecture/draw_m3_figure.py [OUT.pdf]
"""
import itertools
import sys
from collections import deque
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

HERE = Path(__file__).resolve().parent

PAL = ["#4C78A8", "#F2B701", "#54A24B", "#B279A2"]


def setup(alpha):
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
    return n, rot, E, faces, per

def tutte(n, rot, E, per, w):
    A = np.zeros((n, n)); B = np.zeros((n, 2))
    for (u, v), we in zip(E, w):
        for a, b in ((u, v), (v, u)):
            A[a, a] += we; A[a, b] -= we; B[a] += we * per(a, b)
    A[0] = 0; A[0, 0] = 1; B[0] = 0
    return np.linalg.solve(A, B)

def best_basis(Y, E, per):
    best = None
    for a, b, c, d in itertools.product(range(-3, 4), repeat=4):
        if a * d - b * c not in (1, -1):
            continue
        M = np.array([[a, b], [c, d]], float)
        s = sum(np.sum(((Y[w] + per(u, w) - Y[u]) @ M.T) ** 2) for u, w in E)
        if best is None or s < best[0] - 1e-9:
            best = (s, M)
    return best[1]

def quality(Z, E, per, Mb, n):
    # smallest distance between two vertices on the torus, relative to mean edge length
    L = np.array([np.linalg.norm((Z[w] + per(u, w) @ Mb.T) - Z[u]) for u, w in E])
    W = Z % 1.0; dmin = 9
    for i in range(n):
        for j in range(i + 1, n):
            d = W[i] - W[j]; d -= np.round(d)
            dmin = min(dmin, np.linalg.norm(d))
    return dmin / L.mean()

def relax(alpha, steps=3000, rep=0.02):
    """Start from the uniform periodic Tutte embedding and move vertices to make
    edges close to one length and keep vertices apart, never letting a face flip,
    so the drawing stays a crossing-free embedding of the torus."""
    n, rot, E, faces, per = setup(alpha)
    Y = tutte(n, rot, E, per, np.ones(len(E)))
    Mb = best_basis(Y, E, per)
    Z = Y @ Mb.T
    Eu = np.array([e[0] for e in E]); Ev = np.array([e[1] for e in E])
    PE = np.array([per(u, v) @ Mb.T for u, v in E])
    OF = [(u, rot[u][i], rot[u][(i + 1) % len(rot[u])]) for u in range(n) for i in range(len(rot[u]))]
    F = np.array(OF)
    # orient faces: offsets of b and c relative to a
    Fb = np.array([per(a, b) @ Mb.T for a, b, c in OF]); Fc = np.array([per(a, c) @ Mb.T for a, b, c in OF])
    ell = np.sqrt(2.0 / (np.sqrt(3) * n))

    def areas(Z):
        pa = Z[F[:, 0]]; pb = Z[F[:, 1]] + Fb; pc = Z[F[:, 2]] + Fc
        return (pb - pa)[:, 0] * (pc - pa)[:, 1] - (pb - pa)[:, 1] * (pc - pa)[:, 0]
    s0 = np.sign(areas(Z)); assert np.all(s0 == s0[0]) and np.all(s0 != 0)
    s0 = s0[0]
    iu, ju = np.triu_indices(n, 1)

    def energy_grad(Z):
        d = Z[Ev] + PE - Z[Eu]; L = np.linalg.norm(d, axis=1)
        e1 = np.sum((L - ell) ** 2)
        g = np.zeros_like(Z)
        coef = (2 * (L - ell) / L)[:, None] * d
        np.add.at(g, Ev, coef); np.add.at(g, Eu, -coef)
        D = Z[iu] - Z[ju]; D -= np.round(D); R2 = np.sum(D * D, axis=1)
        e2 = rep * ell ** 4 * np.sum(1.0 / R2)
        cg = (-2 * rep * ell ** 4 / R2 ** 2)[:, None] * D
        np.add.at(g, iu, cg); np.add.at(g, ju, -cg)
        # keep faces from becoming thin: barrier on area
        A = areas(Z) * s0
        return e1 + e2, g, A

    e, g, A = energy_grad(Z); step = 0.05 * ell
    for it in range(steps):
        gn = np.linalg.norm(g, axis=1).max()
        if gn < 1e-12:
            break
        Zn = Z - step * g / gn
        Zn[0] = Z[0]  # pin one vertex
        en, gnew, An = energy_grad(Zn)
        if en < e and An.min() >= min(A.min(), 0.3 / n):
            Z, e, g, A = Zn, en, gnew, An; step *= 1.1
        else:
            step *= 0.5
            if step < 1e-7 * ell:
                break
    lift = {(u, v): Z[v] + per(u, v) @ Mb.T for u in range(n) for v in rot[u]}
    sg = np.sign(areas(Z)); assert np.all(sg == sg[0]) and np.all(sg != 0), "face flipped"
    q = quality(Z, E, per, Mb, n)
    bo = None
    for ox in np.linspace(0, 1, 41):
        for oy in np.linspace(0, 1, 41):
            W = (Z + [ox, oy]) % 1.0
            dd = np.min(np.minimum(W, 1 - W))
            if bo is None or dd > bo[0]:
                bo = (dd, np.array([ox, oy]))
    Z = Z + bo[1]
    lift = {k: v + bo[1] for k, v in lift.items()}
    return n, rot, E, faces, Z, lift, q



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
    n, rot, E, faces, Z, lift, _ = relax(alpha, steps=8000, rep=0.2)
    M = {tuple(sorted(map(int, p.split("-")))) for p in ms.split(";")}
    col = [int(c) for c in cs]
    clip = Polygon([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True, transform=ax.transData)
    shifts = [np.array([dx, dy], float) for dx in range(-2, 3) for dy in range(-2, 3)]
    for sh in shifts:
        for (u, w) in E:
            p, q = Z[u] + sh, lift[(u, w)] + sh
            if (u, w) in M:
                for lw, c, z in ((2.0, "black", 3), (1.4, PAL[col[u]], 4)):
                    ln, = ax.plot([p[0], q[0]], [p[1], q[1]], lw=lw, color=c,
                                  solid_capstyle="butt", zorder=z)
                    ln.set_clip_path(clip)
            else:
                ln, = ax.plot([p[0], q[0]], [p[1], q[1]], lw=0.45, color="#6f6f6f", zorder=2)
                ln.set_clip_path(clip)
    ax.add_patch(Polygon([[0, 0], [1, 0], [1, 1], [0, 1]], closed=True, fill=False, lw=0.5,
                         ec="black", ls=(0, (3, 2)), zorder=6))
    Zm = Z % 1.0
    for v in range(n):
        ax.plot(*Zm[v], marker="o", ms=3.4, mfc=PAL[col[v]], mec="black", mew=0.4, ls="",
                zorder=7)
    ax.set_xlim(-0.04, 1.04); ax.set_ylim(-0.04, 1.04); ax.set_aspect("equal"); ax.axis("off")
    return n


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "M3_4c_colorings.pdf"
    src = HERE.parent / "results" / "extremal" / "all_M3_4c_0011.tsv"
    certs = [l.rstrip("\n") for l in open(src) if l.strip()]
    ns = [check(c) for c in certs]
    for c, n in zip(certs, ns):
        if n != 7:
            _, M, col = c.split("\t")
            if any(col[int(e.split("-")[0])] in "01" for e in M.split(";")):
                sys.exit("certificate is not (0,0,1,1): " + c[:40])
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
    h = [Line2D([], [], marker="o", ls="", mfc=PAL[i], mec="black", mew=0.4, ms=4.5,
                label=f"colour {i + 1}") for i in range(4)]
    h += [Line2D([], [], lw=1.4, color="#555555", label="edge of $M$ (monochromatic)"),
          Line2D([], [], lw=0.45, color="#6f6f6f", label="other edge")]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, fontsize=7,
               handlelength=1.6, columnspacing=1.0, bbox_to_anchor=(0.5, -0.005))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.985, bottom=0.05, wspace=0.08, hspace=0.22)
    fig.savefig(out, bbox_inches="tight")


if __name__ == "__main__":
    main()
