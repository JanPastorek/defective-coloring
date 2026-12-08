#!/usr/bin/env python3
"""Draw a toroidal triangulation (surftri alpha line) as an SVG.

Straight-line periodic Tutte (harmonic) embedding: a tree-cotree decomposition
gives two closed, non-exact 1-cochains (the lattice periods); vertex positions
solve the periodic Laplace equation with one vertex fixed.  For 3-connected
toroidal graphs this is an embedding (Gortler-Gotsman-Thurston 2006).  The
lattice is then made isotropic and Gauss-reduced, and the fundamental
parallelogram is drawn with the periodic continuation faded around it.

Usage: draw_torus.py "ALPHA LINE" out.svg [--title T] [--sub S]
No dependencies beyond the standard library.
"""
import argparse
import math
from collections import deque


def parse(line):
    head, body = line.split(None, 1)
    n = int(head)
    rot = [[ord(c) - 97 for c in r] for r in body.strip().split(",")]
    assert len(rot) == n
    return n, rot


def faces_of(n, rot):
    seen, faces = set(), []
    for u in range(n):
        for v in rot[u]:
            if (u, v) in seen:
                continue
            f, d = [], (u, v)
            while d not in seen:
                seen.add(d); f.append(d)
                a, b = d
                r = rot[b]
                d = (b, r[(r.index(a) - 1) % len(r)])
            faces.append(f)
    return faces


def solve(M, b):
    m = len(b)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(m):
        p = max(range(c, m), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        for r in range(m):
            if r != c and A[r][c]:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][m] / A[i][i] for i in range(m)]


def embed(n, rot):
    faces = faces_of(n, rot)
    assert len(faces) == 2 * n and all(len(f) == 3 for f in faces), "not a torus triangulation"
    E = sorted({(min(u, v), max(u, v)) for u in range(n) for v in rot[u]})
    # primal BFS tree
    tree, seen, q = set(), {0}, deque([0])
    while q:
        u = q.popleft()
        for v in rot[u]:
            if v not in seen:
                seen.add(v); q.append(v); tree.add((min(u, v), max(u, v)))
    # dual tree on non-tree edges
    fid = {d: i for i, f in enumerate(faces) for d in f}
    cotree, fseen, q = set(), {0}, deque([0])
    while q:
        i = q.popleft()
        for (a, b) in faces[i]:
            e = (min(a, b), max(a, b))
            if e in tree:
                continue
            j = fid[(b, a)]
            if j not in fseen:
                fseen.add(j); q.append(j); cotree.add(e)
    left = [e for e in E if e not in tree and e not in cotree]
    assert len(left) == 2, left
    om = []
    for l in left:
        w = {e: 0.0 for e in tree}
        w[l] = 1.0
        for e in left:
            w.setdefault(e, 0.0)
        unknown = set(cotree)
        val = lambda d: w[(min(d), max(d))] * (1 if d[0] < d[1] else -1)
        while unknown:
            for f in faces:
                unk = [d for d in f if (min(d), max(d)) in unknown]
                if len(unk) == 1:
                    d = unk[0]
                    s = sum(val(x) for x in f if x != d)
                    e = (min(d), max(d))
                    w[e] = -s * (1 if d[0] < d[1] else -1)
                    unknown.discard(e)
        for f in faces:
            assert abs(sum(val(d) for d in f)) < 1e-9
        om.append(w)

    def omega(u, v):
        e, s = (min(u, v), max(u, v)), (1 if u < v else -1)
        return (s * om[0][e], s * om[1][e])

    # harmonic positions, vertex 0 fixed at origin
    P = [[0.0, 0.0] for _ in range(n)]
    for k in range(2):
        M = [[0.0] * (n - 1) for _ in range(n - 1)]
        b = [0.0] * (n - 1)
        for u in range(1, n):
            for v in rot[u]:
                M[u - 1][u - 1] += 1
                if v:
                    M[u - 1][v - 1] -= 1
                b[u - 1] += omega(u, v)[k]
        x = solve(M, b)
        for u in range(1, n):
            P[u][k] = x[u - 1]
    D = {}
    for u in range(n):
        for v in rot[u]:
            o = omega(u, v)
            D[(u, v)] = (P[v][0] - P[u][0] + o[0], P[v][1] - P[u][1] + o[1])
    # isotropic linear map: C^{-1/2}
    cxx = sum(d[0] * d[0] for d in D.values()); cyy = sum(d[1] * d[1] for d in D.values())
    cxy = sum(d[0] * d[1] for d in D.values())
    tr, det = cxx + cyy, cxx * cyy - cxy * cxy
    s = math.sqrt(det); t = math.sqrt(tr + 2 * s)
    R = [[(cxx + s) / t, cxy / t], [cxy / t, (cyy + s) / t]]          # sqrt(C)
    dR = R[0][0] * R[1][1] - R[0][1] * R[1][0]
    A = [[R[1][1] / dR, -R[0][1] / dR], [-R[1][0] / dR, R[0][0] / dR]]  # C^{-1/2}
    ap = lambda p: (A[0][0] * p[0] + A[0][1] * p[1], A[1][0] * p[0] + A[1][1] * p[1])
    pts = [ap(p) for p in P]
    Dv = {k: ap(d) for k, d in D.items()}
    b1, b2 = ap((1, 0)), ap((0, 1))
    # Gauss reduction of the lattice basis
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1]
    while True:
        if dot(b1, b1) > dot(b2, b2):
            b1, b2 = b2, b1
        mu = round(dot(b1, b2) / dot(b1, b1))
        if mu == 0:
            break
        b2 = (b2[0] - mu * b1[0], b2[1] - mu * b1[1])
    if b1[0] * b2[1] - b1[1] * b2[0] < 0:
        b2 = (-b2[0], -b2[1])
    # rotate so b1 is horizontal
    ang = math.atan2(b1[1], b1[0]); c, s_ = math.cos(-ang), math.sin(-ang)
    rt = lambda p: (c * p[0] - s_ * p[1], s_ * p[0] + c * p[1])
    pts = [rt(p) for p in pts]; Dv = {k: rt(d) for k, d in Dv.items()}
    b1, b2 = rt(b1), rt(b2)
    # reduce points into the fundamental parallelogram
    det2 = b1[0] * b2[1] - b1[1] * b2[0]

    def coords(p):
        return ((p[0] * b2[1] - p[1] * b2[0]) / det2, (b1[0] * p[1] - b1[1] * p[0]) / det2)
    base = []
    for p in pts:
        a, bb = coords(p)
        a -= math.floor(a); bb -= math.floor(bb)
        base.append((a * b1[0] + bb * b2[0], a * b1[1] + bb * b2[1]))
    return base, Dv, b1, b2, E, faces


PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7"]   # Okabe-Ito: blue, orange, green, pink


def svg(line, out, title="", sub="", highlight=None, hverts=None, vcol=None, defects=None):
    """vcol: colour index 0..3 per vertex; defects: list of (u, v) monochromatic edges."""
    n, rot = parse(line)
    base, Dv, b1, b2, E, faces = embed(n, rot)
    L = max(math.hypot(*b1), math.hypot(*b2))
    S = 340 / L
    pad = 0.55 * L
    xs = [0, b1[0], b2[0], b1[0] + b2[0]]; ys = [0, b1[1], b2[1], b1[1] + b2[1]]
    x0, x1, y0, y1 = min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad
    W, H = (x1 - x0) * S, (y1 - y0) * S
    top = 58 if title else 10
    X = lambda x: (x - x0) * S
    Y = lambda y: top + (y1 - y) * S
    para = f"M{X(0):.1f},{Y(0):.1f} L{X(b1[0]):.1f},{Y(b1[1]):.1f} L{X(b1[0]+b2[0]):.1f},{Y(b1[1]+b2[1]):.1f} L{X(b2[0]):.1f},{Y(b2[1]):.1f} Z"
    shifts = [(i * b1[0] + j * b2[0], i * b1[1] + j * b2[1]) for i in range(-2, 3) for j in range(-2, 3)]
    o = []
    o.append(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.0f} {H + top + 8:.0f}" width="{W:.0f}" height="{H + top + 8:.0f}" font-family="Helvetica, Arial, sans-serif">')
    o.append(f'<defs><clipPath id="fd"><path d="{para}"/></clipPath><clipPath id="vw"><rect x="0" y="{top}" width="{W:.0f}" height="{H:.0f}"/></clipPath>'
             '<marker id="ar" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,1 L9,5 L0,9 z" fill="#c0392b"/></marker>'
             '<marker id="ar2" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,1 L9,5 L0,9 M4,1 L13,5 L4,9" fill="none" stroke="#2471a3" stroke-width="1.6"/></marker></defs>')
    o.append(f'<rect width="100%" height="100%" fill="white"/>')
    if title:
        o.append(f'<text x="{W/2:.0f}" y="24" text-anchor="middle" font-size="17" font-weight="bold" fill="#222">{title}</text>')
    if sub:
        o.append(f'<text x="{W/2:.0f}" y="44" text-anchor="middle" font-size="12.5" fill="#555">{sub}</text>')
    hl = set(highlight or [])

    def vis(*pts):  # bounding box of the points meets the view (world coords)
        xs_ = [q[0] for q in pts]; ys_ = [q[1] for q in pts]; m = 0.05 * L
        return max(xs_) >= x0 - m and min(xs_) <= x1 + m and max(ys_) >= y0 - m and min(ys_) <= y1 + m

    def edges_layer(opacity, clip):
        g = [f'<g clip-path="url(#{clip})" opacity="{opacity}">']
        dset = {(min(e), max(e)) for e in (defects or [])}
        for (u, v) in E:
            if (u, v) in dset:
                continue
            d = Dv[(u, v)]
            for sx, sy in shifts:
                ax, ay = base[u][0] + sx, base[u][1] + sy
                if not vis((ax, ay), (ax + d[0], ay + d[1])):
                    continue
                col, wdt = ("#c0392b", 3.2) if (u, v) in hl else ("#34495e", 1.6)
                g.append(f'<line x1="{X(ax):.1f}" y1="{Y(ay):.1f}" x2="{X(ax + d[0]):.1f}" y2="{Y(ay + d[1]):.1f}" stroke="{col}" stroke-width="{wdt}" stroke-linecap="round"/>')
        for (u, v) in sorted(dset):
            d = Dv[(u, v)]
            c = PALETTE[vcol[u]] if vcol else "#c0392b"
            for sx, sy in shifts:
                ax, ay = base[u][0] + sx, base[u][1] + sy
                if not vis((ax, ay), (ax + d[0], ay + d[1])):
                    continue
                p1, q1, p2, q2 = X(ax), Y(ay), X(ax + d[0]), Y(ay + d[1])
                g.append(f'<line x1="{p1:.1f}" y1="{q1:.1f}" x2="{p2:.1f}" y2="{q2:.1f}" stroke="#111" stroke-width="10" stroke-linecap="round"/>'
                         f'<line x1="{p1:.1f}" y1="{q1:.1f}" x2="{p2:.1f}" y2="{q2:.1f}" stroke="{c}" stroke-width="6" stroke-linecap="round"/>')
        for u in range(n):
            for sx, sy in shifts:
                if not vis((base[u][0] + sx, base[u][1] + sy)):
                    continue
                cx, cy = X(base[u][0] + sx), Y(base[u][1] + sy)
                fill = PALETTE[vcol[u]] if vcol else ("#f5b041" if u in (hverts or ()) else "#fdfefe")
                tcol = "#ffffff" if vcol else "#1b2631"
                ring = ' stroke="#111" stroke-width="3"' if any(u in e for e in (defects or [])) else ' stroke="#1b2631" stroke-width="1.4"'
                g.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="11.5" fill="{fill}"{ring}/>'
                         f'<text x="{cx:.1f}" y="{cy + 4.5:.1f}" text-anchor="middle" font-size="13" font-weight="bold" fill="{tcol}">{chr(97 + u)}</text>')
        g.append('</g>')
        return "\n".join(g)
    o.append(edges_layer(0.18, "vw"))
    o.append(f'<path d="{para}" fill="#fbfcfc" stroke="none"/>')
    o.append(edges_layer(1.0, "fd"))
    # identified sides
    def side(p, q, m):
        o.append(f'<line x1="{X(p[0]):.1f}" y1="{Y(p[1]):.1f}" x2="{X(q[0]):.1f}" y2="{Y(q[1]):.1f}" stroke="{"#c0392b" if m=="ar" else "#2471a3"}" stroke-width="2.2" stroke-dasharray="7 4"/>')
        mx, my = (p[0] + q[0]) / 2, (p[1] + q[1]) / 2
        ux, uy = q[0] - p[0], q[1] - p[1]
        o.append(f'<path d="M{X(mx - 0.02*ux):.1f},{Y(my - 0.02*uy):.1f} L{X(mx + 0.02*ux):.1f},{Y(my + 0.02*uy):.1f}" stroke="none" marker-end="url(#{m})"/>')
    side((0, 0), b1, "ar"); side(b2, (b1[0] + b2[0], b1[1] + b2[1]), "ar")
    side((0, 0), b2, "ar2"); side(b1, (b1[0] + b2[0], b1[1] + b2[1]), "ar2")
    o.append('</svg>')
    open(out, "w").write("\n".join(o))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("alpha"); ap.add_argument("out")
    ap.add_argument("--title", default=""); ap.add_argument("--sub", default="")
    ap.add_argument("--clique", default="", help="vertex letters to highlight with all edges among them, e.g. abcdef")
    ap.add_argument("--cert", default="", help="certificate 'M<TAB>colouring' (or the full cert line); draws the 4-colouring and the monochromatic edges")
    a = ap.parse_args()
    if a.cert:
        parts = a.cert.split("\t")
        ms, cs = parts[-2], parts[-1]
        M = [] if ms == "-" else [tuple(sorted(map(int, e.split("-")))) for e in ms.split(";")]
        svg(a.alpha.split("\t")[0], a.out, a.title, a.sub, vcol=[int(c) for c in cs], defects=M)
        raise SystemExit
    hv = [ord(c) - 97 for c in a.clique]
    n, rot = parse(a.alpha)
    he = [(u, v) for u in hv for v in hv if u < v and chr(97 + v) in "".join(chr(97 + w) for w in rot[u])]
    svg(a.alpha, a.out, a.title, a.sub, highlight=he, hverts=hv)
