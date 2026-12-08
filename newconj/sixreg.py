"""All 6-regular simple triangulations of the torus on n vertices, as quotients
Z^2/L of the triangular lattice (neighbour vectors +-(1,0), +-(0,1), +-(1,1)),
up to the 12 lattice symmetries; with edge-width = min hex norm over L\\{0}."""
import itertools, math

SYM = []  # integer matrices preserving the neighbour set
NB = [(1,0),(0,1),(1,1),(-1,0),(0,-1),(-1,-1)]
for a,b,c,d in itertools.product(range(-1,2), repeat=4):
    if a*d-b*c in (1,-1):
        img = {(a*x+b*y, c*x+d*y) for x,y in NB}
        if img == set(NB): SYM.append((a,b,c,d))
assert len(SYM) == 12

def hexnorm(x, y):
    return max(abs(x), abs(y)) if x*y >= 0 else abs(x)+abs(y)

def hnf(v1, v2):
    # Hermite normal form of the lattice spanned by columns v1, v2 (2x2): ((a,0),(b,c)) a>0,c>0,0<=b<a
    import math
    (p,q),(r,s) = v1, v2
    # row-style: lattice vectors v1,v2; compute basis (a,0),(b,c) with c = gcd of y-components
    g, u, w = egcd(q, s)  # u*q + w*s = g
    c = abs(g)
    vb = (u*p + w*r, u*q + w*s)
    if vb[1] < 0: vb = (-vb[0], -vb[1])
    # vector with zero y: (s/g)*v1 - (q/g)*v2
    va = ((s//g)*p - (q//g)*r, 0)
    a = abs(va[0])
    b = vb[0] % a
    return (a, b, c)

def egcd(a, b):
    if b == 0: return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y

def lattices(n):
    seen = set()
    for a in range(1, n+1):
        if n % a: continue
        c = n // a
        for b in range(a):
            key = canon(a, b, c)
            if key in seen: continue
            seen.add(key)
            yield key

def canon(a, b, c):
    best = None
    for (p,q,r,s) in SYM:
        v1 = (p*a + q*0, r*a + s*0); v2 = (p*b + q*c, r*b + s*c)
        h = hnf(v1, v2)
        best = h if best is None or h < best else best
    return best

def ew(a, b, c):
    # shortest nonzero lattice vector in hex norm; search small combos
    best = 10**9
    R = a + c + 2
    for i in range(-R, R+1):
        for j in range(-R, R+1):
            if i == 0 and j == 0: continue
            x, y = i*a + j*b, j*c
            best = min(best, hexnorm(x, y))
    return best

def graph(a, b, c):
    n = a*c
    idx = lambda x, y: ((x - (y//c)*b) % a) + a*(y % c)  # reduce (x,y) mod L
    edges = set()
    for y in range(c):
        for x in range(a):
            u = idx(x, y)
            for dx, dy in [(1,0),(0,1),(1,1)]:
                v = idx(x+dx, y+dy)
                edges.add((min(u,v), max(u,v)))
    assert len(edges) == 3*n, (a,b,c,len(edges))
    return n, sorted(edges)

if __name__ == '__main__':
    import sys
    for n in range(7, int(sys.argv[1])+1):
        L = [(k, ew(*k)) for k in lattices(n)]
        L = [(k, e) for k, e in L if e >= 3]
        print(n, len(L), L)
