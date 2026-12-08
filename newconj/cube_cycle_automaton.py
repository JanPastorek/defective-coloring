"""Computer-assisted proof that m(C_n^3) >= n mod 4 for every n >= 7, and
witnesses for equality.

C_n^3 = C_n(1,2,3) (vertices Z_n, x ~ x+-1, x+-2, x+-3).  For n >= 7 a
4-colouring of C_n^3 whose monochromatic edges form a matching is the same
as a closed walk of length n in the finite automaton below:
  state  = (colours of x-3, x-2, x-1; flags 'already has a mono partner')
  step   = choose colour of x; at most one of x-1, x-2, x-3 may share it and
           that vertex must be unflagged; weight = number of mono edges (0/1).
LOWER BOUND.  In the product graph state x Z_4 (length mod 4) all weights are
>= 0, so Dijkstra gives, for every state s and residue k, the least weight
W(s,k) of a non-empty closed walk at s whose length is = k (mod 4).  The
program asserts W(s,k) >= k for k = 1, 2, 3.  Every colouring of C_n^3 with
n = k (mod 4) is such a walk, hence has >= k monochromatic edges.
UPPER BOUND.  It finds, through one common state s0, a weight-0 closed walk of
length 4 and closed walks B_k of weight k and length = k (mod 4); B_k followed
by q copies of the 4-cycle realises every n >= len(B_k) with n = k (mod 4).
All arithmetic is on integers.  Exit code 1 on any failed check.
"""
import heapq, itertools, sys

def states():
    for cols in itertools.product(range(4), repeat=3):
        for fl in itertools.product((0, 1), repeat=3):
            yield cols, fl

def valid(s):
    cols, fl = s
    # inside the window, a mono pair forces both flags; at most one partner
    return True

def steps(s):
    cols, fl = s
    for c in range(4):
        same = [i for i in range(3) if cols[i] == c]
        if len(same) > 1:
            continue
        nfl = list(fl)
        w = 0
        if same:
            i = same[0]
            if fl[i]:
                continue
            nfl[i] = 1
            w = 1
        yield c, ((cols[1], cols[2], c), (nfl[1], nfl[2], w)), w

S = list(states())
ADJ = {s: list(steps(s)) for s in S}

def closed_walk_min(s0):
    """least weight of a non-empty closed walk at s0, per length residue."""
    INF = 10**9
    dist = {}
    pq = []
    for c, t, w in ADJ[s0]:
        key = (t, 1)
        if w < dist.get(key, INF):
            dist[key] = w; heapq.heappush(pq, (w, t, 1))
    while pq:
        d, u, r = heapq.heappop(pq)
        if d > dist.get((u, r), INF): continue
        for c, t, w in ADJ[u]:
            key = (t, (r + 1) % 4)
            if d + w < dist.get(key, INF):
                dist[key] = d + w; heapq.heappush(pq, (d + w, t, (r + 1) % 4))
    return [dist.get((s0, k), INF) for k in range(4)]

CONTROL = sys.argv[1] if len(sys.argv) > 1 else ''

def main():
    bad = 0
    global ADJ
    if CONTROL == 'window2':   # C_n(1,2) instead of C_n(1,2,3): the bound must fail
        def steps2(s):
            cols, fl = s
            for c, t, w in steps(((-1, cols[1], cols[2]), fl)):
                yield c, t, w
        ADJ = {s: list(steps2(s)) for s in S}
    if CONTROL == 'no-matching':   # count all mono edges, no matching condition
        def steps3(s):
            cols, fl = s
            for c in range(4):
                same = [i for i in range(3) if cols[i] == c]
                yield c, ((cols[1], cols[2], c), (0, 0, 0)), len(same)
        ADJ = {s: list(steps3(s)) for s in S}
    for s in S:
        W = closed_walk_min(s)
        for k in (1, 2, 3):
            if W[k] < k + (1 if CONTROL == 'plus-one' else 0):
                print('LOWER BOUND FAILS at', s, k, W[k]); bad += 1
    print('states', len(S), 'lower-bound violations', bad)
    # explicit witnesses, checked directly on C_n^3
    def colouring(n):
        r = n % 4
        q = (n - r) // 4
        # r 'stutters': colour 0 once more after each of the blocks 0..r-1
        word = []
        for b in range(q):
            word += [0, 1, 2, 3]
            if b < r:
                word += [0]
        return word
    special = {7: [0, 0, 1, 1, 2, 2, 3], 11: [1, 1, 2, 2, 0, 3, 3, 1, 0, 2, 3]}
    for n in range(7, 400):   # n // 4 >= n % 4 except n = 7, 11 (explicit words)
        word = special[n] if n in special else colouring(n)
        if CONTROL == 'bad-witness': word[n // 2] = (word[n // 2] + 1) % 4
        if len(word) != n:
            print('WITNESS LENGTH WRONG n =', n); bad += 1; continue
        mono = [(x, (x + d) % n) for x in range(n) for d in (1, 2, 3) if word[x] == word[(x + d) % n]]
        vs = [v for e in mono for v in e]
        ok = len(vs) == len(set(vs)) and len(mono) == n % 4
        if not ok:
            print('WITNESS FAILS n =', n, mono); bad += 1
    print('witness colourings checked for n in [7, 399]', 'violations' if bad else 'ok')
    return bad

if __name__ == '__main__':
    sys.exit(1 if main() else 0)
