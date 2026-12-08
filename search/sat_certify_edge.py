"""Find a 4-colouring with a monochromatic matching of size <= k (smallest k in 0..3) by SAT.
Prints  alpha TAB k TAB u-v;... TAB colours  (same format as flipsearch --mode certify).
Used for the 32 sweep-1 graphs on which flipsearch hit its node limit."""
import sys, itertools
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153
def solve(n, E, k):
    X = lambda v, c: 4*v + c + 1
    top = 4*n
    cls = [[X(v, c) for c in range(4)] for v in range(n)]
    cls += [[-X(v, a), -X(v, b)] for v in range(n) for a, b in itertools.combinations(range(4), 2)]
    Y = []
    for (u, v) in E:
        top += 1; Y.append(top)
        for c in range(4): cls.append([-X(u, c), -X(v, c), top])
    inc = {}
    for (u, v), y in zip(E, Y): inc.setdefault(u, []).append(y); inc.setdefault(v, []).append(y)
    for ys in inc.values(): cls += [[-a, -b] for a, b in itertools.combinations(ys, 2)]
    if k == 0: cls += [[-y] for y in Y]
    else:
        enc = CardEnc.atmost(Y, bound=k, top_id=top, encoding=EncType.seqcounter); cls += enc.clauses
    with Cadical153(bootstrap_with=cls) as s:
        if not s.solve(): return None
        m = set(l for l in s.get_model() if l > 0)
        return [next(c for c in range(4) if X(v, c) in m) for v in range(n)]
for line in sys.stdin:
    alpha = line.strip().split("\t")[0]
    ns, rest = alpha.split(" ", 1); n = int(ns)
    rot = [[(ord(c)-97) if c.islower() else (ord(c)-65+26) for c in r] for r in rest.split(",")]
    E = sorted({(min(u, v), max(u, v)) for u in range(n) for v in rot[u]})
    for k in range(4):
        col = solve(n, E, k)
        if col is not None: break
    if col is None: print(f"{alpha}\t-1\t-\t-"); continue
    M = [(u, v) for (u, v) in E if col[u] == col[v]]
    print(f"{alpha}\t{len(M)}\t{';'.join(f'{u}-{v}' for u, v in M) or '-'}\t{''.join(map(str, col))}")
