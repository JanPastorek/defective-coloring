"""SAT test of (d_1,...,d_k)-colourability: Delta(G[class i]) <= d_i.
Usage: defect.py FILE d1,d2,d3,d4 OUT   (FILE: surftri -a lines)
Writes, for each graph, 1/0 and a witness colouring; prints counts and
whether each non-colourable graph contains K7."""
import sys, itertools, collections, multiprocessing as mp
sys.path.insert(0, 'newconj')
from mtool import parse_alpha
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
import networkx as nx

def colourable(n, edges, d):
    k = len(d); pool = IDPool(); cl = []
    x = lambda v, c: pool.id(('x', v, c))
    for v in range(n):
        cl.append([x(v, c) for c in range(k)])
        for a, b in itertools.combinations(range(k), 2):
            cl.append([-x(v, a), -x(v, b)])
    nb = [[] for _ in range(n)]
    for u, v in edges:
        nb[u].append(v); nb[v].append(u)
    for c in range(k):
        if d[c] == 0:
            for u, v in edges: cl.append([-x(u, c), -x(v, c)])
            continue
        y = lambda u, v: pool.id(('y', min(u, v), max(u, v), c))
        for u, v in edges:
            cl.append([-x(u, c), -x(v, c), y(u, v)])
        for v in range(n):
            lits = [y(v, w) for w in nb[v]]
            if len(lits) > d[c]:
                cl += CardEnc.atmost(lits=lits, bound=d[c], vpool=pool, encoding=EncType.seqcounter).clauses
    with Cadical153(bootstrap_with=cl) as s:
        if not s.solve(): return None
        m = set(l for l in s.get_model() if l > 0)
    col = [next(c for c in range(k) if x(v, c) in m) for v in range(n)]
    # independent check of the witness
    for c in range(k):
        for v in range(n):
            if col[v] == c:
                assert sum(col[w] == c for w in nb[v]) <= d[c]
    return col

def has_k7(n, edges):
    G = nx.Graph(edges)
    return any(len(q) >= 7 for q in nx.find_cliques(G))

def work(a):
    line, d = a
    n, E = parse_alpha(line)
    col = colourable(n, E, d)
    return line.strip(), col, (None if col else has_k7(n, E))

if __name__ == '__main__':
    f, d, out = sys.argv[1], tuple(map(int, sys.argv[2].split(','))), sys.argv[3]
    src = sys.stdin if f == '-' else open(f)
    lines = (l for l in src if l.strip())
    only_fail = len(sys.argv) > 4 and sys.argv[4] == 'failonly'
    cnt = collections.Counter()
    with mp.Pool(4) as p, open(out, 'w') as fo:
        for line, col, k7 in p.imap(work, ((l, d) for l in lines), chunksize=256):
            key = 'yes' if col else ('no_K7' if k7 else 'no_K7free')
            cnt[key] += 1
            if only_fail and key == 'yes': continue
            fo.write(f"{key}\t{''.join(map(str,col)) if col else '-'}\t{line}\n")
    print(f, d, dict(cnt), sum(cnt.values()))
