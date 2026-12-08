"""For each graph needing |M|=3: how many colour classes must carry the defects?

For c = 1, 2, 3: 4-colourings where only classes 0..c-1 may contain monochromatic
edges, monochromatic edges form a matching. Reports the minimum number of
monochromatic edges (CP-SAT, optimal) or '-' if no such colouring exists.
c = 1 is a (0,0,0,1)-colouring; the census says the c = 3 minimum is 3.
"""
import sys
from ortools.sat.python import cp_model


def parse(alpha):
    head, body = alpha.split(None, 1)
    n = int(head)
    rot = [[ord(ch) - 97 for ch in r] for r in body.strip().split(",")]
    E = sorted({(min(u, w), max(u, w)) for u in range(n) for w in rot[u]})
    return n, E


def solve(n, E, c, cap=None):
    m = cp_model.CpModel()
    x = [[m.NewBoolVar("") for _ in range(4)] for _ in range(n)]
    for v in range(n):
        m.AddExactlyOne(x[v])
    mono = []
    inc = [[] for _ in range(n)]
    for u, w in E:
        for k in range(4):
            if k >= c:
                m.AddBoolOr([x[u][k].Not(), x[w][k].Not()])
        b = m.NewBoolVar("")
        for k in range(c):
            m.AddBoolOr([x[u][k].Not(), x[w][k].Not(), b])
        mono.append(b); inc[u].append(b); inc[w].append(b)
    for v in range(n):
        m.Add(sum(inc[v]) <= 1)
    if cap is not None:
        m.Add(sum(mono) <= cap)
    m.Minimize(sum(mono))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8
    r = s.Solve(m)
    if r == cp_model.INFEASIBLE:
        return None
    assert r == cp_model.OPTIMAL
    return int(s.ObjectiveValue())


print("n\tgraph\tc1\tc2\tc3")
for i, line in enumerate(l for l in open(sys.argv[1]) if l.strip()):
    n, E = parse(line.split("\t")[0])
    res = [solve(n, E, c) for c in (1, 2, 3)]
    print(n, i + 1, *("-" if r is None else r for r in res), sep="\t", flush=True)
