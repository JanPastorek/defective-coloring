import sys, time
sys.path.insert(0, 'newconj')
import sixreg, mtool
from defect import colourable
N0, N1 = int(sys.argv[1]), int(sys.argv[2])
for n in range(N0, N1+1):
    for key in sixreg.lattices(n):
        e = sixreg.ew(*key)
        if e < 3: continue
        nn, E = sixreg.graph(*key)
        chi = next(k for k in range(3, 8) if colourable(nn, E, (0,)*k))
        m, col = mtool.minimum(nn, E, 4, False, 6)
        m1, _ = mtool.minimum(nn, E, 4, True, 6)
        print(n, n % 4, key, 'ew', e, 'chi', chi, 'm', m, 'm_oneclass', m1, flush=True)
