"""Targeted search for an even-order 4-connected toroidal triangulation with
m(T) = 3: apply every nontrivial vertex split to given rotation systems
(surftri alpha lines, rotation order) and test m(T) <= 2 by SAT."""
import sys, itertools
sys.path.insert(0, 'newconj')
import mtool

def rot_from_alpha(line):
    parts = line.split()
    rows = (parts[1] if parts[0].isdigit() else parts[0]).split(',')
    return [[ord(ch) - 97 for ch in r] for r in rows]

def check_rot(rot):
    # every consecutive pair in a rotation must be adjacent (triangulation)
    adj = [set(r) for r in rot]
    for v, r in enumerate(rot):
        for i in range(len(r)):
            assert r[(i+1) % len(r)] in adj[r[i]], (v, r)

def split(rot, v, i, j):
    """split v along neighbours a=rot[v][i], b=rot[v][j] (i<j, arcs nonempty)."""
    r = rot[v]; d = len(r); a, b = r[i], r[j]
    arc1 = r[i:j+1]               # a .. b
    arc2 = r[j:] + r[:i+1]        # b .. a
    z = len(rot)
    new = [list(x) for x in rot] + [None]
    new[v] = arc1 + [z]           # v keeps a..b, then z (between b and a)
    new[z] = arc2 + [v]           # z gets b..a, then v
    # fix rotations of neighbours: interior of arc2 now see z instead of v
    for w in arc2[1:-1]:
        new[w] = [z if x == v else x for x in new[w]]
    # a: insert z between v and its arc2-side neighbour; b similarly
    def insert(w, other):
        rw = new[w]; k = rw.index(v)
        if rw[(k+1) % len(rw)] == other: rw.insert(k+1, z)
        elif rw[(k-1) % len(rw)] == other: rw.insert(k, z)
        else: raise ValueError
    insert(a, arc2[-2]); insert(b, arc2[1])
    return new

def edges_of(rot):
    return sorted({(min(u, w), max(u, w)) for u, r in enumerate(rot) for w in r})

def main(lines):
    seen = 0; hits = 0
    for line in lines:
        rot = rot_from_alpha(line); check_rot(rot)
        for v in range(len(rot)):
            d = len(rot[v])
            for i, j in itertools.combinations(range(d), 2):
                if j - i < 2 or d - (j - i) < 2: continue
                new = split(rot, v, i, j); check_rot(new)
                n, E = len(new), edges_of(new)
                assert len(E) == 3 * n
                seen += 1
                if mtool.solve(n, E, 4, False, 2) is None:
                    hits += 1
                    print('M3', n, ','.join(''.join(chr(97+x) for x in r) for r in new), flush=True)
    print('splits tested', seen, 'with m = 3:', hits)

if __name__ == '__main__':
    main([l.split('\t')[0] for l in open(sys.argv[1]) if l.strip()])
