import sys, collections, multiprocessing as mp
sys.path.insert(0, 'newconj')
import mtool
def work(args):
    line, oc, cap = args
    n, E = mtool.parse_alpha(line)
    m, col = mtool.minimum(n, E, 4, oc, cap)
    return m, line.strip(), col
if __name__ == '__main__':
    f, oc, cap, out = sys.argv[1], sys.argv[2] == '1', int(sys.argv[3]), sys.argv[4]
    lines = [l for l in open(f) if l.strip()]
    cnt = collections.Counter()
    with mp.Pool(4) as p, open(out, 'w') as fo:
        for m, l, col in p.imap(work, [(l, oc, cap) for l in lines], chunksize=64):
            cnt[m] += 1
            fo.write(f"{m}\t{''.join(map(str,col)) if col else '-'}\t{l}\n")
    print(f, 'one_class' if oc else 'matching', dict(sorted(cnt.items(), key=lambda kv: (kv[0] is None, kv[0] or 0))), sum(cnt.values()))
