#!/bin/bash
# n=N: split4 count over MOD parts, then surftri_m4c -m4 -u over the same MOD parts.
# Runs the two generators one after the other (each 128 parts in parallel) for timing.
#SBATCH --job-name=dc4-split4
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --mem-per-cpu=1G
#SBATCH --time=12:00:00
#SBATCH --output=slurm/logs/%x_%j.log
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
N=${N:-16}; MOD=${MOD:-128}
O=$PWD/results/compare4c/n$N; mkdir -p $O
export N MOD O SPLIT4_ALPHA=$PWD/surftri/genus1.alpha TIMEFORMAT='%R %U %S'
p_split4() { cd surftri; { time ../tools/split4 $N count $1/$MOD 2> $O/split4_n${N}_$1of$MOD.txt ; } 2> $O/split4_n${N}_$1of$MOD.time; }
p_m4c()    { cd surftri; { time ./surftri_m4c -m4 -u $N 1 $1/$MOD 2> $O/m4c_n${N}_$1of$MOD.txt ; } 2> $O/m4c_n${N}_$1of$MOD.time; }
export -f p_split4 p_m4c
for g in split4 m4c; do
  s=$(date +%s.%N)
  seq 0 $((MOD-1)) | xargs -P 128 -I{} bash -c "p_$g {}"
  e=$(date +%s.%N)
  echo "$g wall_total=$(echo "$e - $s" | bc)s"
done
python3 - <<'PY'
import glob, os, re
O, N, MOD = os.environ["O"], os.environ["N"], int(os.environ["MOD"])
for g, pat in (("split4", r"n=\d+ count=(\d+)"), ("m4c", r"(\d+) triangulations generated")):
    cnt = parts = 0; cpu = 0.0; mx = 0.0; walls = []
    for r in range(MOD):
        t = open(f"{O}/{g}_n{N}_{r}of{MOD}.txt").read()
        m = re.search(pat, t)
        if m: cnt += int(m.group(1)); parts += 1
        w, u, s = map(float, open(f"{O}/{g}_n{N}_{r}of{MOD}.time").read().split())
        cpu += u + s; walls.append(w)
    print(f"{g} n={N}: parts_ok={parts}/{MOD} count={cnt} cpu_total={cpu:.0f}s "
          f"part_wall max={max(walls):.1f}s median={sorted(walls)[len(walls)//2]:.1f}s part0_wall={walls[0]:.1f}s")
PY
