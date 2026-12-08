#!/bin/bash
# Compare 4-connected counts at order N: surftri -m4 + sepfilter vs surftri_4c (+ sepfilter).
#   sbatch --export=ALL,N=16,MOD=2048 slurm/compare4c.sh
#SBATCH --job-name=dc4-cmp
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --mem-per-cpu=1G
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm/logs/%x_%j.log
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${N:?}" "${MOD:?}"
O=results/compare4c/n$N; mkdir -p $O
export N MOD O
one() {
  local r=$1 g=$2 opt=$3 t=$O/${2}_n${N}_${1}of${MOD}
  [ -s $t.sep.json ] && grep -q "triangulations written" $t.gen.txt 2>/dev/null && return 0
  (cd surftri && ./$g $opt -a $N 1 $r/$MOD 2> ../$t.gen.txt) | fourconn/sepfilter -s $t.sep.json -l "$g $opt n=$N $r/$MOD"
}
export -f one
echo "$(date -Is) start N=$N MOD=$MOD"
for r in $(seq 0 $((MOD-1))); do echo "$r surftri -m4"; echo "$r surftri_4c -"; done \
  | xargs -P 128 -L1 bash -c 'one $0 $1 "$( [ "$2" = - ] || echo $2 )"'
echo "$(date -Is) end"
python3 - <<'PY'
import glob, json, re, os
O = os.environ["O"]; N = os.environ["N"]; MOD = int(os.environ["MOD"])
for g, tag in (("surftri", "surftri -m4 + sepfilter"), ("surftri_4c", "surftri_4c (+ sepfilter)")):
    js = sorted(glob.glob(f"{O}/{g}_n{N}_*of{MOD}.sep.json"))
    tot = {}
    gen = cpu = 0
    for j in js:
        for k, v in json.load(open(j)).items():
            if k != "label": tot[k] = tot.get(k, 0) + v
        t = open(j.replace(".sep.json", ".gen.txt")).read()
        m = re.search(r"(\d+) triangulations written to stdout; cpu=([\d.]+)", t)
        gen += int(m.group(1)); cpu += float(m.group(2))
    print(f"{tag}: parts={len(js)}/{MOD} generated={gen} gen_cpu={cpu:.0f}s {json.dumps(tot)}")
PY
