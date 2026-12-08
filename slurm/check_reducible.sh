#!/bin/bash
# Completeness check for split4 at order N: every 4-connected triangulation is
# irreducible or has a 4-connectivity-preserving contraction.
#SBATCH --job-name=dc4-reduc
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
N=${N:-17}; MOD=${MOD:-512}
O=$PWD/results/compare4c/reducible_n$N; mkdir -p $O
export N MOD O
one() {
  [ -s $O/p$1.err ] && grep -q '^graphs=' $O/p$1.err && return 0
  cd surftri && ./surftri_m4c -m4 -a $N 1 $1/$MOD 2> $O/p$1.gen | ../tools/check_reducible > $O/p$1.stuck 2> $O/p$1.err
}
export -f one
s=$(date +%s)
seq 0 $((MOD-1)) | xargs -P 128 -I{} bash -c 'one {}'
echo "wall=$(( $(date +%s) - s ))s"
cat $O/p*.err | awk -F'[ =]' '/^graphs=/{for(i=1;i<NF;i+=2) t[$i]+=$(i+1); k++} END{printf "parts=%d", k; for (x in t) printf " %s=%d", x, t[x]; print ""}'
grep -h "triangulations generated" $O/p*.gen | awk '{s+=$1} END{print "generator total=" s}'
cat $O/p*.stuck | wc -l | sed 's/^/stuck lines on stdout: /'
