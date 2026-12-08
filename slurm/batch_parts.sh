#!/bin/bash
# Run many surftri parts inside one Slurm job, PAR at a time.
#
#   sbatch [--cpus-per-task=C] --export=ALL,GEN=surftri_4c,N=16,MOD=2048,RES=0-1023,OUT=$PWD/results/raw \
#          slurm/batch_parts.sh
#
#   RES   range "a-b" and/or comma list "a,b,c-d" of part indices (0..MOD-1)
#   PAR   parallel parts (default: cpus / 3; each part runs generator + 2 checkers)
#   MODES readings to run (default "vertex edge contract"; e.g. MODES=contract)
#   CERTS passed through to run_part.sh (1 = keep certificates, 0 = skip)
# Parts whose two summaries and generator count already exist are skipped,
# so a job can be resubmitted after a timeout.
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=2-00:00:00
#SBATCH --output=slurm/logs/%x_%j.log
set -euo pipefail
: "${GEN:?}" "${N:?}" "${MOD:?}" "${RES:?}" "${OUT:?}"
REPO=${REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}
CPUS=${SLURM_CPUS_PER_TASK:-$(nproc)}
PAR=${PAR:-$(( CPUS / 3 > 0 ? CPUS / 3 : 1 ))}
export CERTS=${CERTS:-1}
export MODES=${MODES:-vertex edge contract}
mkdir -p "$OUT" "$REPO/slurm/logs"
TIMES="$REPO/slurm/logs/parttimes_${GEN}_n${N}_${SLURM_JOB_ID:-local}.tsv"

expand() {  # "0-3,7" -> 0 1 2 3 7
  local IFS=,; for r in $1; do
    if [[ $r == *-* ]]; then seq "${r%-*}" "${r#*-}"; else echo "$r"; fi
  done
}

done_part() {
  local t="$OUT/${GEN}_n${N}_$1of${MOD}" m
  for m in $MODES; do [[ -s $t.$m.summary.json ]] || return 1; done
  grep -qE '[0-9]+ triangulations (written|generated)' "$t.gen.txt" 2>/dev/null
}

run_one() {
  local r=$1 t0 t1
  if done_part "$r"; then echo "skip $r"; return 0; fi
  t0=$(date +%s.%N)
  "$REPO/conjecture/run_part.sh" "$GEN" "$N" "$r" "$MOD" "$OUT"
  t1=$(date +%s.%N)
  if done_part "$r"; then printf '%s\t%s\t%.1f\tok\n' "$r" "$MOD" "$(echo "$t1 - $t0" | bc)" >> "$TIMES"
  else printf '%s\t%s\t%.1f\tFAIL\n' "$r" "$MOD" "$(echo "$t1 - $t0" | bc)" >> "$TIMES"; return 1; fi
}
export -f run_one done_part; export GEN N MOD OUT REPO TIMES

echo "$(date -Is) start GEN=$GEN N=$N MOD=$MOD RES=$RES MODES=\"$MODES\" CERTS=$CERTS cpus=$CPUS par=$PAR host=$(hostname)"
rc=0
expand "$RES" | xargs -P "$PAR" -I{} bash -c 'run_one {}' || rc=$?
echo "$(date -Is) end rc=$rc"
fails=0
for r in $(expand "$RES"); do done_part "$r" || { echo "NOT DONE: part $r"; fails=$((fails+1)); }; done
echo "parts not done: $fails"
exit $rc
