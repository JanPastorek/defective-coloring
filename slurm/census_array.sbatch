#!/bin/bash
# One shard (res/mod) of the torus census for order N, all three defect vectors,
# followed by independent verification of the shard's certificates.
# Submit through slurm/submit_all.sh, which sets N, M, REPO, RESULTS.
#SBATCH --job-name=torus-census
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00
#SBATCH --output=slurm-logs/%x_%A_%a.out
set -euo pipefail
: "${N:?}" "${M:?}" "${REPO:?}" "${RESULTS:?}"
i=${SLURM_ARRAY_TASK_ID:?}
if [[ -n "${VENV:-}" ]]; then source "$VENV/bin/activate"; fi
PY=${PYTHON:-python3}
DEFECTS=(0,1,1,1 0,0,1,2 0,0,0,3)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cp "$REPO/surftri/surftri" "$REPO/surftri/genus1.alpha" "$WORK/"
cd "$WORK"
mkdir -p "$RESULTS/n$N"
tag=$(printf 'shard%04d-%04d' "$i" "$M")

# exit status 2 from run_census means "some graph not FEASIBLE": keep going so the
# manifest and the verify report are still written and inspected.
set +e
./surftri -a "$N" 1 "$i/$M" 2>"$RESULTS/n$N/surftri_$tag.log" \
  | "$PY" "$REPO/census/run_census.py" --order "$N" --shard "$i/$M" \
      --source-cmd "surftri -a $N 1 $i/$M" --defects "${DEFECTS[@]}" \
      --out-dir "$RESULTS" --jobs "${SLURM_CPUS_PER_TASK:-1}"
rc=$?
set -e
./surftri -a "$N" 1 "$i/$M" 2>/dev/null \
  | "$PY" -I "$REPO/census/verify_certificates.py" "$RESULTS/n$N"/d*/"$tag.json" \
  > "$RESULTS/n$N/verify_$(printf %04d "$i").jsonl" || true
cat "$RESULTS/n$N/verify_$(printf %04d "$i").jsonl"
exit $rc
