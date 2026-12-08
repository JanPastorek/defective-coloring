#!/bin/bash
# Build surftri and submit the census as Slurm array jobs.
#
#   slurm/submit_all.sh [--orders "7 8 ... 14"] [-- extra sbatch options]
#
# Environment: RESULTS (default $REPO/census-results), VENV (python venv to
# activate on the nodes), and any sbatch options after "--", for example
#   slurm/submit_all.sh -- --partition=cpu --account=myproj
#
# Shard counts M below keep every task to roughly 10-20 minutes on 32 cores at
# the ~4.3 ms per graph per defect vector measured on one core (n = 12 sample).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
RESULTS="${RESULTS:-$REPO/census-results}"
ORDERS="7 8 9 10 11 12 13 14"
if [[ "${1:-}" == "--orders" ]]; then ORDERS="$2"; shift 2; fi
if [[ "${1:-}" == "--" ]]; then shift; fi
declare -A SHARDS=([7]=1 [8]=1 [9]=1 [10]=1 [11]=1 [12]=2 [13]=8 [14]=50)
make -C "$REPO/surftri" surftri >/dev/null
mkdir -p "$REPO/slurm-logs" "$RESULTS"
cd "$REPO"
for n in $ORDERS; do
  M=${SHARDS[$n]}
  jid=$(sbatch --parsable --array=0-$((M - 1)) --job-name="torus-n$n" \
        --export=ALL,N="$n",M="$M",REPO="$REPO",RESULTS="$RESULTS",VENV="${VENV:-}" \
        "$@" slurm/census_array.sbatch)
  echo "n=$n M=$M job=$jid"
done
