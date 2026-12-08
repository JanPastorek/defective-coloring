#!/bin/bash
# Slurm array job: one array task per surftri part.
#
#   sbatch --array=0-$((MOD-1)) --export=ALL,GEN=surftri_4c,N=16,MOD=256,OUT=$PWD/results/raw \
#          conjecture/slurm_array.sh
#
# Adjust --time / --mem / partition for the cluster. Each task is one core.
#SBATCH --job-name=imconj
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=24:00:00
#SBATCH --output=imconj_%A_%a.log
set -euo pipefail
: "${GEN:?}" "${N:?}" "${MOD:?}" "${OUT:?}"
HERE=${HERE:-${SLURM_SUBMIT_DIR:-.}/conjecture}   # sbatch from the repo root
"$HERE/run_part.sh" "$GEN" "$N" "${SLURM_ARRAY_TASK_ID}" "$MOD" "$OUT"
