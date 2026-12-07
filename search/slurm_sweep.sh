#!/bin/bash
# One array task runs CPT consecutive lines of configs.txt in parallel for SECONDS each.
#   sbatch --array=0-12 --cpus-per-task=16 --time=01:45:00 \
#          --export=ALL,SECONDS_PER=5400,OUT=$PWD/search/runs/sweep1 search/slurm_sweep.sh
#SBATCH --job-name=flipsearch
#SBATCH --output=search/runs/slurm-%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
CPT=${SLURM_CPUS_PER_TASK:-8}
OUT=${OUT:-$PWD/search/runs/sweep}
SECONDS_PER=${SECONDS_PER:-3600}
mkdir -p "$OUT"
BIN=search/flipsearch
[ -x "$BIN" ] || gcc -O3 -o "$BIN" search/flipsearch.c -lm
first=$(( SLURM_ARRAY_TASK_ID * CPT ))
for (( j = 0; j < CPT; j++ )); do
  line=$(sed -n "$(( first + j + 1 ))p" search/configs.txt)
  [ -z "$line" ] && continue
  tag=${line%% *}; args=${line#* }
  "$BIN" $args --seconds "$SECONDS_PER" --out "$OUT/$tag" > "$OUT/$tag.out" 2> "$OUT/$tag.err" &
done
wait
