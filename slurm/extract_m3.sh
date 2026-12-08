#!/bin/bash
# Extract certificate lines with |M| = 3 (edge reading) from the 4-connected certificates.
#SBATCH --job-name=dc4-m3
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem-per-cpu=1G
#SBATCH --time=04:00:00
#SBATCH --output=slurm/logs/%x_%j.log
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
for n in 13 15 17; do
  ls results/raw/surftri_4c_n${n}_*of*.edge.certs.gz | xargs -P 128 -I{} sh -c "zcat {} | awk -F'\t' '\$2 ~ /;.*;/'" \
    | sort > results/extremal/edge_M3_4c_n$n.tsv
  echo "n=$n lines=$(wc -l < results/extremal/edge_M3_4c_n$n.tsv)"
done
