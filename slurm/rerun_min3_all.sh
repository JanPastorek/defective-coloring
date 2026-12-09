#!/bin/bash
# Re-run the edge reading on all triangulations n=12,14,15 (no certificates) to
# collect the certificate lines of graphs with min |M| = 3 (imcheck -t).
#SBATCH --job-name=dc4-min3all
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --mem-per-cpu=1G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/logs/%x_%j.log
cd "$SLURM_SUBMIT_DIR"
# Work on the SCRATCH tier, then keep a copy on the PROJECT tier.
O=${OUT:-/mnt/scratch/$USER/dc4-min3all}
KEEP=${KEEP:-/mnt/project/perun2601450/defective-coloring/dc-4conn-results/min3_all}
mkdir -p "$O" "$KEEP"
for spec in "12 1 0-0" "14 64 0-63" "15 512 0-511"; do
  set -- $spec
  GEN=surftri N=$1 MOD=$2 RES=$3 MODES=edge CERTS=0 PAR=128 OUT=$O REPO=$PWD slurm/batch_parts.sh
done
rsync -a "$O"/ "$KEEP"/
