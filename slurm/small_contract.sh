#!/bin/bash
# Contraction reading for n = 7..12 (MOD 1), both generators; vertex/edge exist already.
#SBATCH --job-name=dc4-k-small
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem-per-cpu=1G
#SBATCH --time=04:00:00
#SBATCH --output=slurm/logs/%x_%j.log
cd "$SLURM_SUBMIT_DIR"
for g in surftri_4c surftri; do for n in 7 8 9 10 11 12; do echo "$g $n"; done; done \
 | xargs -P 12 -L1 bash -c 'GEN=$0 N=$1 MOD=1 RES=0 MODES=contract CERTS=1 PAR=1 OUT=$PWD/results/raw REPO=$PWD slurm/batch_parts.sh'
