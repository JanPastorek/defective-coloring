#!/bin/bash
#SBATCH --job-name=dc4-pilot
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=slurm/logs/pilot_%j.log
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
P=results/pilot; mkdir -p $P
tm() { local l=$1; shift; local s=$(date +%s.%N); "$@"; local e=$(date +%s.%N); echo "$l wall=$(echo "$e-$s"|bc)s"; }
tm "surftri_4c n14 0/64 CERTS=1" conjecture/run_part.sh surftri_4c 14 0 64 $P &
CERTS=0 tm "surftri n14 0/64 CERTS=0" conjecture/run_part.sh surftri 14 0 64 $P &
wait
times
for f in $P/*.gen.txt; do echo "== $f"; cat $f; done
grep -h cpu_seconds $P/*.summary.json
ls -la $P
