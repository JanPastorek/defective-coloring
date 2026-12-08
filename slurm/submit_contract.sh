#!/bin/bash
# Second round (Jan, 7 Dec): add the contraction reading T/M.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=$PWD/results/raw
S="sbatch --parsable --account=perun2601450 --partition=cpu_short --nodes=1 --ntasks=1 --mem-per-cpu=1G"
sub() {  # name cpus time GEN N MOD RES CERTS MODES
  local id
  id=$($S --job-name="$1" --cpus-per-task="$2" --time="$3" \
      --export=ALL,GEN="$4",N="$5",MOD="$6",RES="$7",CERTS="$8",MODES="$9",OUT="$OUT",PAR=$(( $2 / 2 )),REPO="$PWD" \
      slurm/batch_parts.sh)
  echo "$1 $id cpus=$2 time=$3 GEN=$4 N=$5 MOD=$6 RES=$7 CERTS=$8 MODES=$9"
  IDS+=":$id"
}
IDS=""
id=$(sbatch --parsable slurm/small_contract.sh); echo "dc4-k-small $id"; IDS+=":$id"
sub dc4-k-4c-n13  8   04:00:00   surftri_4c 13 8    0-7       1 contract
sub dc4-k-4c-n14  32  04:00:00   surftri_4c 14 64   0-63      1 contract
sub dc4-k-4c-n15  64  08:00:00   surftri_4c 15 512  0-511     1 contract
sub dc4-k-4c-n16  128 1-00:00:00 surftri_4c 16 2048 0-2047    1 contract
sub dc4-4c-n17a   256 2-00:00:00 surftri_4c 17 8192 0-4095    1 "vertex edge contract"
sub dc4-4c-n17b   256 2-00:00:00 surftri_4c 17 8192 4096-8191 1 "vertex edge contract"
sub dc4-k-all-n13 8   04:00:00   surftri    13 8    0-7       1 contract
sub dc4-k-all-n14 32  06:00:00   surftri    14 64   0-63      0 contract
sub dc4-all-n15   128 1-00:00:00 surftri    15 512  0-511     0 "vertex edge contract"
id=$(sbatch --parsable --dependency=afterany$IDS slurm/postprocess.sh); echo "dc4-post $id (afterany$IDS)"
