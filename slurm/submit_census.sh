#!/bin/bash
# Submit the census jobs (one or two jobs per generator/order). Prints job ids.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=$PWD/results/raw
S="sbatch --parsable --account=perun2601450 --partition=cpu_short --nodes=1 --ntasks=1 --mem-per-cpu=1G"
sub() {  # name cpus time GEN N MOD RES CERTS
  local id
  id=$($S --job-name="$1" --cpus-per-task="$2" --time="$3" \
      --export=ALL,GEN="$4",N="$5",MOD="$6",RES="$7",CERTS="$8",OUT="$OUT",PAR=$(( $2 / 2 )),REPO="$PWD" \
      slurm/batch_parts.sh)
  echo "$1 $id cpus=$2 time=$3 GEN=$4 N=$5 MOD=$6 RES=$7 CERTS=$8"
}
sub dc4-4c-n13   8   04:00:00 surftri_4c 13 8    0-7      1
sub dc4-4c-n14   64  06:00:00 surftri_4c 14 64   0-63     1
sub dc4-4c-n15   128 12:00:00 surftri_4c 15 512  0-511    1
sub dc4-4c-n16   256 1-00:00:00 surftri_4c 16 2048 0-2047 1
sub dc4-4c-n17a  256 2-00:00:00 surftri_4c 17 8192 0-4095    1
sub dc4-4c-n17b  256 2-00:00:00 surftri_4c 17 8192 4096-8191 1
sub dc4-all-n13  8   04:00:00 surftri    13 8    0-7      1
sub dc4-all-n14  64  06:00:00 surftri    14 64   0-63     0
sub dc4-all-n15  256 1-00:00:00 surftri  15 512  0-511    0
