#!/bin/bash
# One part of a conjecture run:  generator -> imcheck for each reading in $MODES
# (default: vertex edge contract).
#
#   run_part.sh GEN N RES MOD OUTDIR
#     GEN    surftri | surftri_4c       (binary in $SURFTRI_DIR, default ../surftri)
#     N      number of vertices
#     RES/MOD  surftri splitting (part RES of MOD); MOD=1 for a single part
#
# Writes OUTDIR/<GEN>_n<N>_<RES>of<MOD>.{vertex,edge}.{summary.json,certs.gz,cex.txt}
# and OUTDIR/<GEN>_n<N>_<RES>of<MOD>.gen.txt (surftri's own count line).
# Under Slurm, use it from an array job with RES=$SLURM_ARRAY_TASK_ID.
set -euo pipefail
GEN=$1; N=$2; RES=$3; MOD=$4; OUT=$5
HERE=$(cd "$(dirname "$0")" && pwd)
SDIR=${SURFTRI_DIR:-$HERE/../surftri}
IMCHECK=${IMCHECK:-$HERE/imcheck}
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
TAG="$OUT/${GEN}_n${N}_${RES}of${MOD}"
SPLIT=""; [ "$MOD" -gt 1 ] && SPLIT="$RES/$MOD"
CERTS=${CERTS:-1}   # CERTS=0 skips writing certificates

certopt() { if [ "$CERTS" = 1 ]; then echo "-c /dev/fd/3"; fi; }

MODES=${MODES:-vertex edge contract}   # any subset; contract = T/M reading
flag() { case $1 in vertex) printf "";; edge) printf -- "-e";; contract) printf -- "-k";; esac; }

cd "$SDIR"
# build: gen | tee >(checker m1) >(checker m2) ... | checker mlast
set -- $MODES
last=${!#}
GENOPT=""; [ "$GEN" = surftri_m4c ] && GENOPT="-m4"   # min-degree-4 generator + separating-triangle filter
cmd="./$GEN $GENOPT -a $N 1 $SPLIT 2> \"$TAG.gen.txt\" | tee"
for m in "$@"; do
  [ "$m" = "$last" ] && break
  cmd+=" >( \"$IMCHECK\" $(flag $m) $(certopt) -x \"$TAG.$m.cex.txt\" -t \"$TAG.$m.min3.txt\" -s \"$TAG.$m.summary.json\" -l \"${GEN} n=$N part $RES/$MOD\" 3> >(gzip -c > \"$TAG.$m.certs.gz\") )"
done
cmd+=" | \"$IMCHECK\" $(flag $last) $(certopt) -x \"$TAG.$last.cex.txt\" -t \"$TAG.$last.min3.txt\" -s \"$TAG.$last.summary.json\" -l \"${GEN} n=$N part $RES/$MOD\" 3> >(gzip -c > \"$TAG.$last.certs.gz\")"
eval "$cmd"
wait
sleep 2   # let the gzip process substitutions flush; verify with --expect
