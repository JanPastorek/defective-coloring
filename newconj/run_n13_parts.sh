#!/bin/bash
# Resumable: n = 13 census in 64 parts, both defect vectors; one summary line per part.
# Output dir given as $1 (persistent); a part is skipped if its summary exists.
OUT=$1; N=${2:-13}; MOD=${3:-64}
cd "$(dirname "$0")/.."
for p in $(seq 0 $((MOD-1))); do
  for d in 0,0,1,1 0,0,0,2; do
    tag=${d//,/}_p$p
    [ -s "$OUT/$tag.sum" ] && continue
    (cd surftri && ./surftri -a $N 1 $p/$MOD 2>/dev/null) | python3 newconj/defect.py - $d "$OUT/$tag.fail" failonly > "$OUT/$tag.tmp" && mv "$OUT/$tag.tmp" "$OUT/$tag.sum"
  done
done
