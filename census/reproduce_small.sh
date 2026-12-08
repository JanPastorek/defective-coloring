#!/usr/bin/env bash
# Rebuild surftri, run the census for n = ${MINN:-7}..${MAXN:-10} and verify every certificate.
#   METHOD=exact|fast|inherit (default exact)    how colorings are found (see run_census.py)
#   SOLVER=cpsat|dfs          (default cpsat)    exact solver: every graph (exact) or fallback only
#   SHARDS=M                  (default 1)        res/mod parts, run in parallel
# Expected counts (surftri 0.989): n=7:1 8:7 9:112 10:2109 11:37867 12:605496 13:8778329.
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${OUT:-$HERE/results}"
METHOD="${METHOD:-exact}"
SOLVER="${SOLVER:-cpsat}"
SHARDS="${SHARDS:-1}"
BUILD="$(mktemp -d)"
cp -r "$HERE/surftri/." "$BUILD/"
make -C "$BUILD" surftri >/dev/null
if [ "$METHOD" = inherit ]; then
  make -C "$BUILD" surftri_dc DCINC="$HERE/fastcolor" >/dev/null
fi
if [ "$METHOD" = fast ]; then
  make -C "$HERE/fastcolor" dcfast >/dev/null
fi
DEFECTS=(0,1,1,1 0,0,1,2 0,0,0,3)
GEN=surftri
[ "$METHOD" = inherit ] && GEN=surftri_dc
export DCOLOR_DEFECTS="${DEFECTS[*]}"
for n in $(seq "${MINN:-7}" "${MAXN:-10}"); do
  for r in $(seq 0 $((SHARDS - 1))); do
    (
      tag=$(printf "shard%04d-%04d" "$r" "$SHARDS")
      python3 "$HERE/census/run_census.py" --order "$n" --shard "$r/$SHARDS" \
          --method "$METHOD" --solver "$SOLVER" \
          --generate "./$GEN -a $n 1 $r/$SHARDS" --generate-cwd "$BUILD" \
          --source-cmd "$GEN -a $n 1 $r/$SHARDS" \
          --defects "${DEFECTS[@]}" --out-dir "$OUT" \
          --jobs "${JOBS:-$(( ($(nproc) + SHARDS - 1) / SHARDS ))}"
      ( cd "$BUILD" && ./surftri -a "$n" 1 "$r/$SHARDS" 2>/dev/null ) \
        | python3 -I "$HERE/census/verify_certificates.py" "$OUT"/n"$n"/d*/"$tag".json > "$OUT/n$n/verify_$tag.jsonl"
      cat "$OUT/n$n/verify_$tag.jsonl"
    ) &
  done
  wait
done
rm -rf "$BUILD"
