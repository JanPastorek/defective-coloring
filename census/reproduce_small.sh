#!/usr/bin/env bash
# Rebuild surftri, run the census for n = 7..${MAXN:-10} and verify every certificate.
# SOLVER=dfs uses the backtracking solver census/dcsolve.c instead of CP-SAT.
# Expected counts (surftri 0.989): n=7:1 8:7 9:112 10:2109 11:37867 12:605496.
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${OUT:-$HERE/results}"
BUILD="$(mktemp -d)"
cp -r "$HERE/surftri/." "$BUILD/"
make -C "$BUILD" surftri >/dev/null
DEFECTS=(0,1,1,1 0,0,1,2 0,0,0,3)
for n in $(seq 7 "${MAXN:-10}"); do
  ( cd "$BUILD" && ./surftri -a "$n" 1 2>/dev/null ) \
    | python3 "$HERE/census/run_census.py" --solver "${SOLVER:-cpsat}" --order "$n" --source-cmd "surftri -a $n 1" \
        --defects "${DEFECTS[@]}" --out-dir "$OUT" --jobs "${JOBS:-$(nproc)}"
  ( cd "$BUILD" && ./surftri -a "$n" 1 2>/dev/null ) \
    | python3 -I "$HERE/census/verify_certificates.py" "$OUT"/n"$n"/d*/shard0000-0001.json > "$OUT/n$n/verify_0000.jsonl"
  cat "$OUT/n$n/verify_0000.jsonl"
done
rm -rf "$BUILD"
