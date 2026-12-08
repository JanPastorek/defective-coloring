#!/bin/bash
# Merge summaries and verify all surftri_4c certificates (both readings).
#SBATCH --job-name=dc4-post
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem-per-cpu=1G
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm/logs/%x_%j.log
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
R=results/raw; V=results/verify; mkdir -p $V
CPUS=${SLURM_CPUS_PER_TASK:-8}
echo "$(date -Is) merge"
python3 conjecture/merge_summaries.py $R --md results/summary.md --json results/summary.json; echo "merge rc=$?"

gencount() { grep -hoE '^[0-9]+ triangulations' "$@" | awk '{s+=$1} END{print s+0}'; }
jobs_file=$V/jobs.txt; : > $jobs_file
for n in 13 14 15 16 17; do
  ls $R/surftri_4c_n${n}_*of*.gen.txt >/dev/null 2>&1 || continue
  mod=$(ls $R/surftri_4c_n${n}_*of*.gen.txt | head -1 | sed -E 's/.*_[0-9]+of([0-9]+)\.gen\.txt/\1/')
  for mode in vertex edge contract; do
    if [ $n -le 15 ]; then
      exp=$(gencount $R/surftri_4c_n${n}_*of${mod}.gen.txt)
      echo "python3 conjecture/verify_matching_certs.py --mode $mode $R/surftri_4c_n${n}_*of${mod}.$mode.certs.gz --expect $exp > $V/4c_n${n}_${mode}_all.out 2>&1; echo rc=\$? >> $V/4c_n${n}_${mode}_all.out" >> $jobs_file
    else
      # chunks of 32 parts, each with its own expected count; totals summed below
      for ((c=0; c<mod; c+=32)); do
        files=""; gens=""
        for ((r=c; r<c+32 && r<mod; r++)); do files+=" $R/surftri_4c_n${n}_${r}of${mod}.$mode.certs.gz"; gens+=" $R/surftri_4c_n${n}_${r}of${mod}.gen.txt"; done
        exp=$(gencount $gens)
        echo "python3 conjecture/verify_matching_certs.py --mode $mode$files --expect $exp > $V/4c_n${n}_${mode}_chunk${c}.out 2>&1; echo rc=\$? >> $V/4c_n${n}_${mode}_chunk${c}.out" >> $jobs_file
      done
    fi
  done
done
echo "$(date -Is) verifying: $(wc -l < $jobs_file) tasks on $CPUS cpus"
# long single calls first
sort -t'_' -k1,1 $jobs_file | awk '/_all.out/{print; next}{rest=rest $0 "\n"} END{printf "%s", rest}' \
  | xargs -P "$CPUS" -d '\n' -I{} bash -c '{}'
echo "$(date -Is) verification done"
for n in 13 14 15 16 17; do for mode in vertex edge contract; do
  fs=$(ls $V/4c_n${n}_${mode}_*.out 2>/dev/null) || continue
  [ -n "$fs" ] || continue
  cat $fs | awk -v n=$n -v m=$mode '
    /^lines=/{split($0,a,/[ =]/); L+=a[2]; OK+=a[4]; C+=a[6]; F+=a[8]}
    /^rc=/{if ($0!="rc=0") bad++}
    /MISMATCH/{mm++}
    END{printf "surftri_4c n=%s %s: lines=%d verified=%d counterexamples=%d failed=%d nonzero_rc=%d count_mismatch=%d\n", n, m, L, OK, C, F, bad+0, mm+0}'
done; done | tee $V/verify_summary.txt
