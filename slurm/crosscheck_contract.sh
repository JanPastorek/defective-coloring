#!/bin/bash
# Cross-check the contraction reading: imcheck -k vs. contract_bruteforce.py
# (explicit T/M) vs. induced_matching.py --mode edge-induced (SAT), small n.
#SBATCH --job-name=dc4-xcheck
#SBATCH --account=perun2601450
#SBATCH --partition=cpu_short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem-per-cpu=1G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/logs/%x_%j.log
set -uo pipefail
cd "${SLURM_SUBMIT_DIR}"
X=results/crosscheck_contract; mkdir -p $X
S=surftri
run() {  # gen n
  local g=$1 n=$2 f=$X/${1}_n$2
  (cd $S && ./$g -a $n 1 2>/dev/null) > $f.alpha
  conjecture/imcheck -k < $f.alpha > /dev/null 2> $f.imcheck.json.tmp; grep '^{' $f.imcheck.json.tmp > $f.imcheck.json
  python3 conjecture/contract_bruteforce.py $f.alpha > $f.brute.json
  python3 conjecture/induced_matching.py --mode edge-induced $f.alpha --summary $f.sat.json 2>/dev/null
  python3 - "$f" "$g" "$n" <<'PY'
import json, sys
f, g, n = sys.argv[1:]
a = json.load(open(f + ".imcheck.json")); b = json.load(open(f + ".brute.json")); c = json.load(open(f + ".sat.json"))
ka = [a["by_min_M"][str(k)] for k in range(4)] + [a["counterexamples"]]
kb = [b["by_min_M"][str(k)] for k in range(4)] + [b["counterexamples"]]
kc = [c["by_min_M"][str(k)] for k in range(4)] + [c["counterexamples"]]
print(f"{g} n={n} graphs={a['graphs']} imcheck={ka} brute={kb} sat={kc} "
      f"k7cex imcheck={a['counterexamples_containing_K7']} brute={b['counterexamples_containing_K7']} "
      f"{'AGREE' if ka == kb == kc else 'DISAGREE'}")
PY
}
export -f run; export X S
printf '%s\n' "surftri_4c 7" "surftri_4c 8" "surftri_4c 9" "surftri_4c 10" "surftri_4c 11" \
              "surftri 7" "surftri 8" "surftri 9" "surftri 10" \
  | xargs -P 9 -I{} bash -c 'run {}' | sort -k1,1 -k2,2V | tee $X/crosscheck.txt
# negative test for the contract verifier: an edge-reading certificate whose M is not induced
echo "--- verifier negative test (expect failed>0)"
(cd $S && ./surftri_4c -a 9 1 2>/dev/null) | conjecture/imcheck -e -c $X/edge9.cert 2>/dev/null
python3 - $X/edge9.cert > $X/notinduced.cert <<'PY'
import sys
for line in open(sys.argv[1]):
    a, m, c = line.rstrip("\n").split("\t")
    if m.count("-") >= 2:   # |M| >= 2
        n, body = a.split(None, 1); rot = body.split(",")
        es = [tuple(map(int, e.split("-"))) for e in m.split(";")]
        S = {x for e in es for x in e}
        if any(chr(97 + w) in rot[v] for v in S for w in S if (min(v, w), max(v, w)) not in es and v != w):
            print(line, end="")
PY
echo "non-induced certs: $(wc -l < $X/notinduced.cert)"
python3 conjecture/verify_matching_certs.py --mode contract $X/notinduced.cert 2>&1 | tail -2
python3 conjecture/verify_matching_certs.py --mode edge $X/notinduced.cert 2>&1 | tail -1
