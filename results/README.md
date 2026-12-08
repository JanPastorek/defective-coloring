# Results

* `raw/` holds, per generator, order and `res/mod` part, the output of
  `conjecture/run_part.sh`: `*.gen.txt` (surftri's own count line and the
  plugin statistics), `*.{vertex,edge,contract}.summary.json`, and `*.cex.txt`
  (counterexamples, one alpha line each).
* Counterexample lists that are too large for git are not committed:
  contract reading of all triangulations for $n \ge 13$, vertex reading of
  all triangulations for $n = 15$, contract reading of 4-connected ones for
  $n \ge 15$. They are on PERUN under `dc-4conn/results/raw/`.
* `verify/verify_summary.txt`: certificate verification of every
  4-connected order 13..17, all readings. `crosscheck_contract/crosscheck.txt`:
  three-way agreement for the contract reading at small $n$.
  `figures/`: the $n = 8$ contraction counterexamples.
* Certificates (`*.certs.gz`) are committed for $n \le 11$ only. For larger
  orders they are kept next to the run directories on the cluster and in the
  project files, because they are large (one line per graph).
* `summary.md` and `summary.json` are produced by
  `python3 conjecture/merge_summaries.py results/raw --md results/summary.md --json results/summary.json`.

All numbers are computational evidence for the listed orders only.
