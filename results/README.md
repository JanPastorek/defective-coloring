# Results

* `raw/` holds, per generator, order and `res/mod` part, the output of
  `conjecture/run_part.sh`: `*.gen.txt` (surftri's own count line and the
  plugin statistics), `*.{vertex,edge}.summary.json`, and `*.cex.txt`
  (counterexamples, one alpha line each).
* Certificates (`*.certs.gz`) are committed for $n \le 11$ only. For larger
  orders they are kept next to the run directories on the cluster and in the
  project files, because they are large (one line per graph).
* `summary.md` and `summary.json` are produced by
  `python3 conjecture/merge_summaries.py results/raw --md results/summary.md --json results/summary.json`.

All numbers are computational evidence for the listed orders only.
