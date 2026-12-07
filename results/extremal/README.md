# 4-connected toroidal triangulations needing |M| = 3 (edge reading)

Certificate lines: `<alpha> TAB <M> TAB <colouring>` (see conjecture/README.md).

* `edge_M3_4c_n{11,13,15}.tsv`: added by another thread (see `conjecture/draw_defects.py`).
* `edge_M3_4c_n{13,15,17}_surftri4c.tsv`: extracted on PERUN from the verified
  `surftri_4c` edge certificates (all lines whose M has 3 edges; job 202688,
  `slurm/extract_m3.sh`) and re-verified with `verify_matching_certs.py --mode edge`.
  Counts 5, 2, 6. The alpha lines can differ from the files above for the
  same map, since each generator writes its own labelling.
