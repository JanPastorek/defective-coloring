# 4-connected toroidal triangulations needing |M| = 3 (edge reading)

Certificate lines: `<alpha> TAB <M> TAB <colouring>` (see conjecture/README.md).

* `edge_M3_all_n7-11.tsv` (248 lines: 1, 1, 5, 28, 213 for $n = 7..11$) and
  `edge_M3_4c_n7-11.tsv` (2 lines: $n = 7$ and $11$): every certificate line
  with $|M| = 3$ from the edge certificates of all triangulations and of the
  4-connected ones, extracted before those certificates were removed from the
  repository; re-verified with `verify_matching_certs.py --mode edge --expect`.
* `edge_M3_4c_n{11,13,15}.tsv`: added by another thread (see `conjecture/draw_defects.py`).
* `edge_M3_4c_n{13,15,17}_surftri4c.tsv`: extracted on PERUN from the verified
  `surftri_4c` edge certificates (all lines whose M has 3 edges; job 202688,
  `slurm/extract_m3.sh`) and re-verified with `verify_matching_certs.py --mode edge`.
  Counts 5, 2, 6. The alpha lines can differ from the files above for the
  same map, since each generator writes its own labelling.

## All 4-connected graphs needing |M| = 3, n <= 19

`all_M3_4c.tsv` collects the 39 certificate lines (K7, then n = 11, 13, 15, 17, 19);
`all_M3_4c_props.tsv` is the output of `python3 conjecture/extremal_props.py all_M3_4c.tsv`:
chromatic number, clique number, the least number of monochromatic edges in a
3-colouring whose monochromatic edges form a matching ("none" if there is no such
3-colouring), whether that is <= 3 (i.e. chi(T/M) <= 3 for a matching M, |M| <= 3),
the same minimum for 4 colours, edge-width and face-width.

`all_M3_4c_defect_classes.tsv` (`conjecture/defect_classes.py`): the least number of
colour classes that contain all the monochromatic edges, in a 4-colouring whose
monochromatic edges form a matching of at most 3 edges (and with no bound on the
number of edges), with one realised defect vector (monochromatic edges per class).

## All triangulations (not only 4-connected), edge reading, min |M| = 3

`edge_M3_all_n{7,8,9,10,11,13}.tsv`: every certificate line with |M| = 3 from the
`surftri` edge certificates (1, 1, 5, 28, 213, 11,244 lines; the counts equal
`by_min_M[3]` in `results/summary.json`; all re-verified with
`verify_matching_certs.py --mode edge`). Most of them contain K7.

`edge_M3_all_n12.tsv`, `edge_M3_all_n14.tsv` and `edge_M3_all_n15.tsv.gz` (1,506,
83,255 and 623,384 lines) come from a re-run of the edge reading on all
triangulations of these orders (`slurm/rerun_min3_all.sh`, PERUN job 203889, on the
SCRATCH tier; `imcheck -e -t`, no certificates kept). The counts equal `by_min_M[3]`
of the original runs, and every line was re-verified with
`verify_matching_certs.py --mode edge --expect <lines>` (0 failures). The K7-free
ones among them number 1, 203 and 2,346 (`K7_free_by_min_M[3]` in the run summaries).
The full run output is kept on PERUN at
`/mnt/project/perun2601450/defective-coloring/dc-4conn-results/min3_all/`.
