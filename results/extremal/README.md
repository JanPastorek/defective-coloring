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

`conjecture/draw_m3_figure.py` checks the 39 lines of `all_M3_4c.tsv` (M is a 3-edge matching of T; every monochromatic edge is in M) and draws all of them on one page (the paper's figure of the graphs that need |M| = 3).

`all_M3_4c_0012_certs.tsv` (`conjecture/defect_0012.py`, exact backtracking): a
(0,0,1,2)-defective colouring of each of the 39 graphs in `all_M3_4c.tsv`, one line
`graph<TAB>n<TAB>colouring`. Rechecked from the edge sets alone by
`python3 conjecture/verify_defect_certs.py results/extremal/all_M3_4c.tsv results/extremal/all_M3_4c_0012_certs.tsv 0 0 1 2`
(prints `OK 39`; the same certificates fail for the vectors (0,0,1,1) and (0,0,0,0)).

`all_M3_4c_0011.tsv` (`conjecture/m3_0011_colorings.py`, exact backtracking): the
same 39 graphs as `all_M3_4c.tsv`, same format. For the 38 graphs other than K7 the
colouring is (0,0,1,1)-defective with exactly three monochromatic edges, which form
the matching M; K7's line is unchanged (K7 is not (0,0,1,1)-colourable). Rechecked by
`python3 conjecture/verify_0011_certs.py results/extremal/all_M3_4c.tsv results/extremal/all_M3_4c_0011.tsv`
(prints `OK 39`; it rejects the original file, a recoloured vertex, a non-matching M
and a changed K7 line). `conjecture/draw_m3_figure.py` now draws the figure from this file.
