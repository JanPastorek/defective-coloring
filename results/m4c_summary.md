# 4-connected toroidal triangulations, n = 18 and 19, edge reading (PERUN, 7 Dec 2026)

Generator: `surftri_m4c -m4` (surftri's min-degree-4 generator + separating-triangle
filter, `surftri/plugin_m4sep.c`); checker `conjecture/imcheck -e` (any matching M,
|M| <= 3, chi(T/M) <= 4, equivalently a 4-colouring whose monochromatic edges form
a matching of size <= 3). No certificates were written (CERTS=0); every part has a
summary, the generator log, and the certificate lines of graphs with min |M| = 3
(`*.edge.min3.txt`). Totals: `python3 slurm/m4c_totals.py` (checks all parts are
present and checked = generated in every part).

| n | parts | 4-connected triangulations | min \|M\| = 0 | 1 | 2 | 3 | counterexamples | rejected (min deg 4 with sep. triangle) | CPU gen + check | wall |
|---|---|---|---|---|---|---|---|---|---|---|
| 18 | 4096 | 27,751,879,887 | 15,843,649,089 | 11,790,900,321 | 117,330,477 | 0 | 0 | 4,413,163,864 | 14.4 + 14.9 core-h | 5.3 min, 2 nodes |
| 19 | 16384 | 204,668,746,424 | 126,457,906,369 | 77,593,080,940 | 617,759,091 | 24 | 0 | 39,998,751,299 | 108.1 + 116.9 core-h | 41.5 min, 2 nodes |

The 24 graphs with min |M| = 3 at n = 19 are in `extremal/edge_M3_4c_n19_m4c.tsv`
(re-verified by `verify_matching_certs.py --mode edge`; the SAT model of
`induced_matching.py --mode edge` confirms min |M| = 3 for all 24; `sepfilter` confirms
all are 4-connected). Two of them are 6-regular.

Jobs 202689, 202690 (n = 18), 202691, 202692 (n = 19).
