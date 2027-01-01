# Reproducibility record

Runs were made with the released solver, one thread each (g++, x86-64, flags of the `Makefile`). Those below were repeated from a fresh clone and compared with the stored results.

| Group | Runs repeated | Compared | Outcome |
|---|---|---|---|
| `sod` | 9 of 9 | final field, bytes | 9 identical |
| `vortex` | 9 of 9 | printed errors | 9 identical |
| `wedge` | 24 of 24 | final field, bytes | 24 identical |
| `cyl` | 2 of 16 (`cyl_muscl_hlle_24`, `cyl_teno_hllc_24`) | final field, bytes | 2 identical |

The other cylinder runs were made once. All tables and figures were drawn from the stored data.

The shock-fitted flows in `data/reference/fitted_flow.npz` were computed here with `python/shockfit.py`. `shockfit_sweep.csv` was copied from the bow-shock repository.
