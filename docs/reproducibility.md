# Reproducibility record

One thread per run, g++, x86-64, flags of the `Makefile`. The runs below were repeated from a clean copy of the repository and compared with the stored results.

| Group | Runs repeated | Compared | Outcome |
|---|---|---|---|
| `sod` | 9 of 9 | final field, bytes | 9 identical |
| `riemann` | 96 of 96 | final field, bytes | 96 identical |
| `vortex` | 16 of 16 | printed errors | 16 identical |
| `rotated`, `rotsod` | 140 of 140 | final field, bytes | 140 identical |
| `oddeven` | 3 of 30 | final field, bytes | 3 identical |
| `wedge` | 24 of 24 | final field, bytes | 24 identical |
| `cyl`, `mach` | 8 of 28 | final field, bytes | 8 identical |

The other runs were made once. All tables and figures were drawn from the stored data.

**Grids that follow the shock** were added last (groups `align` and `alignmach`, 86 runs). With that version of the solver 37 runs were repeated from a clean copy: all of `sod` and `vortex`, six runs each of the older cases and of the new grids. All were identical. The other new runs were made once.

**Change of the solver.** The moving shock and the positivity repair were added after the ramp and cylinder runs. The repeated runs above used the new solver, so the earlier results stand. Three things changed: `cyl_teno_hllc_48_M10` and `cyl_teno_hllc_48_M20`, which used to fail, now finish; the vortex errors moved by up to 0.16%, from a different rounding at the cut-off of the TENO weights; and runs that needed a repair say so in their log.

The shock-fitted flows in `data/reference/fitted_flow.npz` were computed here with `python/shockfit.py`. `shockfit_sweep.csv` was copied from the bow-shock repository.
