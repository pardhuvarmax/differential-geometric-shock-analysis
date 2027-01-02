# Data formats

## `cases/cases.txt`

One line per run: `name | group | arguments of bin/dgsa`. The arguments are explained at the top of `src/dgsa.cpp`.

Names are `case_scheme_flux_cells`, with `first`, `muscl`, `wenoz` or `teno` for the scheme. Endings: `_d1` to `_d7` grid shifted by 1/8 to 7/8 of a cell, `_M4` Mach number (6 if absent), `_minmod` and `_vanleer` limiter (van Albada if absent). Ramp runs are `wedge_cart` on square cells and `wedge_rays` on a grid with one family of lines parallel to the shock.

Cylinder runs on other grids carry the name of the grid after the cells: `fit` follows the exact front of its own Mach number, `w4` and `w10` the fronts of Mach 4 and 10 in a Mach 6 flow, `self` the front found in the polar run of the same scheme, `arc` is 96 x 240 and `rad` 48 x 480 polar cells.

Shock tubes: `riemann_PROBLEM_SCHEME_FLUX_CELLS` (along the grid), `rotsod_ANGLE_...` (Sod's problem turned), `rotated_ANGLE_...` (Mach 6 shock, turned) and `oddeven_ANGLE_SCHEME_FLUX` (the same through disturbed gas). Angles 0, 8, 18, 27 and 45 stand for atan of 0, 1/7, 1/3, 1/2 and 1. `_weak` and `_none` have disturbances of 1e-5 and 0 instead of 1e-3.

## Fields: `data/fields/*.bin.xz`

Little-endian binary, the last step of the run:

| Bytes | Type | Contents |
|---|---|---|
| 8 | 2 x int32 | ni, nj |
| 8 (ni+1)(nj+1) | float64 | x of the grid nodes, `[nj+1][ni+1]` |
| 8 (ni+1)(nj+1) | float64 | y of the grid nodes |
| 32 ni nj | float64 | density, u, v, pressure, cell averages, `[nj][ni][4]` |

## Snapshots: `data/fields/*.snap.xz`

Density of a run that did not become steady, or of a moving shock at equal times (10 for `rotated`, 20 for `oddeven`, where the time step is common to all cells), float32 `[k][nj][ni]`. Steady cases have ten snapshots 500 steps apart (200 for the ramp). They are in steps, not in time, because every cell uses its own time step. `fields.densities(name)` returns them, or the final field of a steady run.

## Units

| Case | Length | Density | Velocity | Pressure |
|---|---|---|---|---|
| `wedge` | ramp length | free stream | free-stream sound speed | p / (ρa²), so p / p∞ = 1.4 p |
| `cyl` | cylinder radius, origin at the centre, flow in +x | free stream | free-stream sound speed | as `wedge` |
| `rotated`, `oddeven` | domain length 1; gas at rest ahead | ahead of the shock | sound speed ahead | as `wedge` |
| `riemann`, `rotsod`, `sod` | tube length | left state | as in Sod's problem | left state |

The ramp cases use axes along and normal to the ramp, with the leading edge at the origin.

## Reference: `data/reference/`

- `fitted_flow.npz`: shock-fitted flow for Mach 4, 6, 10 and 20 as Chebyshev coefficients, and its stand-off and nose curvature. `reference.Fitted(M)` evaluates it. Written by `make reference`.
- `front_*.txt`: fronts for the grid to follow (`shape=`): the range of angles in radians, then Chebyshev coefficients of the shock radius minus one. `front_6_from_muscl.txt` and `front_6_from_teno.txt` come from runs on the polar grid.
- `shockfit_sweep.csv`: stand-off and curvature for 15 Mach numbers from 3 to 100, from the bow-shock repository.

## Logs: `data/logs/`

- `*.txt`: the solver's summary. `repaired` counts cell updates replaced by first order to keep density and pressure positive; it appears only if there were any. `fallbacks` counts faces that reverted to first order.
- `*.log`: every 200 steps: step, density residual, fallbacks so far.

## Tables: `data/tables/`

What the Python scripts print. `make figures` writes them again.
