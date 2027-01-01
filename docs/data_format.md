# Data formats

## `cases/cases.txt`

One line per run: `name | group | arguments of bin/dgsa`. The arguments are explained at the top of `src/dgsa.cpp`.

Names are `case_scheme_flux_cells`, with `first`, `muscl`, `wenoz` or `teno` for the scheme. Endings: `_d1` to `_d7` grid shifted by 1/8 to 7/8 of a cell, `_M4` Mach number (6 if absent), `_minmod` and `_vanleer` limiter (van Albada if absent). Ramp runs are `wedge_cart` on square cells and `wedge_rays` on a grid with one family of lines parallel to the shock.

## Fields: `data/fields/*.bin.xz`

Little-endian binary, the last step of the run:

| Bytes | Type | Contents |
|---|---|---|
| 8 | 2 x int32 | ni, nj |
| 8 (ni+1)(nj+1) | float64 | x of the grid nodes, `[nj+1][ni+1]` |
| 8 (ni+1)(nj+1) | float64 | y of the grid nodes |
| 32 ni nj | float64 | density, u, v, pressure, cell averages, `[nj][ni][4]` |

## Snapshots: `data/fields/*.snap.xz`

Density of a run that did not become steady, float32 `[k][nj][ni]`, ten snapshots 500 steps apart (200 for the ramp). They are in steps, not in time, because every cell uses its own time step. `fields.densities(name)` returns them, or the final field of a steady run.

## Units

| Case | Length | Density | Velocity | Pressure |
|---|---|---|---|---|
| `wedge` | ramp length | free stream | free-stream sound speed | p / (ρa²), so p / p∞ = 1.4 p |
| `cyl` | cylinder radius, origin at the centre, flow in +x | free stream | free-stream sound speed | as `wedge` |
| `sod` | tube length | left state | as in Sod's problem | left state |

The ramp cases use axes along and normal to the ramp, with the leading edge at the origin.

## Reference: `data/reference/`

- `fitted_flow.npz`: shock-fitted flow for Mach 4, 6, 10 and 20 as Chebyshev coefficients, and its stand-off and nose curvature. `reference.Fitted(M)` evaluates it. Written by `make reference`.
- `shockfit_sweep.csv`: stand-off and curvature for 15 Mach numbers from 3 to 100, from the bow-shock repository.

## Logs: `data/logs/`

- `*.txt`: the solver's summary. `fallbacks` counts faces that reverted to first order.
- `*.log`: every 200 steps: step, density residual, fallbacks so far.

## Tables: `data/tables/`

What the Python scripts print. `make figures` writes them again.
