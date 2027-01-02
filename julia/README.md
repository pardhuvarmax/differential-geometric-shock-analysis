# The analysis in Julia

Every Python file of this repository has a Julia counterpart here. Both read the same stored fields and print the same tables. The flow solver itself is C++ and is shared.

## Use

Needs Julia and the `xz` program. Written and tested with Julia 1.13.6, to which `Manifest.toml` belongs; with another version, delete that file first. The first start installs and compiles the plotting library, which can take 20 minutes; later starts take seconds.

```bash
julia --project=julia -e 'using Pkg; Pkg.instantiate()'
julia --project=julia -t auto julia/scripts/analysis.jl              # all tables and figures
julia --project=julia -t auto julia/scripts/analysis.jl cylinder     # one of them
julia --project=julia -t auto julia/test/runtests.jl                 # checks, about two minutes
julia julia/scripts/run_cases.jl --group wedge --jobs 2 --check      # rerun cases, no packages needed
```

From the top folder, `make julia` and `make julia-test` do the same. Tables go to `julia/tables/` and figures to `julia/figures/`, so nothing that Python wrote is replaced.

In the Julia prompt:

```julia
using DGSA
m = DGSA.Cylinder.measure("cyl_teno_hlle_48_fit")
m.k4, m.F.kappa0        # measured and exact curvature at the nose
```

## Files

| Python | Julia | Contents |
|---|---|---|
| `python/shock.py` | `src/shock.jl` | shock locators, smoothing, curvature |
| `python/shockfit.py` | `src/shockfit.jl` | shock-fitted solver for the cylinder |
| `python/reference.py` | `src/reference.jl` | exact oblique shock, stored shock-fitted flows |
| `python/riemann.py` | `src/riemann.jl` | exact Riemann solver |
| `python/fields.py` | `src/fields.jl` | reader for solver output |
| `python/style.py` | `src/style.jl` | plot style |
| `python/verification.py` | `src/verification.jl` | Riemann problems, vortex |
| `python/locators.py` | `src/locators.jl` | locators on the exact flow |
| `python/rotated.py` | `src/rotated.jl` | plane shock at an angle |
| `python/wedge.py` | `src/wedge.jl` | oblique shock on a ramp |
| `python/cylinder.py` | `src/cylinder.jl` | bow shock |
| `python/alignment.py` | `src/alignment.jl` | grids that follow the shock |
| `scripts/run_cases.py` | `scripts/run_cases.jl` | runs cases, compares with stored fields |
| `scripts/follow_shock.py` | `scripts/follow_shock.jl` | lets the grid follow the shock |
| `tests/test_all.py` | `test/runtests.jl` | checks |
| NumPy, SciPy | `src/numerics.jl` | smoothing spline, root finding, Chebyshev series |

`src/DGSA.jl` ties them together and `scripts/analysis.jl` runs them. Apart from the plotting library CairoMakie, only Julia's standard library is used.

## Agreement with Python

| Quantity | Difference |
|---|---|
| tables of the ramp, the cylinder and the grid alignment | none in any printed digit |
| tables of the Riemann problems, the vortex and the plane shock | none, except numbers that are themselves rounding error (10⁻¹³ and below) |
| equal-area and midpoint locators, curvature | about 10⁻¹⁰ |
| shock-fitted solver at Mach 6 | 2 x 10⁻¹², same number of steps |
| a stored ramp field and a vortex log, rerun with `run_cases.jl --check` | none, byte for byte |
| error-function locator | nose curvature (ℓ = 0.4 R) to 0.2% on the four runs compared, see below |

The error-function locator interpolates between cells. Python uses a Delaunay triangulation, which is not unique on a polar grid; Julia interpolates in radius and angle. On the exact flow with a sharp jump this moves the mean by up to 0.4%, far less than the locator's own scatter. Nothing but the comparison of locators uses it.

The agreement is part of the tests. It shows that the analysis is coded correctly twice; it is no check on the solver or on the method, which both versions share.

One difference in order: arrays are `rho[i, j]` here, first index along the wall, where Python has `rho[j, i]`.
