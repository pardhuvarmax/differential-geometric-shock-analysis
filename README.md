# Differential-Geometric Shock Analysis
> Which part of a shock-capturing scheme bends the shock?

Computed shocks are judged by where they stand, seldom by their shape. Yet the curvature of a bow shock sets the vorticity and the entropy layer behind it. If a captured shock has the wrong curvature, which part of the method is to blame: the reconstruction, the flux, the grid, or the way the curvature was measured?

This repository holds a two-dimensional finite-volume solver in which **reconstruction and flux change independently**, a way to turn a captured shock into a curve and measure it, runs against exact and shock-fitted shapes, and a 72-page research proposal.

![Density behind the bow shock for three schemes.](figures/fields.png)
*Mach 6 cylinder, 48 x 240 cells. Dashed: the shock-fitted bow shock. HLLC leaves streaks behind the shock, HLLE does not.*

**Status:** active research, stage 1 of the programme in the proposal: the measurement method, straight shocks and bow shocks. See the [roadmap](#roadmap) for what is done and what is open, and [Known limitations](#known-limitations) before using a number. The pilot was [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry), release `v1.0-pilot`.

## Main findings

1. **Most of the scatter in measured curvature was the measurement.** Locating the shock by conserved mass instead of by its density profile cuts the scatter on the exact flow from 0.016 (midpoint) or 0.009 (error-function fit) to 0.0001.
2. **The captured bow shock really is too flat at the nose.** On 48 x 240 cells its curvature is 4% low with HLLE. The bow-shock repository saw such a deficit and could not explain it; the measurement is now ruled out.
3. **Higher order does not cure it.** Averaged over eight grid positions the deficit is 3.9% with MUSCL and 4.4% with TENO. On the coarse grid TENO is worse, 9.0% against 5.0%.
4. **The flux matters more than the order.** Within 45° of the nose on 48 x 240 cells, the curvature error with HLLC is 1.7 to 3 times that with HLLE, for both reconstructions and both locators. Its stand-off error is 3 to 6 times larger.
5. **Grid alignment matters most of all.** For a straight shock and HLLE, a grid parallel to it removes at least 96% of the false curvature. Going from MUSCL to TENO on square cells removes between none and 43%. TENO with HLLC is the exception: on the finest grid alignment removes only half.
6. **The ripple of an oblique shock has a fixed length:** exactly two grid-line crossings, for both reconstructions and both grids tested.
7. **TENO is fragile here.** It never reached a steady state, and with HLLC it failed at Mach 10 and 20.

## Contents
- [Roadmap](#roadmap)
- [The question](#the-question)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [The solver](#the-solver)
- [Measuring a captured shock](#measuring-a-captured-shock)
- [Oblique shock on a ramp](#oblique-shock-on-a-ramp)
- [Bow shock of a cylinder](#bow-shock-of-a-cylinder)
- [Verification](#verification)
- [Reproducing the results](#reproducing-the-results)
- [Known limitations](#known-limitations)
- [Lessons and dead ends](#lessons-and-dead-ends)
- [Next steps](#next-steps)
- [Citation and licence](#citation-and-licence)

## Roadmap

The test cases of the proposal, in its order:

| Test | Purpose | Status |
|---|---|---|
| T1 shock tubes | Riemann solvers and reconstruction | Sod done; Lax and 123 open |
| T2 isentropic vortex | order of accuracy | done |
| T3 rotated shock tube | grid orientation and a plane shock | open |
| T4 two-dimensional Riemann problems | contacts, slip lines, interactions | open |
| T5 oblique shock on a ramp | straight-shock geometry, staircase | one Mach number and one angle done; Mach 2 to 10 open |
| T6 cylinder, Mach 4 to 20 | bow-shock geometry, carbuncle | Mach 4, 6, 10 and 20 done, mostly on two grids; Mach 8 and 15 and the finest grid open |
| T7 double Mach reflection | triple point, Mach stem | open |
| T8 shock-vortex interaction | curvature made by a vortex | open |
| T9 viscous cylinder | extension | open |

Across the cases, still open: the curvature-based carbuncle index, the check of curved-shock theory, and the comparison of Riemannian field descriptors with ordinary sensors.

## The question

A shock in steady plane flow is a curve. With arc length *s*, tangent angle *φ* and points *x(s)*, *y(s)*, its curvature is

```math
\kappa = \frac{d\varphi}{ds} = \frac{x'y'' - y'x''}{(x'^2 + y'^2)^{3/2}}
```

Two cases have a known answer:

| Case | Exact shape | What it tests |
|---|---|---|
| oblique shock on a ramp | a straight line, κ = 0 | every bit of curvature is an error |
| bow shock of a cylinder | shock-fitted solution, κ₀R = 0.4429 at Mach 6 | size and distribution of a real curvature |

Curvature needs two derivatives, so it magnifies every small error in position. Before blaming a scheme, the error of the measurement has to be known. That comes first here.

## Quick start

Needs a C++ compiler with OpenMP and Python 3 with the packages in `requirements.txt`. The figures use LaTeX for their labels (on Debian or Ubuntu with `cm-super` and `dvipng`).

```bash
git clone https://github.com/pardhuvarmax/differential-geometric-shock-analysis
cd differential-geometric-shock-analysis
pip install -r requirements.txt
make            # build bin/dgsa
make test       # exact relations, locators, stored data, solver (seconds)
make check      # rerun five cases and compare them byte for byte with the stored fields
make figures    # regenerate the figures and tables from the stored data (minutes)
```

One case by hand, a Mach 6 cylinder with TENO and HLLC:

```bash
OMP_NUM_THREADS=4 bin/dgsa case=cyl M=6 rec=4 flux=0 n=48 out=my_run
# rec: 0 first order, 1 MUSCL, 2 WENO5-JS, 3 WENO5-Z, 4 TENO5     flux: 0 HLLC, 1 HLLE
```

All options are listed at the top of `src/dgsa.cpp`.

## Repository layout

| Path | Contents |
|---|---|
| `src/dgsa.cpp` | The solver, one file. |
| `cases/cases.txt` | All 134 runs, one line each. |
| `scripts/run_cases.py` | Runs a case, a group or everything, and can compare with the stored fields. |
| `python/shock.py` | The geometry: three shock locators, smoothing, curvature. |
| `python/shockfit.py` | Shock-fitted solver for the cylinder, from the bow-shock repository. |
| `python/reference.py` | Exact oblique-shock relations and the stored shock-fitted flows. |
| `python/locators.py` | Test of the locators on the exact flow. |
| `python/wedge.py`, `cylinder.py` | Analysis and figures of each case. |
| `python/verification.py` | Shock tube and isentropic vortex. |
| `python/fields.py`, `style.py` | Reader for solver output, plot style. |
| `data/fields/` | Final field of every run, and density snapshots of the unsteady ones, xz-compressed. |
| `data/reference/` | Shock-fitted flows at Mach 4, 6, 10 and 20; curvature for 15 Mach numbers. |
| `data/logs/`, `data/tables/` | Summary and residual history of every run; printed output of the scripts. |
| `figures/` | PNG figures, with PDF versions in `figures/pdf/`. |
| `proposal/` | The research proposal (PDF). |
| `docs/` | `data_format.md`: names, units, formats. `reproducibility.md`: what was rerun and how it compared. |
| `tests/` | Automated checks. |

## The solver

| Item | Choice |
|---|---|
| Equations | two-dimensional compressible Euler, γ = 1.4, body-fitted structured grids |
| Reconstruction | first order; MUSCL in primitive variables with minmod, van Leer or van Albada; WENO5-JS, WENO5-Z and TENO5 in local characteristic variables |
| Flux | HLLC or HLLE, one flux per face |
| Time | third-order strong-stability-preserving Runge-Kutta, Courant number 0.5, local time steps for the steady cases |
| Robustness | a face falls back to first order if a reconstructed density or pressure is not positive; every fallback is counted |
| Cylinder | front half only, 90°, symmetric about the axis, with supersonic outflow. The wake, which kept several pilot runs from converging, is left out |

Reconstruction and HLLC come from [shock-interactions](https://github.com/pardhuvarmax/shock-interactions). The cylinder grid is that of the [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry) repository, so 48 x 240 cells here match its 96 x 240.

## Measuring a captured shock

Three ways to locate the shock on a grid ray:

| Locator | Idea |
|---|---|
| midpoint | where the density is half-way between its two sides |
| error function | fit an error function to the density; the pilot's choice |
| **equal area** | the sharp shock that holds the same mass as the captured one |

The equal-area position uses what a finite-volume scheme really stores, which is averages. With ρ₁ ahead of the shock and a polynomial ρ₂(r) fitted to the cells behind it, the position *r*ₛ solves

```math
\int_{r_a}^{r_s} \rho_2\, r\, dr + \int_{r_s}^{r_b} \rho_1\, r\, dr = \sum_j \rho_j \int_{\mathrm{cell}\ j} r\, dr
```

The points are then smoothed by a spline with smoothing length ℓ and differentiated. The default is ℓ = 0.4 R.

**Test without a flow solver.** The shock-fitted flow is averaged over the grid cells, with the grid shifted by eighths of a cell. Curvature at the nose, Mach 6, 48 x 240 cells, exact value 0.4429:

| Locator | sharp jump, ℓ = 0.4 R | sharp jump, ℓ = 0.2 R | jump over two cells, ℓ = 0.4 R |
|---|---|---|---|
| midpoint | 0.4414 ± 0.0156 | 0.4390 ± 0.0688 | 0.4422 ± 0.0049 |
| error function | 0.4401 ± 0.0094 | 0.4369 ± 0.0470 | 0.4421 ± 0.0001 |
| **equal area** | **0.4417 ± 0.0001** | **0.4397 ± 0.0003** | **0.4427 ± 0.0000** |

![Measured curvature against the shift of the grid.](figures/locators.png)
*Curvature measured on the exact flow. Dashed: the true value. Only the equal-area position does not care where the shock falls in its cell.*

The same holds at Mach 4, 10 and 20 and on the coarser grid ([table](data/tables/locators.txt)).

**In captured flows the gain is smaller.** Over eight grid positions the scatter falls from 0.016 to 0.005 with MUSCL and HLLE, so what is left belongs to the scheme. Behind HLLC's noisy shocks the fit has to extrapolate through oscillations, and there the equal-area curve is *rougher* than the midpoint one. Statements about HLLC below hold for both locators.

## Oblique shock on a ramp

Mach 6, 20° ramp. The exact shock stands at 28.255°, which is 8.255° to the ramp. The runs use square cells that the shock crosses at that small angle, or rays from the leading edge, one of them parallel to the shock. The false curvature is the standard deviation of the curvature along the shock, in units of 1/ramp length.

| Grid | Scheme | 100 cells | 200 cells | 400 cells |
|---|---|---|---|---|
| square | MUSCL, HLLE | 0.143 | 0.082 | 0.025 |
| | MUSCL, HLLC | 0.124 | 0.066 | 0.019 |
| | TENO5, HLLE | 0.096 | 0.067 | 0.026 |
| | TENO5, HLLC | 0.072 | 0.038 | 0.014 |
| parallel | MUSCL, HLLE | 0.0003 | 0.0007 | 0.0002 |
| | MUSCL, HLLC | 0.0003 | 0.0011 | 0.0003 |
| | TENO5, HLLE | 0.0036 | 0.0011 | 0.0011 |
| | TENO5, HLLC | 0.0053 | 0.0060 | 0.0077 |

![Ripple of the captured oblique shock.](figures/wedge_ripple.png)
*Departure of the captured shock from a straight line on 200 cells. Left: square cells. Right: grid parallel to the shock.*

- **The shock is in the right place.** On 200 and 400 square cells the angle is right to 0.01°, and the front lies less than a tenth of a cell ahead of the exact line.
- **The staircase is real but tiny:** about 0.01 cells. Two derivatives turn it into visible curvature.
- **It repeats every two grid-line crossings** (2.00 on 200 cells, 1.99 on 400). The reason is not known. One crossing was expected.
- **Alignment beats order**, except for TENO with HLLC, whose error on the parallel grid does not fall with refinement. For this weak, attached shock HLLC does slightly better than HLLE. That reverses for the bow shock.

![False curvature against the number of cells.](figures/wedge_curvature.png)
*False curvature, HLLE.*

## Bow shock of a cylinder

All errors are against the shock-fitted flow: stand-off 0.4466 R, nose curvature 0.4429 / R at Mach 6.

### Averaged over eight grid positions

The result depends on where the shock falls in its cell, so one run is not enough. Mean and standard deviation over shifts of 0 to 7/8 of a cell. "Front" is the rms relative error of the curvature within 45° of the nose, from the equal-area / midpoint locator.

| Cells | Scheme | nose curvature | error | stand-off error | front |
|---|---|---|---|---|---|
| 24 x 120 | MUSCL, HLLE | 0.4205 ± 0.0111 | -5.0% | +0.4% | 9 / 11% |
| | MUSCL, HLLC | 0.3902 ± 0.0267 | -11.9% | +1.3% | 22 / 14% |
| | TENO5, HLLE | 0.4031 ± 0.0145 | -9.0% | +0.4% | 14 / 11% |
| | TENO5, HLLC | 0.4212 ± 0.0277 | -4.9% | +2.1% | 26 / 17% |
| 48 x 240 | MUSCL, HLLE | 0.4254 ± 0.0050 | -3.9% | +0.2% | 6 / 6% |
| | MUSCL, HLLC | 0.4206 ± 0.0070 | -5.0% | +0.7% | 15 / 12% |
| | TENO5, HLLE | 0.4233 ± 0.0079 | -4.4% | +0.3% | 7 / 7% |
| | TENO5, HLLC | 0.4301 ± 0.0149 | -2.9% | +1.2% | 21 / 12% |

![Nose curvature against the shift of the grid.](figures/offsets.png)
*Nose curvature for eight positions of the same grid. Dashed: shock-fitted.*

- **With HLLE the deficit is systematic.** All eight positions lie below the exact value, for both reconstructions. The measurement itself is off by 0.3% at most on this grid.
- **With TENO and HLLC the small mean error is luck.** The scatter is three times that of MUSCL with HLLE and the shape away from the nose is among the worst.
- **Stand-off hides all this.** Its mean error is at most 1.2% for every scheme on 48 x 240 cells, including those whose curvature in front is off by 12 to 21%.

![Curvature along the shock.](figures/curvature.png)
*Curvature along the bow shock, 48 x 240 cells, equal-area locator.*

![Normal displacement of the captured shock.](figures/displacement.png)
*Distance from the shock-fitted front in radial cells of the nose.*

### Finer grid

One grid position only, so the nose values carry the scatter shown above:

| 96 x 480 cells | nose curvature error | stand-off error | front (equal area) |
|---|---|---|---|
| MUSCL, HLLE | -2.1% | +0.10% | 2.5% |
| MUSCL, HLLC | -3.9% | +0.45% | 15.0% |
| TENO5, HLLE | -1.7% | +0.18% | 2.1% |
| TENO5, HLLC | -1.5% | +0.79% | 16.4% |

With HLLE the front error falls by more than half from 48 to 96 cells. With HLLC it hardly moves.

### Mach number

![Nose curvature against Mach number.](figures/mach.png)
*Nose curvature, one grid position, 48 x 240 cells.*

| M | shock-fitted | Billig | MUSCL, HLLE | TENO5, HLLE | MUSCL, HLLC | TENO5, HLLC |
|---|---|---|---|---|---|---|
| 4 | 0.3877 | 0.3276 | 0.3746 | 0.3695 | 0.3628 | 0.3531 |
| 6 | 0.4429 | 0.4212 | 0.4303 | 0.4321 | 0.4125 | 0.4061 |
| 10 | 0.4740 | 0.5103 | 0.4625 | 0.4723 | 0.4417 | failed |
| 20 | 0.4878 | 0.5920 | 0.4802 | 0.4877 | 0.4723 | failed |

The captured shocks follow the shock-fitted curve, not Billig's correlation, which is 16% low at Mach 4 and 21% high at Mach 20.

### Limiter and first order

Changing the MUSCL limiter moves the nose curvature by 2.5% with HLLE, less than changing the grid position does. First order puts the shock 3.8% too far out on 48 x 240 cells, yet its nose curvature is only 0.8% low there: position and shape are separate properties.

## Verification

| Test | Result |
|---|---|
| Sod's shock tube, L1 density error, 200 to 400 cells | order 0.85 to 0.95, as expected with a shock |
| Isentropic vortex, 20 to 80 cells | order 2.3 (MUSCL), 2.8 (WENO5-Z), 3.1 (TENO5) on the finest pair; one flux per face limits it to 2 in the end |
| Vortex errors of WENO5-Z and TENO5 | equal to those of the shock-interactions solver |
| Ramp pressure | within 0.5% of the exact value |
| Stand-off at Mach 6, MUSCL with HLLE | 0.4475, against 0.4474 from the separate C solver of the bow-shock repository |
| Shock-fitted reference | agrees with a second, independent spectral solver to 3 x 10⁻⁴ at Mach 4 and 6 |
| Curvature of an exact circle; equal-area position of an exact jump | recovered to 10⁻³ and to rounding |

## Reproducing the results

```bash
python3 scripts/run_cases.py --list
python3 scripts/run_cases.py --group wedge --jobs 2 --check
python3 scripts/run_cases.py --all --jobs 2 --check        # everything, about four core-hours
python3 python/cylinder.py                                 # figures and table of one case
```

| Group | Runs | Purpose |
|---|---|---|
| `sod`, `vortex` | 18 | verification |
| `wedge` | 24 | straight shock, two grids, three resolutions |
| `cyl` | 16 | four reconstructions, two fluxes, two grids |
| `limiter` | 4 | MUSCL with minmod and van Leer |
| `offset`, `offset24` | 56 | seven shifts of the grid at two resolutions |
| `mach` | 12 | Mach 4, 10 and 20 |
| `fine` | 4 | 96 x 480 cells |

- New output goes to `data/rerun/`. Stored fields are never overwritten.
- Identical bytes need the flags of the `Makefile` and a similar compiler and processor.
- Two runs are expected to fail, `cyl_teno_hllc_48_M10` and `cyl_teno_hllc_48_M20`. They have logs but no fields.
- Details are in [docs/reproducibility.md](docs/reproducibility.md).

## Known limitations

- **One code.** The bow-shock repository has an OpenFOAM cross-check. This one has only the stand-off comparison above.
- **Runs that are not steady.** All TENO and WENO-Z cylinder runs, and nearly all HLLC ones, stall at a finite residual. With HLLE, MUSCL stalled for some grid positions (one of eight on 48 x 240 cells, three of eight on 24 x 120), with the van Leer limiter, and on the finest grid. Their values are averages over ten snapshots, taken in steps of local time, not in physical time.
- **The grid average was done on two grids.** The finest grid has one position, so no order of convergence is claimed for the curvature.
- **The mirrored wall is a simple one.** It treats the curved wall to second order at best. This is the same for every scheme and could hide an advantage of TENO near the body.
- **The equal-area locator needs clean cells behind the shock**, nine of them. It is the better choice for smooth post-shock flow and the worse one behind strong oscillations.
- **Smoothing.** Nose values use ℓ = 0.4 R. At 0.2 R the scatter is three to ten times larger.
- **Inviscid, two-dimensional, γ = 1.4, one cylinder, one ramp angle.**

## Lessons and dead ends

1. **Test the ruler first.** The pilot's scatter of 0.02 looked like a property of captured shocks. It was a property of the locator.
2. **One grid position misleads.** At zero shift TENO with HLLE looks slightly better than MUSCL. Over eight positions it is slightly worse.
3. **The better locator is not better everywhere.** Behind HLLC it turns oscillations into ripple, which is why both are reported.
4. **The last cells at an outflow are not part of the shock.** They produced a spike several times the ripple in the first ramp plots and are now left out.
5. **Removing the wake did not make HLLC converge.** The wake was not the cause.

## Next steps

1. Find the cause of the nose deficit: run first-order, HLLE and exact Riemann fluxes on a grid whose lines follow the shock-fitted front.
2. Explain the two-crossing wavelength of the staircase, with other ramp angles.
3. A curvature-based carbuncle index, and the check of curved-shock theory: does the measured curvature predict the vorticity behind the shock?
4. Hybrid fluxes, HLLC away from shocks and HLLE at them, and a cross-check with a second code.
5. Double Mach reflection and shock-vortex interaction, where the shock has corners or moves.

The full plan is in the [proposal](proposal/Differential_Geometric_Shock_Analysis_Research_Proposal.pdf). It was written before these runs and uses Billig's correlation as a rough reference; the shock-fitted flow has since replaced it.

## Citation and licence

See [`CITATION.cff`](CITATION.cff); GitHub shows it under "Cite this repository". The code and data are under the [MIT licence](LICENSE).

Related repositories: [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry), the pilot of this work; [shock-interactions](https://github.com/pardhuvarmax/shock-interactions), when reconstruction order pays at equal cost; and [knudsen-kantrowitz](https://github.com/pardhuvarmax/knudsen-kantrowitz), inlet starting in rarefied flow.

Main sources:

- F. S. Billig, *Shock-wave shapes around spherical- and cylindrical-nosed bodies*, J. Spacecraft Rockets 4, 1967.
- K. Kitamura, P. Roe and F. Ismail, *Evaluation of Euler fluxes for hypersonic flow computations*, AIAA J. 47, 2009. The grid-shift protocol.
- E. F. Toro, M. Spruce and W. Speares, *Restoration of the contact surface in the HLL-Riemann solver*, Shock Waves 4, 1994. HLLC.
- B. Einfeldt, *On Godunov-type methods for gas dynamics*, SIAM J. Numer. Anal. 25, 1988. HLLE.
- L. Fu, X. Y. Hu and N. A. Adams, *A family of high-order targeted ENO schemes for compressible-fluid simulations*, J. Comput. Phys. 305, 2016. TENO.

The full reference list is in the proposal.
