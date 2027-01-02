# Differential-Geometric Shock Analysis
> Which part of a shock-capturing scheme bends the shock?

Computed shocks are judged by where they stand, seldom by their shape. Yet the curvature of a bow shock sets the vorticity and the entropy layer behind it. If a captured shock has the wrong curvature, which part of the method is to blame: the reconstruction, the flux, the grid, or the way the curvature was measured?

This repository holds a two-dimensional finite-volume solver in which **reconstruction and flux change independently**, a way to turn a captured shock into a curve and measure it, runs against exact and shock-fitted shapes, and a 72-page research proposal.

![Density behind the bow shock for three schemes.](figures/fields.png)
*Mach 6 cylinder, 48 x 240 cells. Dashed: the shock-fitted bow shock. HLLC leaves streaks behind the shock, HLLE does not.*

**Status:** active research, stage 1 of the programme in the proposal: the measurement method, straight shocks and bow shocks. See the [roadmap](#roadmap) for what is done and what is open, and [Known limitations](#known-limitations) before using a number. The pilot was [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry), release `v1.0-pilot`.

## Main findings

1. **A captured bow shock is bent by the grid.** Where the shock crosses the grid lines at an angle it is pushed outward, 15 times further at 55° than at the nose. That makes the computed shock 2 to 7% too flat at the nose, at every Mach number from 4 to 20.
2. **A grid that follows the shock removes most of it.** That alignment reduces the error of the *flow* is [known](#relation-to-earlier-work); here it is the shape of the shock. With the same cells and schemes, the curvature error within 45° of the nose falls from 5 to 10% to between 0.1 and 1%. The shock does not simply copy the grid: on grids made for the wrong front it still goes to nearly the right place.
3. **Higher order pays only after that.** On the polar grid TENO is no better than MUSCL. On a grid that follows the shock it cuts the nose error from about 1% to 0.1 to 0.2% at Mach 4, 6 and 10. At Mach 20 it has no clear advantage.
4. **The flux comes next.** On the polar grid at Mach 6, the curvature error near the nose with HLLC is 1.7 to 3 times that with HLLE, for both reconstructions and both locators. Its stand-off error is 3 to 6 times larger.
5. **HLLC wrinkles a shock that lies along the grid, and a small turn stops it.** A plane Mach 6 shock with 0.1% noise ahead of it grows ripples of 0.2 to 2.8 cells. Turned by 8° it keeps its ripple below 0.05 cells. HLLE never wrinkles. So a grid that follows the shock calls for a flux like HLLE: with HLLC the nose curvature becomes erratic.
6. **Most of the scatter in measured curvature was the measurement.** Locating the shock by conserved mass instead of by its density profile cuts the scatter on the exact flow from 0.016 (midpoint) or 0.009 (error-function fit) to 0.0001.
7. **The ripple of an oblique shock has a fixed length:** two grid-line crossings, for both reconstructions and both grids tested.
8. **TENO needs care here.** It never reached a steady state for the ramp or the cylinder, and without a positivity repair it breaks down near vacuum and, with HLLC, at Mach 10 and 20.

## Contents
- [Roadmap](#roadmap)
- [The question](#the-question)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [The solver](#the-solver)
- [Measuring a captured shock](#measuring-a-captured-shock)
- [Plane shock at an angle to the grid](#plane-shock-at-an-angle-to-the-grid)
- [Oblique shock on a ramp](#oblique-shock-on-a-ramp)
- [Bow shock of a cylinder](#bow-shock-of-a-cylinder)
- [Why the shock is too flat: the grid](#why-the-shock-is-too-flat-the-grid)
- [Relation to earlier work](#relation-to-earlier-work)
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
| T1 shock tubes | Riemann solvers and reconstruction | done: Sod, Lax and the 123 problem |
| T2 isentropic vortex | order of accuracy | done, to 160 x 160 cells |
| T3 rotated shock tube | grid orientation and a plane shock | done: Sod and a Mach 6 shock at five angles, and the growth of small disturbances |
| T4 two-dimensional Riemann problems | contacts, slip lines, interactions | open |
| T5 oblique shock on a ramp | straight-shock geometry, staircase | one Mach number and one angle done; Mach 2 to 10 open |
| T6 cylinder, Mach 4 to 20 | bow-shock geometry, carbuncle | Mach 4, 6, 10 and 20 done on polar and shock-following grids; Mach 8 and 15 and refinement of the following grid open |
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

The analysis also exists in Julia, see [julia/README.md](julia/README.md).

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
| `cases/cases.txt` | All 493 runs, one line each. |
| `scripts/run_cases.py` | Runs a case, a group or everything, and can compare with the stored fields. |
| `python/shock.py` | The geometry: three shock locators, smoothing, curvature. |
| `python/shockfit.py` | Shock-fitted solver for the cylinder, from the bow-shock repository. |
| `python/reference.py` | Exact oblique-shock relations and the stored shock-fitted flows. |
| `python/locators.py` | Test of the locators on the exact flow. |
| `python/rotated.py`, `wedge.py`, `cylinder.py`, `alignment.py` | Analysis and figures of each case. |
| `python/riemann.py` | Exact Riemann solver. |
| `python/verification.py` | Riemann problems and isentropic vortex. |
| `python/fields.py`, `style.py` | Reader for solver output, plot style. |
| `data/fields/` | Final field of every run, and density snapshots of the unsteady ones, xz-compressed. |
| `data/reference/` | Shock-fitted flows at Mach 4, 6, 10 and 20; curvature for 15 Mach numbers. |
| `data/logs/`, `data/tables/` | Summary and residual history of every run; printed output of the scripts. |
| `figures/` | PNG figures, with PDF versions in `figures/pdf/`. |
| `proposal/` | The research proposal (PDF). |
| `docs/` | `data_format.md`: names, units, formats. `reproducibility.md`: what was rerun and how it compared. |
| `tests/` | Automated checks. |
| `julia/` | The whole analysis again in Julia, file by file, with its own tables, figures and checks ([README](julia/README.md)). |

## The solver

| Item | Choice |
|---|---|
| Equations | two-dimensional compressible Euler, γ = 1.4, body-fitted structured grids |
| Reconstruction | first order; MUSCL in primitive variables with minmod, van Leer or van Albada; WENO5-JS, WENO5-Z and TENO5 in local characteristic variables |
| Flux | HLLC or HLLE, one flux per face |
| Time | third-order strong-stability-preserving Runge-Kutta, Courant number 0.5, local time steps for the steady cases |
| Robustness | a face falls back to first order if a reconstructed density or pressure is not positive; every fallback is counted. A cell that a step would still leave with a negative density or pressure gets first-order HLLE fluxes instead; such repairs are counted too |
| Cylinder | front half only, 90°, symmetric about the axis, with supersonic outflow. The grid is polar, or its lines follow a given front. The wake, which kept several pilot runs from converging, is left out |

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

## Plane shock at an angle to the grid

A Mach 6 shock runs into gas at rest on square cells. The front is turned by 0, 8.1, 18.4, 26.6 or 45° against the grid lines. The flow repeats itself along the front, so the domain needs no walls and no inflow there, and the front should stay a straight line in a known place.

### Undisturbed gas

Lead over the exact position / ripple along the front, both in cells, at 100 cells per unit length with HLLC:

| Angle | first order | MUSCL | WENO5-Z | TENO5 |
|---|---|---|---|---|
| 0° | 1.77 / 0 | 0.62 / 0 | 0.40 / 0 | 0.36 / 0 |
| 8.1° | 1.71 / 0.040 | 0.61 / 0.004 | 0.38 / 0.007 | 0.34 / 0.009 |
| 18.4° | 1.55 / 0.034 | 0.55 / 0.004 | 0.35 / 0.007 | 0.31 / 0.007 |
| 26.6° | 1.40 / 0.027 | 0.50 / 0.004 | 0.32 / 0.005 | 0.27 / 0.006 |
| 45° | 1.27 / 0 | 0.41 / 0 | 0.26 / 0 | 0.22 / 0 |

![Lead and ripple against the angle.](figures/rotated.png)
*Lead (left) and ripple (right) against the angle between shock and grid, HLLC.*

- **The speed is right at every angle.** The lead is made in the first steps, while the sharp start spreads over the grid. In cells it stays about the same on all three grids, so it vanishes with the cell size.
- **Here order does help.** TENO leads by 0.5 to 0.6 times as much as MUSCL.
- **The ripple is a hundredth of a cell or less** for every scheme above first order, on 100 cells and finer. HLLC and HLLE agree closely.
- **Sod's problem gives the same answer.** Its error per unit length of the front is *smaller* on a turned grid, by 18% (MUSCL) and 22% (TENO) at 45° on 200 cells ([table](data/tables/rotated.txt)).

### Disturbed gas: when the shock wrinkles

The gas ahead now carries random density disturbances of 0.1%, and the shock crosses 850 cells of it. This is the setting of odd-even decoupling, the plane-shock relative of the carbuncle.

![Growth of the ripple.](figures/oddeven.png)
*Ripple of the front against the distance travelled. Left: shock along the grid lines. Right: turned by 8.1°.*

| Largest ripple, cells | first order | MUSCL | WENO5-Z | TENO5 |
|---|---|---|---|---|
| 0°, HLLC | **2.8** | **0.19** | **0.25** | **0.34** |
| 0°, HLLE | 0.0001 | 0.0002 | 0.0002 | 0.002 |
| 8.1°, HLLC | 0.05 | 0.004 | 0.01 | 0.01 |
| 45°, HLLC | 0.0003 | 0.0004 | 0.002 | 0.01 |

![Density behind the shock after 850 cells.](figures/oddeven_fields.png)
*Density after 850 cells, shock along the grid. HLLC leaves alternating rows with TENO and bends the whole front at first order. HLLE keeps the shock flat.*

- **Only the combination is unstable:** HLLC *and* a shock along the grid lines. Changing either one removes the growth.
- **Noise is only the trigger.** With disturbances of 0.001%, or none but rounding errors, the ripple still appears, only later. MUSCL reaches the same height in both cases, TENO with the weak disturbances; first order was still growing at the end of the run.
- **The wrinkled shock also runs ahead,** by 15 cells at first order and 6 with TENO, against 0.3 to 1.7 for the flat ones.
- **Ripple is a usable measure of the instability.** It separates the two fluxes by a factor of 100 or more and grows over four decades. That is a first step to the carbuncle index of the proposal.
- **This does not contradict the ramp,** where a parallel grid is best. That shock is attached and weak in its normal direction (normal Mach number 2.8), and for TENO with HLLC the advantage was already fading.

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

- **With HLLE the deficit is systematic.** All eight positions lie below the exact value, for both reconstructions. The measurement itself is off by 0.3% at most on this grid. The cause is [the grid](#why-the-shock-is-too-flat-the-grid).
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
| 10 | 0.4740 | 0.5103 | 0.4625 | 0.4723 | 0.4417 | 0.5574 |
| 20 | 0.4878 | 0.5920 | 0.4802 | 0.4877 | 0.4723 | 0.4529 |

With HLLE the captured shocks follow the shock-fitted curve, not Billig's correlation, which is 16% low at Mach 4 and 21% high at Mach 20. TENO with HLLC is 18% off at Mach 10, and both its high-Mach runs needed the positivity repair, in three cell updates each.

### Limiter and first order

Changing the MUSCL limiter moves the nose curvature by 2.5% with HLLE, less than changing the grid position does. First order puts the shock 3.8% too far out on 48 x 240 cells, yet its nose curvature is only 0.8% low there: position and shape are separate properties.

## Why the shock is too flat: the grid

The captured shock stands slightly outside the exact one, and the distance grows along the front: 0.0009 R near the nose, 0.014 R at 55° (Mach 6, MUSCL, HLLE). This smooth drift alone would flatten the nose by about 2%, half of what is seen. The bow shock leaves the circular grid lines at a growing angle, so the suspect is that angle. Each test below changes one thing and keeps the rest.

![The two grids.](figures/alignment_grids.png)
*Density with TENO5 and HLLE at Mach 6, 48 x 240 cells, and every second or sixth grid line. Left: polar grid. Right: the same number of cells, with lines that follow the shock.*

Errors in percent, mean over four positions of the grid. "Front" is the rms curvature error within 45° of the nose:

| Mach 6 grid | Scheme | nose | front |
|---|---|---|---|
| polar, 48 x 240 | MUSCL, HLLE | -3.9 ± 1.0 | 5.4 |
| | TENO5, HLLE | -4.3 ± 2.2 | 7.7 |
| | MUSCL, HLLC | -5.6 ± 2.1 | 13.9 |
| **follows the shock, 48 x 240** | MUSCL, HLLE | **-1.1 ± 0.6** | **0.4** |
| | TENO5, HLLE | **-0.2 ± 0.1** | **0.2** |
| | MUSCL, HLLC | +1.6 ± 3.3 | 0.6 |
| polar, twice the cells around the arc | MUSCL, HLLE | -1.2 ± 1.1 | 4.5 |
| polar, twice the cells along the radius | MUSCL, HLLE | -3.8 ± 0.9 | 9.0 |

- **Following the shock works better than doubling the cells.** Twice the cells around the arc repair the nose as well, but not the rest of the front. Cells added along the radius do not help at all: the error is set by how far the shock climbs between two neighbouring rays.
- **HLLC gains along the front but not at the nose,** where the scatter grows. A shock along the grid lines is the case in which HLLC [wrinkles](#disturbed-gas-when-the-shock-wrinkles).

![Displacement and curvature error.](figures/alignment.png)
*Left: outward displacement of the captured front at Mach 6. Right: curvature error for both grids at four Mach numbers, HLLE.*

| Mach | MUSCL, polar: nose / front | MUSCL, following | TENO5, polar | TENO5, following |
|---|---|---|---|---|
| 4 | -5.1 / 6.0 | -0.9 / 0.3 | -7.1 / 7.1 | -0.1 / 0.1 |
| 6 | -3.9 / 5.4 | -1.1 / 0.4 | -4.3 / 7.7 | -0.2 / 0.2 |
| 10 | -2.9 / 5.8 | -1.0 / 0.4 | -2.3 / 9.9 | -0.2 / 0.2 |
| 20 | -2.7 / 5.6 | -1.3 / 0.4 | -2.8 / 8.8 | +0.4 / 1.0 |

At Mach 20 the nose value of TENO on the following grid scatters by 1.3%, so its advantage is lost there.

**Does the shock just copy the grid?** The grid above was made from the exact front, so this has to be excluded. Grids made for the fronts of Mach 4 and Mach 10 have a nose that is 12% too flat and 7% too curved for Mach 6:

| Mach 6 flow, HLLE | MUSCL: nose / front | TENO5: nose / front |
|---|---|---|
| grid of the Mach 4 front, 12% too flat | -1.5 / 1.9 | -0.4 / 1.9 |
| grid of the Mach 10 front, 7% too curved | -0.9 / 0.5 | -0.8 / 0.8 |
| grid of the front found in a first polar run | -0.9 / 3.3 | -0.2 / 2.7 |

The shock goes to nearly the right shape on both wrong grids, so it does not copy them. The last row needs no reference solution. It repairs the nose; away from it the grid inherits the ripple of the first run, and the front error falls only to about 3%.

Both locators give the same picture ([table](data/tables/alignment.txt)). What remains with MUSCL, about 1% at the nose, is unexplained.

## Relation to earlier work

This is a first search, not a complete review.

**The two closest studies** use the same problem as here, a cylinder with a bow shock measured against a shock-fitted solution:

- **Carpenter and Casper (1997, 1999)** showed at Mach 2 to 3 that captured shocks in two dimensions are first-order accurate whatever the design order of the scheme, on uniform grids that the shock cuts across. High order came back when the shock was placed exactly on a cell interface. They argued that a grid aligned with the shock could recover it.
- **Yamaleev and Carpenter (2002)** built grids aligned with the exact bow shock at Mach 3, and compared them with a grid of circular arcs, which is the polar grid of this page. With a second-order scheme the pressure error on the finest circular grid was about ten times larger. They also note that in practice the position of the shock is not known in advance.

**So it is not new** that a grid aligned with the bow shock reduces the error, or that high order depends on alignment. Both studies measured errors of the flow: pressure, density and wall velocity. Neither measured the shape of the shock.

**What this repository adds to them,** as far as the search goes:

| | Yamaleev and Carpenter | here |
|---|---|---|
| Quantity | pressure on the wall, near the body and along the axis | position and curvature of the shock |
| Mach number | 3 | 4, 6, 10, 20 |
| Flux | Lax-Friedrichs | HLLC and HLLE |
| Schemes on both grids | second order | MUSCL and TENO5 |
| Grids | aligned with the exact shock, circular | the same, and grids made for a wrong front or for the front of a first run |

**Other known results used here**

- A shock position from conserved quantities. Harten used it for subcell resolution and Zaide and Roe for the position of a stationary shock. They also show its limit: different conserved variables give slightly different positions. What is done here is to use it, with a fitted flow behind the shock, to measure curvature.
- Grids aligned with the bow shock are standard advice for hypersonic flow, above all for surface heating. Shock fitting and shock tracking recover high order by aligning the mesh exactly.
- Fukushima (2026) extracts shock strength from captured shocks, without curvature or a study of alignment.

## Verification

| Test | Result |
|---|---|
| Riemann problems of Sod, Lax and 123, L1 density error, 100 to 800 cells | see below; all schemes converge to the exact solution |
| Isentropic vortex, 80 to 160 cells | order 2.4 (MUSCL), 2.0 (WENO5-Z), 2.1 (TENO5); one flux per face limits it to 2 |
| Vortex errors of WENO5-Z and TENO5 | within 0.5% of those of the shock-interactions solver |
| Ramp pressure | within 0.5% of the exact value |
| Stand-off at Mach 6, MUSCL with HLLE | 0.4475, against 0.4474 from the separate C solver of the bow-shock repository |
| Shock-fitted reference | agrees with a second, independent spectral solver to 3 x 10⁻⁴ at Mach 4 and 6 |
| Curvature of an exact circle; equal-area position of an exact jump | recovered to 10⁻³ and to rounding |

![Three Riemann problems.](figures/riemann.png)
*Density of the three Riemann problems on 100 cells, HLLC.*

L1 density error on 800 cells, and the mean order from 100 to 800 cells, with HLLC:

| | Sod | order | Lax | order | 123 | order |
|---|---|---|---|---|---|---|
| first order | 5.3e-3 | 0.66 | 1.6e-2 | 0.61 | 1.4e-2 | 0.53 |
| MUSCL | 1.0e-3 | 0.86 | 4.3e-3 | 0.81 | 1.6e-3 | 0.84 |
| WENO5-Z | 6.7e-4 | 0.96 | 2.4e-3 | 0.89 | 1.7e-3 | 0.82 |
| TENO5 | 6.2e-4 | 0.94 | 2.1e-3 | 0.90 | 1.3e-3 | 0.87 |

Orders below one are expected: a contact is smeared over ever more cells. HLLE is worse than HLLC by at most 15%. In the 123 problem two rarefactions leave a near vacuum (p = 0.0019). WENO5-Z and TENO5 survive it only with the positivity repair.

Isentropic vortex, L1 density error:

| Cells | first order | MUSCL | WENO5-Z | TENO5 |
|---|---|---|---|---|
| 20² | 2.60e-2 | 1.93e-2 | 5.30e-3 | 3.17e-3 |
| 40² | 2.41e-2 | 7.99e-3 | 4.31e-4 | 4.45e-4 |
| 80² | 2.02e-2 | 1.65e-3 | 6.42e-5 | 5.36e-5 |
| 160² | 1.52e-2 | 3.17e-4 | 1.66e-5 | 1.25e-5 |

At first order the vortex is mostly smeared away on all four grids, so that column has not begun to converge at its design order.

## Reproducing the results

```bash
python3 scripts/run_cases.py --list
python3 scripts/run_cases.py --group wedge --jobs 2 --check
python3 scripts/run_cases.py --all --jobs 2 --check        # everything, about eight core-hours
python3 python/cylinder.py                                 # figures and table of one case
```

The same in Julia: `make julia` for tables and figures, `make julia-test` for the checks. Its tables agree with Python's in every printed digit, apart from rounding noise and the error-function locator ([details](julia/README.md#agreement-with-python)).

| Group | Runs | Purpose |
|---|---|---|
| `riemann`, `sod`, `vortex` | 121 | verification (T1, T2) |
| `rotated`, `rotsod` | 140 | plane shock and Sod's problem at five angles (T3) |
| `oddeven` | 30 | growth of small disturbances (T3) |
| `wedge` | 24 | straight shock, two grids, three resolutions |
| `cyl` | 16 | four reconstructions, two fluxes, two grids |
| `align` | 44 | Mach 6 on grids that follow the right, a wrong or a self-made front; cells added in one direction |
| `alignmach` | 42 | polar and following grids at Mach 4, 10 and 20 |
| `limiter` | 4 | MUSCL with minmod and van Leer |
| `offset`, `offset24` | 56 | seven shifts of the grid at two resolutions |
| `mach` | 12 | Mach 4, 10 and 20 |
| `fine` | 4 | 96 x 480 cells |

- New output goes to `data/rerun/`. Stored fields are never overwritten.
- Identical bytes need the flags of the `Makefile` and a similar compiler and processor.
- Details are in [docs/reproducibility.md](docs/reproducibility.md).

## Known limitations

- **One code.** The bow-shock repository has an OpenFOAM cross-check. This one has only the stand-off comparison above.
- **Runs that are not steady.** All TENO and WENO-Z cylinder runs, and nearly all HLLC ones, stall at a finite residual. With HLLE, MUSCL stalled for some grid positions (one of eight on 48 x 240 cells, three of eight on 24 x 120), with the van Leer limiter, and on the finest grid. Their values are averages over ten snapshots, taken in steps of local time, not in physical time.
- **The grid that follows the shock was run at one resolution** and averaged over four positions, not eight. Nose values carry a scatter of up to 1 to 2% in the less regular cases.
- **The best following grids used the exact front.** The self-made front was tried once, without iteration.
- **The grid average was done on two grids.** The finest grid has one position, so no order of convergence is claimed for the curvature.
- **The mirrored wall is a simple one.** It treats the curved wall to second order at best. This is the same for every scheme and could hide an advantage of TENO near the body.
- **The equal-area locator needs clean cells behind the shock**, nine of them. It is the better choice for smooth post-shock flow and the worse one behind strong oscillations.
- **Smoothing.** Nose values use ℓ = 0.4 R. At 0.2 R the scatter is three to ten times larger.
- **The disturbance tests use one seed, one Mach number and one channel width** of 24 cells (28 at 8.1°). Ripples longer than that cannot form.
- **Inviscid, two-dimensional, γ = 1.4, one cylinder, one ramp angle.**

## Lessons and dead ends

1. **Test the ruler first.** The pilot's scatter of 0.02 looked like a property of captured shocks. It was a property of the locator.
2. **The first explanation was incomplete.** An earlier version of this page said that higher order does not cure the nose deficit. That was true of the polar grid only.
3. **One grid position misleads.** At zero shift TENO with HLLE looks slightly better than MUSCL. Over eight positions it is slightly worse.
4. **The better locator is not better everywhere.** Behind HLLC it turns oscillations into ripple, which is why both are reported.
5. **The last cells at an outflow are not part of the shock.** They produced a spike several times the ripple in the first ramp plots and are now left out.
6. **Removing the wake did not make HLLC converge.** The wake was not the cause.
7. **A solver can fail silently.** The first 123 runs with TENO ended in NaN and reported success. The solver now checks its final field, and the repair that fixed them also rescued the two failed cylinder runs.

## Next steps

1. Iterate the self-made front, with smoothing, until the grid and the shock agree. Aim: the accuracy of the exact front without knowing it, the practical problem that Yamaleev and Carpenter point out.
2. Refine the following grid, to see whether the curvature converges faster than first order there.
3. A second body shape, and a cross-check with a second code.
4. Explain the last 1% of MUSCL at the nose, the scatter of TENO at Mach 20, and the two-crossing wavelength on the ramp.
5. Extend the literature search before claiming novelty.
6. The rest of the proposal: T4, T7 and T8, the carbuncle index built on the ripple measure, and the check of curved-shock theory.

The full plan is in the [proposal](proposal/Differential_Geometric_Shock_Analysis_Research_Proposal.pdf). It was written before these runs and uses Billig's correlation as a rough reference; the shock-fitted flow has since replaced it.

## Citation and licence

See [`CITATION.cff`](CITATION.cff); GitHub shows it under "Cite this repository". The code and data are under the [MIT licence](LICENSE).

Related repositories: [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry), the pilot of this work; [shock-interactions](https://github.com/pardhuvarmax/shock-interactions), when reconstruction order pays at equal cost; and [knudsen-kantrowitz](https://github.com/pardhuvarmax/knudsen-kantrowitz), inlet starting in rarefied flow.

Main sources:

- F. S. Billig, *Shock-wave shapes around spherical- and cylindrical-nosed bodies*, J. Spacecraft Rockets 4, 1967.
- K. Kitamura, P. Roe and F. Ismail, *Evaluation of Euler fluxes for hypersonic flow computations*, AIAA J. 47, 2009. The grid-shift protocol.
- E. F. Toro, M. Spruce and W. Speares, *Restoration of the contact surface in the HLL-Riemann solver*, Shock Waves 4, 1994. HLLC.
- B. Einfeldt, *On Godunov-type methods for gas dynamics*, SIAM J. Numer. Anal. 25, 1988. HLLE.
- J. J. Quirk, *A contribution to the great Riemann solver debate*, Int. J. Numer. Methods Fluids 18, 1994. Odd-even decoupling.
- L. Fu, X. Y. Hu and N. A. Adams, *A family of high-order targeted ENO schemes for compressible-fluid simulations*, J. Comput. Phys. 305, 2016. TENO.

- M. H. Carpenter and J. Casper, *The accuracy of shock capturing in two spatial dimensions*, AIAA Paper 97-2107, 1997; AIAA J. 37(9), 1072-1079, 1999. The 1997 text is free in a [NASA report](https://ntrs.nasa.gov/citations/19970022172).
- N. K. Yamaleev and M. H. Carpenter, *On accuracy of adaptive grid methods for captured shocks*, J. Comput. Phys. 181, 280-316, 2002. Free as NASA/TM-2002-211415.
- A. Harten, *ENO schemes with subcell resolution*, ICASE Report 87-56, 1987.
- D. W. Zaide and P. L. Roe, *Shock capturing anomalies and the jump conditions in one dimension*, AIAA paper, 2011.
- G. Fukushima, *Extraction of shock properties from numerically smeared shocks in structured-grid finite-volume solutions*, Shock Waves 36, 2026.

The full reference list is in the proposal.
