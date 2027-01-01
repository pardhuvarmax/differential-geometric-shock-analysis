"""Plane shock moving at an angle to the grid (T3): the exact front is straight, so any shape is an error.

Part 1 turns a Mach 6 shock to five angles. Part 2 sends it through gas with weak random disturbances and watches
whether its ripple grows (odd-even decoupling). Part 3 turns Sod's problem and compares the whole profile."""

import numpy as np
import shock
from fields import *
from riemann import PROBLEMS, sample
from scipy.interpolate import make_smoothing_spline
from style import *

ANGLES = {"0": (0, 1), "8": (1, 7), "18": (1, 3), "27": (1, 2), "45": (1, 1)}
MS = 6.0
ELL = 0.1  # smoothing length, in units of the domain length 1


def fronts(name, x0, times):
    """normal displacement of the front from its exact place [time, row] and the row positions along it"""
    a, b = ANGLES[name.split("_")[1]]
    ca, sa = b / np.hypot(a, b), a / np.hypot(a, b)
    x, y, rho = densities(name)
    Y = 0.5 * (y[1:, 0] + y[:-1, 0])
    out = []
    for q, t in zip(rho, times):
        X = np.array([shock.locate_area(w, x[0], polar=False, deg=0) for w in q])
        out.append(X * ca + Y * sa - x0 * ca - MS * t)
    return np.array(out), Y / ca, 1 / np.diff(x[0])[0]


def curvature(d, s):
    """rms curvature of a front that repeats itself over the height of the domain"""
    H = (s[1] - s[0]) * len(s)
    S = np.concatenate([s + k * H for k in range(-2, 3)])
    f = make_smoothing_spline(S, np.tile(d, 5), lam=ELL**4 / 10)
    return np.sqrt(np.mean(f.derivative(2)(s) ** 2))


def rotated(name):
    d, s, n = fronts(name, 0.9, 0.1 * (0.5 + 0.05 * np.arange(1, 11)))
    return d.mean() * n, d.std(1).mean() * n, np.mean([curvature(v, s) for v in d])


def growth(name):
    """distance travelled, ripple and lead over the exact front, all in cells"""
    T = 8.5 / MS * np.arange(1, 21) / 20
    d, s, n = fronts(name, 0.5, T)
    return MS * T * n, d.std(1) * n, d.mean(1) * n


def sod_error(name):
    a, b = ANGLES[name.split("_")[1]]
    ca, sa = b / np.hypot(a, b), a / np.hypot(a, b)
    x, y, w = load(name)
    X, Y = np.meshgrid(0.5 * (x[0, 1:] + x[0, :-1]), 0.5 * (y[1:, 0] + y[:-1, 0]))
    L, R, t = PROBLEMS["sod"]
    e = sample(L, R, ((X - 1.2) * ca + Y * sa).ravel() / t)[0].reshape(X.shape)
    return np.abs(w[:, :, 0] - e).sum(1).mean() * (x[0, 1] - x[0, 0]) * ca  # per unit length of the front


def main():
    print("Mach 6 shock at an angle to the grid. Lead: distance ahead of the exact front, ripple: standard deviation")
    print("along the front, both in cells. Curvature: rms, in units of 1 / domain length, smoothing length 0.1\n")
    print("angle scheme flux     n=50: lead  ripple  curvature   n=100: lead  ripple  curvature   n=200: lead  ripple  curvature")
    R = {}
    for k in ANGLES:
        for r in SC:
            for f in ("hlle", "hllc"):
                v = [rotated(f"rotated_{k}_{r}_{f}_{n}") for n in (50, 100, 200)]
                R[k, r, f] = v
                print(f"{k:>3s}   {r:6s} {f}  " + "  ".join(f"{a:12.3f} {b:7.4f} {c:9.1e} " for a, b, c in v))
    print("\nRipple in cells after the shock has crossed gas with random density disturbances\n")
    print("run                         noise    at 85 cells  at 425  at 850  largest   lead at 850")
    O = {}
    names = [(f"oddeven_{k}_{r}_{f}", "1e-3") for k in ("0", "8", "45") for r in SC for f in ("hlle", "hllc")]
    names += [(f"oddeven_0_{r}_hllc_{q}", z) for r in ("first", "muscl", "teno") for q, z in (("weak", "1e-5"), ("none", "0"))]
    for q, z in names:
        c, v, l = O[q] = growth(q)
        print(f"{q:27s} {z:5s}    {v[1]:.1e}      {v[9]:.1e}  {v[19]:.1e}  {np.nanmax(v):.1e}   {l[19]:.2f}")
    print("\nSod's problem at an angle, L1 density error per unit length of the front")
    print("angle   MUSCL 100   200    order    TENO5 100   200    order")
    for k in ANGLES:
        e = {r: [sod_error(f"rotsod_{k}_{r}_hllc_{n}") for n in (100, 200)] for r in ("muscl", "teno")}
        print(f"{k:>3s}    " + "   ".join(f"{a:.2e} {b:.2e}  {np.log2(a / b):.2f}   " for a, b in e.values()))
    f, ax = plt.subplots(1, 2, figsize=(6.6, 2.8), sharey=True)
    for a, k, t in zip(ax, ("0", "8"), ("shock along the grid lines", r"shock turned by $8.1^\circ$")):
        for r in ("first", "muscl", "teno"):
            for fl, lw in (("hllc", 1.5), ("hlle", 0.8)):
                c, v, _ = O[f"oddeven_{k}_{r}_{fl}"]
                a.semilogy(c, np.maximum(v, 1e-6), SC[r][1] if fl == "hllc" else "-", color=SC[r][0], lw=lw, marker=None if fl == "hllc" else ".", ms=3, label=f"{SC[r][2]}, {fl.upper()}")
        a.set_title(t)
        a.set_xlabel("distance travelled, cells")
    ax[0].set_ylabel("ripple of the front, cells")
    ax[0].set_ylim(1e-6, 30)
    f.legend(*ax[0].get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, -0.24), ncol=3, fontsize=7.5)
    save(f, "oddeven")
    f, ax = plt.subplots(1, 2, figsize=(6.6, 2.6))
    ang = [np.degrees(np.arctan2(*ANGLES[k])) for k in ANGLES]
    for r in SC:
        ax[0].plot(ang, [R[k, r, "hllc"][1][0] for k in ANGLES], SC[r][1], marker="o", ms=3.5, color=SC[r][0], label=SC[r][2])
        ax[1].plot(ang, [1e3 * R[k, r, "hllc"][1][1] for k in ANGLES], SC[r][1], marker="o", ms=3.5, color=SC[r][0])
    for a in ax:
        a.set_xlabel("angle between shock and grid, degrees")
        a.set_ylim(bottom=0)
    ax[0].set_ylabel("lead, cells")
    ax[1].set_ylabel("ripple, thousandths of a cell")
    ax[0].legend(ncol=2, fontsize=7.5)
    f.tight_layout()
    save(f, "rotated")
    f, ax = plt.subplots(1, 3, figsize=(6.8, 1.9), sharey=True)
    for a, q, t in zip(ax, ("oddeven_0_first_hllc", "oddeven_0_teno_hllc", "oddeven_0_teno_hlle"), ("first order, HLLC", "TENO5, HLLC", "TENO5, HLLE")):
        x, y, w = load(q)
        i = int((0.5 + 8.5) * 100)
        a.pcolormesh(x[:, i - 30 : i + 31], y[:, i - 30 : i + 31], w[:, i - 30 : i + 30, 0], cmap="magma", vmin=1, vmax=5.6, rasterized=True)
        a.set(title=t, aspect="equal", xlabel="$x$")
        a.grid(False)
    save(f, "oddeven_fields")


if __name__ == "__main__":
    main()
