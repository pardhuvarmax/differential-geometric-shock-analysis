"""Oblique shock on a ramp: the exact shock is straight, so every bit of measured curvature is an error."""

import numpy as np
import shock
from fields import *
from reference import oblique
from style import *
from scipy.interpolate import make_smoothing_spline

M, TH = 6.0, np.radians(20)
BETA, RR, PR = oblique(M, TH)
PHI = BETA - TH
ELL = 0.1  # smoothing length in ramp lengths


def points(name):
    """distance along the exact shock and normal displacement from it, mean over snapshots; cell size there"""
    x, y, rho = densities(name)
    rays = "rays" in name
    out = []
    for q in rho:
        if rays:
            r, a = np.hypot(x, y)[0], np.arctan2(y, x)[:, 0]
            s = 0.5 * (r[1:] + r[:-1])
            kw = dict(polar=False, deg=0, gap=2, fit=4)
            d = s * np.sin(np.array([shock.locate_area(q[:, i], a, **kw) for i in range(len(s))]) - PHI)
        else:
            X = 0.5 * (x[0, 1:] + x[0, :-1])
            kw = dict(polar=False, deg=0, gap=2, fit=4)
            sel = X > 0.5
            Y = np.array([shock.locate_area(q[:, i], y[:, 0], **kw) for i in np.nonzero(sel)[0]])
            s = X[sel] * np.cos(PHI) + Y * np.sin(PHI)
            d = -X[sel] * np.sin(PHI) + Y * np.cos(PHI)
        lo, hi = (0.75, 1.2) if rays else (0.55, 0.97)  # away from the inflow or leading edge, and the outflow
        k = (s > lo) & (s < hi) & np.isfinite(d)
        out.append((s[k], d[k]))
    n = min(len(o[0]) for o in out)
    s, d = (np.mean([o[k][-n:] for o in out], 0) for k in (0, 1))
    return s, d


def measure(name):
    s, d = points(name)
    n = int(name.split("_")[-1])
    a, b = np.polyfit(s, d, 1)
    rest = d - a * s - b
    f = make_smoothing_spline(s, d, lam=ELL**4 / 10)
    t = np.linspace(s[0] + ELL / 2, s[-1] - ELL / 2, 400)
    k = f.derivative(2)(t)
    return dict(s=s, d=d, rest=rest, n=n, angle=np.degrees(a), shift=d.mean() * n, rough=rest.std() * n, k=k.std())


def main():
    print(f"Mach {M:g}, ramp {np.degrees(TH):g} deg: exact shock angle {np.degrees(BETA):.4f}, to the ramp {np.degrees(PHI):.4f}")
    print("Displacement and ripple in cell lengths, curvature in 1/ramp length (exact: 0)\n")
    print("grid  scheme  flux   n   angle error/deg  displacement   ripple    rms curvature   residual")
    R = {}
    for g in ("cart", "rays"):
        for r in ("muscl", "teno"):
            for f in ("hlle", "hllc"):
                for n in (100, 200, 400):
                    q = f"wedge_{g}_{r}_{f}_{n}"
                    m = R[q] = measure(q)
                    print(
                        f"{g}  {r:6s} {f} {n:4d}  {m['angle']:+.4f}        {m['shift']:+.3f}        {m['rough']:.4f}"
                        f"     {m['k']:.4f}        {log(q)['residual']:.0e}"
                    )
    print("\nWavelength of the ripple in units of the distance between grid-line crossings, h / tan(angle)")
    for r in ("muscl", "teno"):
        for n in (200, 400):
            m = R[f"wedge_cart_{r}_hlle_{n}"]
            t = np.linspace(m["s"][0], m["s"][-1], 1024)
            p = np.abs(np.fft.rfft(np.interp(t, m["s"], m["rest"]) * np.hanning(1024), 16384))
            w = (t[-1] - t[0]) * 16384 / 1024 / np.maximum(np.arange(len(p)), 1)
            ok = w < 0.3
            print(f"{r:6s} {n}: {w[ok][p[ok].argmax()] * n * np.sin(PHI):.2f}")
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
    for a, g, t in zip(ax, ("cart", "rays"), ("square cells, shock at $8.3^\\circ$", "grid parallel to the shock")):
        for r in ("muscl", "teno"):
            m = R[f"wedge_{g}_{r}_hlle_200"]
            a.plot(m["s"], m["rest"] * m["n"], SC[r][1], color=SC[r][0], lw=1, label=SC[r][2])
        a.set_title(t)
        a.set_xlabel("distance along the shock")
    ax[0].set_ylabel("departure from a line, cells")
    ax[0].legend()
    save(f, "wedge_ripple")
    f, ax = plt.subplots(figsize=(4.2, 2.8))
    for g, ls in (("cart", "-"), ("rays", "--")):
        for r in ("muscl", "teno"):
            ax.loglog([100, 200, 400], [R[f"wedge_{g}_{r}_hlle_{n}"]["k"] for n in (100, 200, 400)], ls, marker="o", ms=3.5, color=SC[r][0], label=SC[r][2] + (", square" if g == "cart" else ", parallel"))
    ax.set_xticks([100, 200, 400], ["100", "200", "400"])
    ax.minorticks_off()
    ax.set_xlabel("cells along the ramp")
    ax.set_ylabel("false curvature")
    ax.set_ylim(1e-4, 3)
    ax.legend(fontsize=7.5, ncol=2)
    save(f, "wedge_curvature")


if __name__ == "__main__":
    main()
