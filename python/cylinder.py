"""Cylinder: curvature, position and roughness of the captured bow shock against the shock-fitted one."""

import numpy as np
import shock
from fields import *
from reference import Fitted, billig
from style import *


def measure(name, method="area", ells=(0.2, 0.4)):
    M = float(name.split("_M")[1]) if "_M" in name else 6.0
    F = Fitted(M)
    x, y, rho = densities(name)
    h = np.diff(np.hypot(x, y)[:, 0])
    h = np.interp(F.delta + 1, 0.5 * np.hypot(x, y)[1:, 0] + 0.5 * np.hypot(x, y)[:-1, 0], h)
    N = [shock.nose(shock.points(x, y, q, method=method)) for q in rho]
    P = shock.points(x, y, rho.mean(0), method=method)
    t = np.arctan2(P[:, 1], -P[:, 0])
    u = t[t < F.tm]
    slope = (F.radius(u + 1e-5) - F.radius(u - 1e-5)) / 2e-5 / F.radius(u)
    d = (np.hypot(*P.T)[t < F.tm] - F.radius(u)) / np.sqrt(1 + slope**2)  # normal to the exact shock
    X, Y, k = shock.curvature(P, ells[-1])
    a = np.arctan2(Y, -X)
    i = np.abs(a) < np.radians(45)
    return dict(
        F=F, P=P, t=t, d=d, h=h, M=M, curve=(a, k),
        delta=shock.nose(P)[0], k2=shock.nose(P, ells[0])[1], k4=shock.nose(P, ells[1])[1],
        wander=np.std([v[1] for v in N]), rough=shock.roughness(P[t < np.radians(60)]) / h,
        kl2=np.sqrt(np.mean((k[i] / F.kappa(np.abs(a[i])) - 1) ** 2)),
    )


def row(name):
    m, l = measure(name), log(name)
    F = m["F"]
    print(
        f"{name:28s} {m['delta']:.4f} {100 * (m['delta'] / F.delta - 1):+5.2f}%   {m['k4']:.4f} {100 * (m['k4'] / F.kappa0 - 1):+6.1f}%"
        f"   {m['k2']:.4f} {100 * (m['k2'] / F.kappa0 - 1):+6.1f}%   {100 * m['kl2']:5.1f}%   {m['rough']:.3f}   {m['wander']:.4f}"
        f"   {l['residual']:.0e}   {l['fallbacks']:.0f}"
    )
    return m


HEAD = "run                          stand-off  error   k0 l=0.4R  error   k0 l=0.2R  error  front 45deg  ripple   wander   residual  fallbacks"


def main():
    print("Errors against the shock-fitted flow. Ripple: rms distance of the points from their smoothed curve, in")
    print("radial cells. Wander: standard deviation of k0 (l = 0.4 R) over the snapshots of a run that is not steady.")
    print("Front: rms relative error of the curvature within 45 degrees of the axis.\n")
    R = {}
    for title, names in (
        ("Schemes, fluxes and grids at Mach 6", [f"cyl_{r}_{f}_{n}" for r in SC for f in ("hlle", "hllc") for n in (24, 48, 96)]),
        ("Limiters of MUSCL (the runs above use van Albada)", [f"cyl_muscl_{f}_48_{l}" for l in ("minmod", "vanleer") for f in ("hlle", "hllc")]),
        ("Mach number", [f"cyl_{r}_{f}_48_M{M}" for M in (4, 10, 20) for r in ("muscl", "teno") for f in ("hlle", "hllc")]),
        ("Grid offset", [f"cyl_{r}_{f}_48_d{k}" for r in ("muscl", "teno") for f in ("hlle", "hllc") for k in range(1, 8)]),
    ):
        print(title + "\n" + HEAD)
        for q in names:
            if exists(q):
                R[q] = row(q)
        print()
    print("Mean and standard deviation over eight grid offsets, Mach 6 (front and ripple as above)")
    print("cells   scheme flux   locator      k0 l=0.4R          error    k0 l=0.2R          stand-off          front   ripple")
    S = {}
    for n in (24, 48):
        for r in ("muscl", "teno"):
            for f in ("hlle", "hllc"):
                for meth in ("area", "mid"):
                    m = [measure(f"cyl_{r}_{f}_{n}" + (f"_d{k}" if k else ""), meth) for k in range(8)]
                    v = S[r, f, meth, n] = np.array([[a["k4"], a["k2"], a["delta"], a["kl2"], a["rough"]] for a in m])
                    a, s, ref = v.mean(0), v.std(0, ddof=1), m[0]["F"]
                    lab = {"area": "equal area", "mid": "midpoint"}[meth]
                    print(
                        f"{n}x{5*n:<4d} {r:6s} {f}   {lab:12s} {a[0]:.4f} +- {s[0]:.4f}  {100 * (a[0] / ref.kappa0 - 1):+6.1f}%"
                        f"   {a[1]:.4f} +- {s[1]:.4f}   {a[2]:.4f} +- {s[2]:.4f}   {100 * a[3]:4.1f}%   {a[4]:.2f}"
                    )
    figures(R, S)


def figures(R, S):
    F = Fitted(6.0)
    f, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True)
    for a, fl in zip(ax, ("hlle", "hllc")):
        for r in ("muscl", "teno"):
            v = S[r, fl, "area", 48][:, 0]
            a.plot(np.arange(8) / 8, v, SC[r][1], marker="o", ms=4, lw=1, color=SC[r][0], label=SC[r][2])
        a.axhline(F.kappa0, color="k", lw=0.8, ls="--", label="shock-fitted")
        a.set_title(fl.upper())
        a.set_xlabel("shift of the grid, cells")
    ax[0].set_ylabel(r"$\kappa_0 R$")
    ax[0].set_ylim(0.4, 0.475)
    ax[0].legend(loc="upper center", ncol=2)
    save(f, "offsets")
    f, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True)
    for a, fl in zip(ax, ("hlle", "hllc")):
        for r in ("muscl", "teno"):
            c = R[f"cyl_{r}_{fl}_48"]["curve"]
            k = np.abs(c[0]) < np.radians(60)
            a.plot(np.degrees(c[0][k]), c[1][k], SC[r][1], color=SC[r][0], label=SC[r][2])
        t = np.linspace(0, np.radians(60), 200)
        a.plot(np.degrees(np.r_[-t[::-1], t]), np.r_[F.kappa(t)[::-1], F.kappa(t)], "k--", lw=0.9, label="shock-fitted")
        a.set_title(fl.upper())
        a.set_xlabel("angle from the front, degrees")
    ax[0].set_ylabel(r"$\kappa R$")
    ax[0].legend()
    save(f, "curvature")
    f, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True)
    for a, fl in zip(ax, ("hlle", "hllc")):
        for r in ("muscl", "teno"):
            m = R[f"cyl_{r}_{fl}_48"]
            k = m["t"] < np.radians(60)
            a.plot(np.degrees(m["t"][k]), m["d"] / m["h"], SC[r][1], marker=".", ms=4, lw=1, color=SC[r][0], label=SC[r][2])
        a.axhline(0, color="k", lw=0.8, ls="--")
        a.set_title(fl.upper())
        a.set_xlabel("angle from the front, degrees")
    ax[0].set_ylabel("normal displacement, cells")
    ax[0].legend()
    save(f, "displacement")
    f, ax = plt.subplots(figsize=(3.9, 2.8))
    m = np.linspace(3.5, 21, 200)
    d = np.genfromtxt(ROOT + "/data/reference/shockfit_sweep.csv", delimiter=",", names=True)
    d = d[(d["Nz"] == 16) & (d["M"] >= 3.5) & (d["M"] <= 20)]
    ax.plot(m, 1 / billig(m)[1], color=GREY, ls=":", label="Billig")
    ax.plot(d["M"], d["kappa0"], "k--", lw=0.9, label="shock-fitted")
    for r in ("muscl", "teno"):
        q = [R[f"cyl_{r}_hlle_48" + (f"_M{M}" if M != 6 else "")]["k4"] for M in (4, 6, 10, 20)]
        ax.plot((4, 6, 10, 20), q, "o" if r == "muscl" else "s", mfc="none", color=SC[r][0], ms=5, label=SC[r][2] + ", HLLE")
    ax.set_xlabel("Mach number")
    ax.set_ylabel(r"$\kappa_0 R$")
    ax.legend()
    save(f, "mach")
    f, ax = plt.subplots(1, 3, figsize=(6.8, 3.2), layout="constrained")
    for a, q, t in zip(ax, ("cyl_muscl_hlle_48", "cyl_muscl_hllc_48", "cyl_teno_hllc_48"), ("MUSCL, HLLE", "MUSCL, HLLC", "TENO5, HLLC")):
        x, y, w = load(q)
        im = a.pcolormesh(x, y, w[:, :, 0], cmap="magma", vmin=1, vmax=6, rasterized=True)
        tt = np.linspace(0, F.tm, 200)
        a.plot(-F.radius(tt) * np.cos(tt), F.radius(tt) * np.sin(tt), color="#7fd6ff", lw=0.8, ls="--")
        a.set(aspect="equal", xlim=(-1.65, -0.35), ylim=(0, 1.9), title=t)
        a.grid(False)
    f.colorbar(im, ax=ax, label=r"density, $\rho/\rho_\infty$", shrink=0.8)
    save(f, "fields")


if __name__ == "__main__":
    main()
