"""Why is the captured bow shock too flat at the nose? Grids that follow the shock against the polar grid.

Every line is a mean over four positions of the shock in its cell. The grid that follows the exact front is the
diagnosis; grids with a wrong front test whether the shock copies the grid; a front taken from a first run needs no
reference."""

import numpy as np
from cylinder import *

K = ("", "_d2", "_d4", "_d6")
ANG = np.radians([2, 20, 40, 55])


def group(stem, end="", method="area"):
    """means over the grid positions: nose error, its scatter, front error (percent), stand-off error, displacement"""
    m = [measure(stem + k + end, method) for k in K]
    F = m[0]["F"]
    k = np.array([a["k4"] for a in m]) / F.kappa0 - 1
    d = np.mean([np.interp(ANG, a["t"][: len(a["d"])], a["d"]) for a in m], 0)
    return dict(
        nose=100 * k.mean(), sd=100 * k.std(ddof=1), front=100 * np.mean([a["kl2"] for a in m]),
        delta=100 * (np.mean([a["delta"] for a in m]) / F.delta - 1), d=1e3 * d, m=m,
    )


def line(label, g, h):
    print(
        f"{label:44s} {g['nose']:+5.1f} +-{g['sd']:4.1f}  {g['front']:5.1f}   {g['delta']:+5.2f}   "
        + " ".join(f"{v:5.1f}" for v in g["d"]) + f"     {h['nose']:+5.1f} +-{h['sd']:4.1f}  {h['front']:5.1f}"
    )


def show(label, stem, end=""):
    g = group(stem, end)
    line(label, g, group(stem, end, "mid"))
    return g


def main():
    print("Errors in percent against the shock-fitted flow. Displacement: outward, in thousandths of the radius.\n")
    print(" " * 44 + "equal-area locator                                              midpoint locator")
    print(f"{'grid, scheme':44s} nose          front   stand-off  displacement at 2, 20, 40, 55 deg  nose          front")
    G = {}
    print("\nMach 6")
    for r, f in (("muscl", "hlle"), ("teno", "hlle"), ("muscl", "hllc")):
        for e, t in (("", "polar 48 x 240"), ("_fit", "follows the exact front, 48 x 240")):
            G[r, f, e] = show(f"{t}, {SC[r][2]} {f.upper()}", f"cyl_{r}_{f}_48{e}")
    print("\nCells in one direction only, MUSCL HLLE")
    G["arc"] = show("polar 96 x 240, around the arc", "cyl_muscl_hlle_96_arc")
    G["rad"] = show("polar 48 x 480, along the radius", "cyl_muscl_hlle_48_rad")
    print("\nDoes the shock copy the grid? Grids made for the wrong front")
    for r in ("muscl", "teno"):
        G[r, 4] = show(f"front of Mach 4, 12% too flat, {SC[r][2]}", f"cyl_{r}_hlle_48_w4")
        G[r, 10] = show(f"front of Mach 10, 7% too curved, {SC[r][2]}", f"cyl_{r}_hlle_48_w10")
    print("\nFront taken from a first run on the polar grid")
    for r in ("muscl", "teno"):
        G[r, "self"] = show(f"own front, {SC[r][2]}", f"cyl_{r}_hlle_48_self")
    print("\nOther Mach numbers, HLLE")
    for M in (4, 10, 20):
        for r in ("muscl", "teno"):
            for e, t in (("", "polar"), ("_fit", "follows the exact front")):
                G[M, r, e] = show(f"Mach {M}, {t}, {SC[r][2]}", f"cyl_{r}_hlle_48{e}", f"_M{M}")
    f, ax = plt.subplots(1, 2, figsize=(6.8, 2.8))
    F = Fitted(6.0)
    for r in ("muscl", "teno"):
        for e, lw in (("", 1.3), ("_fit", 0.9)):
            m = G[r, "hlle", e]["m"]
            t = m[0]["t"][: len(m[0]["d"])]
            n = min(len(a["d"]) for a in m)
            ax[0].plot(np.degrees(t[:n]), 1e3 * np.mean([a["d"][:n] for a in m], 0), SC[r][1], color=SC[r][0], lw=lw, marker=None if not e else ".", ms=4, label=SC[r][2] + (", polar" if not e else ", following"))
    ax[0].set_xlabel("angle from the nose, degrees")
    ax[0].set_ylabel(r"outward displacement, $10^{-3}R$")
    ax[0].legend(fontsize=7.5)
    x = np.arange(4)
    for i, (r, e) in enumerate((("muscl", ""), ("teno", ""), ("muscl", "_fit"), ("teno", "_fit"))):
        v = [(G[r, "hlle", e] if M == 6 else G[M, r, e])["front"] for M in (4, 6, 10, 20)]
        ax[1].bar(x + 0.2 * (i - 1.5), v, 0.18, color=SC[r][0], alpha=1 if e else 0.4, label=SC[r][2] + (", following" if e else ", polar"))
    ax[1].set_yscale("log")
    ax[1].set_xticks(x, ["4", "6", "10", "20"])
    ax[1].minorticks_off()
    ax[1].set_xlabel("Mach number")
    ax[1].set_ylabel(r"curvature error within $45^\circ$, \%")
    ax[1].set_ylim(0.1, 60)
    ax[1].legend(fontsize=7, ncol=2)
    f.tight_layout()
    save(f, "alignment")
    f, ax = plt.subplots(1, 2, figsize=(5.6, 3.2), layout="constrained")
    for a, q, t in zip(ax, ("cyl_teno_hlle_48", "cyl_teno_hlle_48_fit"), ("polar grid", "grid that follows the shock")):
        x, y, w = load(q)
        a.pcolormesh(x, y, w[:, :, 0], cmap="magma", vmin=1, vmax=6, rasterized=True)
        for j in range(0, x.shape[0], 6):
            a.plot(x[j], y[j], color="w", lw=0.3, alpha=0.6)
        for i in range(0, x.shape[1], 2):
            a.plot(x[:, i], y[:, i], color="w", lw=0.3, alpha=0.6)
        a.set(aspect="equal", xlim=(-1.65, -0.35), ylim=(0, 1.9), title=t)
        a.grid(False)
    save(f, "alignment_grids")


if __name__ == "__main__":
    main()
