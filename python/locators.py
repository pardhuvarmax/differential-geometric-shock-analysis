"""How much of the scatter in a measured curvature comes from the measurement itself?

The shock-fitted flow is averaged over the cells of the solver's grid, so the position and the curvature of the
shock are known and no Euler solver is involved. The grid is shifted by eighths of a cell. "Sharp" keeps the
single mixed cell; "smeared" spreads the jump over about two cells, like a captured shock."""

import numpy as np
from scipy.special import erf
import shock
from reference import Fitted
from style import *

LABEL = {"area": ("equal area", RED, "o"), "erf": ("error function", TEAL, "s"), "mid": ("midpoint", GOLD, "^")}


def grid(n, M, off):
    """nodes of the solver's cylinder grid: radii and angles"""
    nj, rm = 5 * n, 4 if M < 8 else 5
    r = 1 + (rm - 1) * (np.exp(2 * np.arange(nj + 1) / nj) - 1) / (np.exp(2) - 1)
    q = r.copy()
    q[1:-1] += off * np.diff(r)[1:]
    return q, np.pi / 2 * np.arange(n + 1) / n


def averaged(F, n, off, width=0, ns=40):
    """density and pressure of the fitted flow F averaged over the cells inside its range of angles"""
    r, t = grid(n, F.M, off)
    R = r[:-1, None] + np.diff(r)[:, None] * (np.arange(ns) + 0.5) / ns
    m = int((t[1:] <= F.tm * 1.0001).sum())
    out = np.zeros((2, len(r) - 1, m))
    for i in range(m):
        for e in (0.5 - 0.5 / 3**0.5, 0.5 + 0.5 / 3**0.5):
            a = np.full(R.shape, min(t[i] + (t[1] - t[0]) * e, F.tm))
            if width:
                rs = F.radius(a[0, 0])
                h = np.interp(rs, 0.5 * (r[1:] + r[:-1]), np.diff(r))
                q = F.state(np.minimum(R, rs - 1e-9), a)
                f = 0.5 * (1 - erf((R - rs) / (width * h)))
                q = [1 + (v - 1) * f for v in q]
            else:
                q = F.state(R, a)
            for k in range(2):
                out[k, :, i] += 0.5 * (q[k] * R).sum(1) / R.sum(1)
    X, Y = -r[:, None] * np.cos(t[: m + 1]), r[:, None] * np.sin(t[: m + 1])
    return X, Y, out[0], out[1]


def offsets(M, n, width, method, ells=(0.2, 0.4)):
    """stand-off and curvatures for eight grid offsets"""
    F = Fitted(M)
    v = []
    for k in range(8):
        P = shock.points(*averaged(F, n, k / 8, width), method)
        v.append([shock.nose(P, ells[-1])[0]] + [shock.nose(P, e)[1] for e in ells])
    return F, np.array(v)


def main():
    print("Curvature on the axis from the exact flow, mean and standard deviation over eight grid offsets\n")
    print(" M  cells     shock    locator          exact   l=0.4R          l=0.2R          stand-off error")
    keep = {}
    for M in (4, 6, 10, 20):
        for n in (24, 48):
            for width, tag in ((0, "sharp"), (1, "smeared")):
                for m in LABEL:
                    F, v = offsets(M, n, width, m)
                    keep[M, n, tag, m] = F, v
                    a, s = v.mean(0), v.std(0, ddof=1)
                    print(
                        f"{M:2d}  {n:2d}x{5*n:<4d}  {tag:8s} {LABEL[m][0]:15s} {F.kappa0:.4f}  {a[2]:.4f} +-{s[2]:.4f}"
                        f"  {a[1]:.4f} +-{s[1]:.4f}  {a[0] - F.delta:+.1e}"
                    )
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
    for a, tag in zip(ax, ("sharp", "smeared")):
        for m, (lab, c, mk) in LABEL.items():
            F, v = keep[6, 48, tag, m]
            a.plot(np.arange(8) / 8, v[:, 2], mk + "-", color=c, ms=4, lw=1, label=lab)
        a.axhline(F.kappa0, color="k", lw=0.8, ls="--")
        a.set_title("sharp jump" if tag == "sharp" else "jump spread over two cells")
        a.set_xlabel("shift of the grid, cells")
    ax[0].set_ylabel(r"measured $\kappa_0 R$")
    ax[1].legend()
    save(f, "locators")


if __name__ == "__main__":
    main()
