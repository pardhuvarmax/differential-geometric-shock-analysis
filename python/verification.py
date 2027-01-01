"""Riemann problems against the exact solution (T1), and the isentropic vortex (T2)."""

import re
import numpy as np
from fields import *
from riemann import PROBLEMS, sample
from style import *


def sod(xi):
    """exact density, velocity and pressure of Sod's problem at x/t = xi"""
    return sample(*PROBLEMS["sod"][:2], xi)


def sod_error(r, n):
    x, y, w = load(f"sod_{r}_{n}")
    c = 0.5 * (x[0, 1:] + x[0, :-1])
    return np.abs(w[0, :, 0] - sod((c - 0.5) / 0.2)[0]).mean()


def riemann_error(p, r, f, n):
    """L1 error of the density"""
    x, y, w = load(f"riemann_{p}_{r}_{f}_{n}")
    c = 0.5 * (x[0, 1:] + x[0, :-1])
    L, R, t = PROBLEMS[p]
    return np.abs(w[0, :, 0] - sample(L, R, (c - 0.5) / t)[0]).mean()


def vortex_error(r, n):
    d = DATA if "RUN_DIR" in os.environ else ROOT + "/data/logs"
    return float(re.search(r"L1=(\S+)", open(f"{d}/vortex_{r}_{n}.txt").read())[1])


def show(head, v, N):
    print(f"{head:14s}", "  ".join(f"{n}: {q:.3e}" for n, q in zip(N, v)), "  order", np.round(np.log2(np.array(v[:-1]) / v[1:]), 2))


def main():
    N = (100, 200, 400, 800)
    for p in PROBLEMS:
        print(f"Riemann problem {p}, L1 density error and observed order")
        for r in SC:
            for f in ("hlle", "hllc"):
                show(f"{r} {f}", [riemann_error(p, r, f, n) for n in N], N)
        print()
    N = (20, 40, 80, 160)
    print("Isentropic vortex, L1 density error and observed order")
    for r in SC:
        show(r, [vortex_error(r, n) for n in N], N)
    f, ax = plt.subplots(1, 3, figsize=(6.9, 2.4))
    for a, p in zip(ax, PROBLEMS):
        L, R, t = PROBLEMS[p]
        z = np.linspace(0, 1, 2000)
        a.plot(z, sample(L, R, (z - 0.5) / t)[0], "k", lw=0.8, label="exact")
        for r in ("first", "muscl", "teno"):
            x, y, w = load(f"riemann_{p}_{r}_hllc_100")
            a.plot(0.5 * (x[0, 1:] + x[0, :-1]), w[0, :, 0], SC[r][1], color=SC[r][0], lw=1.1, label=SC[r][2])
        a.set_title({"sod": "Sod", "lax": "Lax", "123": "123 problem"}[p])
        a.set_xlabel("$x$")
    ax[0].set_ylabel("density")
    ax[0].legend(fontsize=7.5)
    f.tight_layout()
    save(f, "riemann")


if __name__ == "__main__":
    main()
