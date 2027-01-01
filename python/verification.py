"""Shock tube against the exact solution, and the isentropic vortex."""

import re
import numpy as np
from scipy.optimize import brentq
from fields import *
from style import *

G = 1.4


def sod(xi):
    """exact solution of Sod's problem at x/t = xi: density, velocity, pressure"""
    (r1, p1), (r4, p4) = (0.125, 0.1), (1.0, 1.0)
    a1, a4 = np.sqrt(G * p1 / r1), np.sqrt(G * p4 / r4)
    up = lambda p: (p - p1) * np.sqrt(2 / r1 / ((G + 1) * p + (G - 1) * p1))
    p = brentq(lambda p: up(p) - 2 * a4 / (G - 1) * (1 - (p / p4) ** ((G - 1) / 2 / G)), p1, p4)
    u, r3 = up(p), r4 * (p / p4) ** (1 / G)
    r2 = r1 * ((G + 1) * p + (G - 1) * p1) / ((G - 1) * p + (G + 1) * p1)
    s, a3 = r2 * u / (r2 - r1), np.sqrt(G * p / r3)
    a = 2 / (G + 1) * (a4 - (G - 1) / 2 * xi)
    fan = (r4 * (a / a4) ** (2 / (G - 1)), 2 / (G + 1) * (a4 + xi), p4 * (a / a4) ** (2 * G / (G - 1)))
    c = [xi < -a4, xi < u - a3, xi < u, xi < s]
    return [np.select(c, [l, f, m, n], o) for l, f, m, n, o in zip((r4, 0, p4), fan, (r3, u, p), (r2, u, p), (r1, 0, p1))]


def sod_error(r, n):
    x, y, w = load(f"sod_{r}_{n}")
    c = 0.5 * (x[0, 1:] + x[0, :-1])
    return np.abs(w[0, :, 0] - sod((c - 0.5) / 0.2)[0]).mean()


def vortex_error(r, n):
    d = DATA if "RUN_DIR" in os.environ else ROOT + "/data/logs"
    return float(re.search(r"L1=(\S+)", open(f"{d}/vortex_{r}_{n}.txt").read())[1])


def main():
    for title, e, N in (("Shock tube", sod_error, (100, 200, 400)), ("Isentropic vortex", vortex_error, (20, 40, 80))):
        print(f"{title}, L1 density error and observed order")
        for r in ("muscl", "wenoz", "teno"):
            v = [e(r, n) for n in N]
            print(f"{r:6s}", "  ".join(f"{n}: {q:.3e}" for n, q in zip(N, v)), "  order", np.round(np.log2(np.array(v[:-1]) / v[1:]), 2))
        print()


if __name__ == "__main__":
    main()
