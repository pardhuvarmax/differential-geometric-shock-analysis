"""Exact references: oblique-shock relations, and the shock-fitted flow over the cylinder (python/shockfit.py)."""

import os
import numpy as np
from numpy.polynomial import chebyshev as C
import shockfit

G = 1.4
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
STORE = ROOT + "/data/reference/fitted_flow.npz"


def oblique(M, th):
    """angle in radians of the weak shock for a ramp of th radians; density and pressure ratio"""
    turn = lambda b: np.arctan(2 / np.tan(b) * ((M * np.sin(b)) ** 2 - 1) / (M * M * (G + np.cos(2 * b)) + 2))
    b = np.linspace(np.arcsin(1 / M), np.pi / 2, 20001)
    a, c = b[0], b[np.argmax(turn(b))]
    for _ in range(100):
        m = 0.5 * (a + c)
        a, c = (m, c) if turn(m) < th else (a, m)
    m2 = (M * np.sin(a)) ** 2
    return a, (G + 1) * m2 / ((G - 1) * m2 + 2), 1 + 2 * G / (G + 1) * (m2 - 1)


def billig(M):
    """stand-off and nose radius of the shock, cylinder (Billig 1967)"""
    return 0.386 * np.exp(4.67 / M**2), 1.386 * np.exp(1.8 / (M - 1) ** 0.75)


class Fitted:
    """Shock-fitted flow: shock radius and density and pressure (free stream = 1) as functions of position."""

    def __init__(self, M):
        d = np.load(STORE)
        self.M, self.tm = M, np.radians(float(d["thmax"]))
        self.h, self.lr, self.lp = (d[f"{k}_{M:g}"] for k in ("h", "lr", "lp"))
        self.delta, self.kappa0 = d[f"nose_{M:g}"]

    def radius(self, t):
        return 1 + C.chebval(t / self.tm, self.h)

    def kappa(self, t):
        """curvature at the angle t from the front"""
        c = self.h
        r, r1, r2 = (C.chebval(t / self.tm, C.chebder(c, k)) / self.tm**k + (k == 0) for k in range(3))
        return (r * r + 2 * r1 * r1 - r * r2) / (r * r + r1 * r1) ** 1.5

    def state(self, r, t):
        z = (r - 1) / (self.radius(t) - 1)
        q, s = t / self.tm, 2 * np.clip(z, 0, 1) - 1
        i = z <= 1
        return np.where(i, np.exp(C.chebval2d(s, q, self.lr)), 1), np.where(i, np.exp(C.chebval2d(s, q, self.lp)), 1)


def build(Ms=(4, 6, 10, 20), Nz=16, Nth=32, thmax=60):
    """solve and store; takes a few minutes"""
    o = {"thmax": thmax}
    for M in Ms:
        r, (th, h, z, Q) = shockfit.solve(M, Nz, Nth, thmax)
        q, s = th / th[0], 2 * z - 1
        co = lambda F: np.linalg.solve(C.chebvander(s, Nz), np.linalg.solve(C.chebvander(q, Nth), F.T).T)
        o[f"h_{M:g}"] = np.linalg.solve(C.chebvander(q, Nth), h)
        o[f"lp_{M:g}"], o[f"lr_{M:g}"] = co(Q[0]), co((Q[0] - Q[1]) / G)
        o[f"nose_{M:g}"] = r["standoff"], r["kappa0"]
        print(f"M {M:g}: stand-off {r['standoff']:.5f}, curvature {r['kappa0']:.5f}", flush=True)
    np.savez(STORE, **o)


if __name__ == "__main__":
    build()
