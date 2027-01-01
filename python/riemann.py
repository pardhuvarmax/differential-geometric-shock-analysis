"""Exact solution of the one-dimensional Riemann problem for a perfect gas with constant specific heats."""

import numpy as np
from scipy.optimize import brentq

G = 1.4
PROBLEMS = {  # left and right density, velocity, pressure; end time; position of the jump is 0.5
    "sod": ((1, 0, 1), (0.125, 0, 0.1), 0.2),
    "lax": ((0.445, 0.698, 3.528), (0.5, 0, 0.571), 0.14),
    "123": ((1, -2, 0.4), (1, 2, 0.4), 0.15),
}


def star(L, R):
    """pressure and velocity between the two waves"""

    def f(p, w):
        r, u, q = w
        if p > q:
            return (p - q) * np.sqrt(2 / r / ((G + 1) * p + (G - 1) * q))
        return 2 * np.sqrt(G * q / r) / (G - 1) * ((p / q) ** ((G - 1) / 2 / G) - 1)

    p = brentq(lambda p: f(p, L) + f(p, R) + R[1] - L[1], 1e-12, 1e4, xtol=1e-14)
    return p, 0.5 * (L[1] + R[1] + f(p, R) - f(p, L))


def sample(L, R, xi):
    """density, velocity and pressure at x / t = xi"""
    p, u = star(L, R)
    out = np.empty((3, len(xi)))
    for side, (r, v, q), s in ((xi <= u, L, 1), (xi > u, R, -1)):  # the right wave is a mirrored left wave
        z, v, us = s * xi[side], s * v, s * u
        a = np.sqrt(G * q / r)
        k = (G - 1) / (G + 1)
        if p > q:
            m = r * (p / q + k) / (k * p / q + 1)
            inner = z > v - a * np.sqrt((G + 1) / 2 / G * p / q + (G - 1) / 2 / G)
            w = [np.where(inner, m, r), np.where(inner, us, v), np.where(inner, p, q)]
        else:
            m, c = r * (p / q) ** (1 / G), a * (p / q) ** ((G - 1) / 2 / G)
            b = np.maximum(2 / (G + 1) + k / a * (v - z), 1e-30)
            where = [z < v - a, z > us - c]
            w = [
                np.select(where, [r, m], r * b ** (2 / (G - 1))),
                np.select(where, [v, us], 2 / (G + 1) * (a + (G - 1) / 2 * v + z)),
                np.select(where, [q, p], q * b ** (2 * G / (G - 1))),
            ]
        out[:, side] = w[0], s * w[1], w[2]
    return out
