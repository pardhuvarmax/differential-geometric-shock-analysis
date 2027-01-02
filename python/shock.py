"""Turn a captured shock into a curve and measure it: locate, smooth, differentiate.

Three locators, all working on one grid column (ray) at a time:
  area  equal area: the sharp shock that holds the same mass as the captured one, with the flow behind it
        continued by a fitted polynomial. Uses cell averages as averages.
  mid   density half-way between its values on both sides, linear interpolation
  erf   least-squares fit of an error function to the density along the pressure gradient (the pilot's locator)
"""

import numpy as np
from scipy.interpolate import LinearNDInterpolator, make_smoothing_spline
from scipy.optimize import brentq, least_squares
from scipy.special import erf

ELL = 0.4  # default smoothing length in body radii


def columns(x, y, polar=True):
    """distance of the grid nodes along each column and the unit direction of its middle"""
    if polar:
        r = np.hypot(x, y)[:, 0]
        a = np.arctan2(y[-1], -x[-1])
        a = 0.5 * (a[1:] + a[:-1])
        return r, np.c_[-np.cos(a), np.sin(a)]
    return y[:, 0], None


def edge(rho):
    """outermost cell in which the density is above half-way between the free stream and its peak nearby"""
    j = np.nonzero(rho > 1.05)[0].max()
    top = rho[max(j - 8, 0) : j + 1].max()
    return np.nonzero(rho > 0.5 * (1 + top))[0].max()


def locate_area(rho, r, polar=True, gap=3, fit=6, deg=2):
    """position of the sharp shock with the same mass; rho: cell averages of a column, r: its nodes"""
    k = 1 if polar else 0
    w = np.diff(r ** (k + 1)) / (k + 1)
    j = edge(rho)
    lo, hi = j - gap - fit + 1, min(j + 6, len(rho))
    if lo < 0:
        return np.nan
    c = 0.5 * (r[1:] + r[:-1])
    sel = np.arange(lo, lo + fit)
    r0 = c[j]
    h = r[j + 1] - r[j]
    # averages of (s^m) over the cells, so that the fit treats the data as averages
    P = lambda a, b, m: _mom(a, b, r0, h, m, k)
    A = np.array([[P(r[i], r[i + 1], m) / w[i] for m in range(deg + 1)] for i in sel])
    q = np.linalg.lstsq(A, rho[sel], rcond=None)[0]
    a, b = r[lo], r[hi]
    mass = (rho[lo:hi] * w[lo:hi]).sum()
    up = lambda s: (b ** (k + 1) - s ** (k + 1)) / (k + 1)
    f = lambda s: sum(q[m] * P(a, s, m) for m in range(deg + 1)) + up(s) - mass
    lo_, hi_ = r[j - gap - 1], r[min(j + 5, len(r) - 1)]
    return brentq(f, lo_, hi_) if f(lo_) * f(hi_) < 0 else np.nan


def _mom(a, b, r0, h, m, k):
    """integral of ((r - r0) / h)^m r^k from a to b"""
    F = lambda z: z ** (m + 1) / (m + 1) * h * (r0 if k else 1) + (z ** (m + 2) / (m + 2) * h * h if k else 0)
    return F((b - r0) / h) - F((a - r0) / h)


def locate_mid(rho, r):
    c = 0.5 * (r[1:] + r[:-1])
    j = edge(rho)
    half = 0.5 * (1 + rho[max(j - 4, 0) : max(j - 2, 1)].mean())
    j = np.nonzero(rho > half)[0].max()
    return c[j] + (rho[j] - half) / (rho[j] - rho[j + 1]) * (c[j + 1] - c[j])


def followed(x, y):
    """whether the nodes of a polar grid keep their radius along the wall"""
    r = np.hypot(x, y)
    return np.ptp(r[len(r) // 2]) > 1e-9


def points(x, y, rho, p=None, method="area", polar=True, amax=75.0):
    """shock points of a field, one per column; the angle from the front is limited to amax degrees"""
    r, d = columns(x, y, polar)
    if not polar:
        X = 0.5 * (x[0, 1:] + x[0, :-1])
        f = locate_area if method == "area" else locate_mid
        kw = dict(polar=False, deg=0) if method == "area" else {}
        return np.array([(X[i], f(rho[:, i], r, **kw)) for i in range(len(X))])
    use = np.degrees(np.arctan2(d[:, 1], -d[:, 0])) < amax
    if method == "erf":
        return _points_erf(r, d, rho, p, use)
    f = locate_area if method == "area" else locate_mid
    R = np.hypot(x, y)
    R = 0.5 * (R[:, 1:] + R[:, :-1]) if followed(x, y) else np.repeat(r[:, None], len(use), 1)
    P = np.array([d[i] * f(rho[:, i], R[:, i]) for i in np.nonzero(use)[0]])
    return P[np.isfinite(P[:, 0])]


def _points_erf(r, d, rho, p, use, m=6):
    c = 0.5 * (r[1:] + r[:-1])
    X, Y = c[:, None] * d[:, 0], c[:, None] * d[:, 1]
    q = np.c_[np.r_[X.ravel(), X.ravel()], np.r_[Y.ravel(), -Y.ravel()]]
    F = LinearNDInterpolator(q, np.c_[np.r_[rho.ravel(), rho.ravel()], np.r_[p.ravel(), p.ravel()]])
    out = []
    for i in np.nonzero(use)[0]:
        j = edge(rho[:, i])
        h = 0.5 * (c[j + 1] - c[j - 1])
        a = c[j] * d[i]
        e = 1.5 * h
        n = -np.array([F(a + [e, 0])[0, 1] - F(a - [e, 0])[0, 1], F(a + [0, e])[0, 1] - F(a - [0, e])[0, 1]])
        n /= np.hypot(*n)
        n = -n if n[0] > 0 else n
        xi = np.linspace(-m * h, m * h, 2 * m + 1)
        v = F(a + xi[:, None] * n)[:, 0]
        if not np.isfinite(v).all():
            continue
        g = lambda s: 0.5 * (s[0] + s[1]) + 0.5 * (s[1] - s[0]) * erf((xi - s[2]) / s[3]) - v
        box = ([0, 0, -m * h, 0.02 * h], [np.inf, np.inf, m * h, 4 * h])
        v0 = [max(v[:3].mean(), 1e-6), max(v[-3:].mean(), 1e-6), 0, 0.5 * h]
        out.append(a + least_squares(g, v0, bounds=box).x[2] * n)
    return np.array(out)


def curve(pts, ell=ELL):
    """smoothing splines of both coordinates against arc length, mirrored about y = 0; lambda = ell^4 / 10"""
    P = np.vstack([pts[::-1] * [1, -1], pts])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    lam = ell**4 / 10
    return make_smoothing_spline(s, P[:, 0], lam=lam), make_smoothing_spline(s, P[:, 1], lam=lam), s


def curvature(pts, ell=ELL, n=2001):
    """x, y and curvature along the smoothed curve"""
    sx, sy, s = curve(pts, ell)
    t = np.linspace(s[0], s[-1], n)
    x1, y1, x2, y2 = (f.derivative(k)(t) for k in (1, 2) for f in (sx, sy))
    return sx(t), sy(t), np.abs(x1 * y2 - y1 * x2) / (x1**2 + y1**2) ** 1.5


def nose(pts, ell=ELL):
    """stand-off and curvature on the axis"""
    x, y, k = curvature(pts, ell)
    i = len(x) // 2
    return -x[i] - 1, k[i]


def roughness(pts, ell=ELL):
    """rms distance of the points from their own smoothed curve"""
    sx, sy, s = curve(pts, ell)
    P = np.vstack([pts[::-1] * [1, -1], pts])
    return np.sqrt(np.mean((sx(s) - P[:, 0]) ** 2 + (sy(s) - P[:, 1]) ** 2))
