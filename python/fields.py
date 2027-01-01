"""Read solver output."""

import lzma
import os
import re
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA = os.environ.get("RUN_DIR", ROOT + "/data/fields")


def _read(name, end):
    f = f"{DATA}/{name}.{end}"
    if os.path.exists(f + ".xz"):
        return lzma.open(f + ".xz").read()
    return open(f, "rb").read() if os.path.exists(f) else None


def load(name):
    """node coordinates x, y [nj+1, ni+1] and density, u, v, pressure [nj, ni, 4] of the last step"""
    b = _read(name, "bin")
    ni, nj = np.frombuffer(b, "i4", 2)
    N = (ni + 1) * (nj + 1)
    x = np.frombuffer(b, "f8", N, 8).reshape(nj + 1, ni + 1)
    y = np.frombuffer(b, "f8", N, 8 + 8 * N).reshape(nj + 1, ni + 1)
    return x, y, np.frombuffer(b, "f8", 4 * ni * nj, 8 + 16 * N).reshape(nj, ni, 4)


def densities(name):
    """x, y and the density snapshots [k, nj, ni]; a converged run has one, its final field"""
    x, y, w = load(name)
    b = _read(name, "snap")
    if b is None:
        return x, y, w[None, :, :, 0]
    return x, y, np.frombuffer(b, "f4").reshape(-1, *w.shape[:2]).astype(float)


def log(name):
    """summary printed by the solver"""
    d = ROOT + "/data/logs" if "RUN_DIR" not in os.environ else DATA
    s = open(f"{d}/{name}.txt").read()
    return {k: float(re.search(k + r"=(\S+)", s)[1]) for k in ("it", "residual", "fallbacks")}


def exists(name):
    return any(os.path.exists(f"{DATA}/{name}.bin{e}") for e in ("", ".xz"))
