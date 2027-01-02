#!/usr/bin/env python3
"""Let the grid follow the shock without knowing the shock: run, measure the front, rebuild the grid, repeat.

    python3 scripts/follow_shock.py --scheme teno --mach 6 --passes 3 --offset 0 --jobs 2

Starts from the polar run of the same case, which has to be in data/fields/ or in --out. Every pass writes the front
it uses to data/fronts/ and the run to --out, and prints how far the new front is from the grid it was computed on.
The exact solution is not used. A front is the least-squares even polynomial of degree 6 in the angle, over 70
degrees on both sides of the axis.
"""

import argparse
import os
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from numpy.polynomial import chebyshev as C

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT + "/python")
LOCK = threading.Lock()
TM, DEG = np.radians(70), 6
REC = {"muscl": (1, 20000), "teno": (4, 12000)}


def fit(x, y, rho):
    """Chebyshev coefficients of the shock radius minus one"""
    import shock

    P = shock.points(x, y, rho)
    t, r = np.arctan2(P[:, 1], -P[:, 0]), np.hypot(*P.T)
    i = t < TM
    c = C.chebfit(np.r_[-t[i], t[i]] / TM, np.r_[r[i], r[i]] - 1, DEG)
    c[1::2] = 0
    return c


def names(scheme, M, k, p):
    """run and front of pass p (0: polar grid) at the grid offset k/8"""
    end = ("" if k == 0 else f"_d{k}") + ("" if M == 6 else f"_M{M:g}")
    return f"cyl_{scheme}_hlle_48{'' if p == 0 else f'_p{p}'}{end}", f"data/fronts/{scheme}_p{p}{end}.txt"


def case(scheme, M, k, p):
    """solver arguments of a pass"""
    rec, it = REC[scheme]
    a = f"case=cyl rec={rec} flux=1 n=48 it={it} tol=1e-6" + ("" if M == 6 else f" M={M:g}")
    return a + f" shape={names(scheme, M, k, p)[1]}" + ("" if k == 0 else f" off={k / 8:g}")


def read(name, out):
    import fields

    with LOCK:  # fields.DATA is shared by the threads
        fields.DATA = out if os.path.exists(f"{out}/{name}.bin") else ROOT + "/data/fields"
        return fields.densities(name)


def chain(scheme, M, k, passes, out):
    old = None
    for p in range(1, passes + 1):
        x, y, rho = read(names(scheme, M, k, p - 1)[0], out)
        c = fit(x, y, rho.mean(0))
        name, front = names(scheme, M, k, p)
        with open(f"{ROOT}/{front}", "w") as f:
            f.write("\n".join(repr(float(v)) for v in [TM, *c]) + "\n")
        t = np.linspace(0, 1, 101)
        if old is not None:
            print(f"{name}: front moved by at most {abs(C.chebval(t, c - old)).max():.1e} R", flush=True)
        old = c
        if not os.path.exists(f"{out}/{name}.txt"):
            r = subprocess.run([ROOT + "/bin/dgsa", *case(scheme, M, k, p).split(), f"out={out}/{name}"], cwd=ROOT,
                               env=dict(os.environ, OMP_NUM_THREADS="1"), capture_output=True, text=True)
            open(f"{out}/{name}.txt", "w").write(r.stdout.replace(out + "/", ""))


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--scheme", action="append", choices=list(REC))
    a.add_argument("--mach", action="append", type=float)
    a.add_argument("--offset", action="append", type=int, help="shift of the grid in eighths of a cell")
    a.add_argument("--passes", type=int, default=2)
    a.add_argument("--jobs", type=int, default=1)
    a.add_argument("--out", default=ROOT + "/data/rerun")
    o = a.parse_args()
    o.out = os.path.abspath(o.out)
    os.makedirs(o.out, exist_ok=True)
    os.makedirs(ROOT + "/data/fronts", exist_ok=True)
    todo = [(s, M, k) for M in o.mach or [6.0] for k in o.offset or [0] for s in o.scheme or list(REC)]
    with ThreadPoolExecutor(o.jobs) as pool:
        list(pool.map(lambda z: chain(*z, o.passes, o.out), todo))


if __name__ == "__main__":
    main()
