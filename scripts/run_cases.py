#!/usr/bin/env python3
"""Run cases from cases/cases.txt with the solver.

    python3 scripts/run_cases.py --list
    python3 scripts/run_cases.py --group wedge --jobs 2
    python3 scripts/run_cases.py --name cyl_teno_hlle_24 --check     rerun and compare with the stored field
    python3 scripts/run_cases.py --all --jobs 4 --check

Output goes to data/rerun/. The stored results are never overwritten, and a case that already has output there
is skipped. --check compares byte for byte and needs the same compiler flags as the Makefile.
"""

import argparse
import collections
import lzma
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOLVER = os.path.join(ROOT, "bin", "dgsa")


def read_cases():
    cases = {}
    for line in open(os.path.join(ROOT, "cases", "cases.txt")):
        if line.strip() and line[0] != "#":
            name, group, args = (s.strip() for s in line.split("|"))
            cases[name] = (group, args.split())
    return cases


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--group", action="append", default=[])
    a.add_argument("--name", action="append", default=[])
    a.add_argument("--all", action="store_true")
    a.add_argument("--list", action="store_true")
    a.add_argument("--check", action="store_true")
    a.add_argument("--jobs", type=int, default=1, help="cases at a time, each on one thread")
    a.add_argument("--out", default=os.path.join(ROOT, "data", "rerun"))
    o = a.parse_args()
    o.out = os.path.abspath(o.out)
    cases = read_cases()
    if o.list:
        for g, n in collections.Counter(c[0] for c in cases.values()).items():
            print(f"{g:12s} {n}")
        return 0
    todo = [n for n, c in cases.items() if o.all or n in o.name or c[0] in o.group]
    if not todo:
        a.error("no cases selected; use --all, --group or --name (see --list)")
    if not os.path.exists(SOLVER):
        a.error("solver not built; run make first")
    os.makedirs(o.out, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    bad = []

    def run(name):
        stem = os.path.join(o.out, name)
        if os.path.exists(stem + ".txt"):
            return
        r = subprocess.run([SOLVER] + cases[name][1] + [f"out={stem}"], env=env, cwd=ROOT, capture_output=True, text=True)
        text = r.stdout.replace(stem, name)
        note = ""
        if r.returncode or "NaN" in text:
            bad.append(name)
            note = "  FAILED"
        elif o.check:
            same = compare(name, stem, text)
            if same is False:
                bad.append(name)
            note = {True: "  identical", False: "  DIFFERS", None: "  no stored result"}[same]
        with open(stem + ".txt", "w") as f:  # last, so that an interrupted run is repeated
            f.write(text)
        print((text.strip().splitlines() or [name])[-1] + note, flush=True)

    def compare(name, stem, text):
        if name.startswith("vortex"):
            ref = os.path.join(ROOT, "data", "logs", name + ".txt")
            return open(ref).read() == text if os.path.exists(ref) else None
        ref = os.path.join(ROOT, "data", "fields", name + ".bin.xz")
        if not os.path.exists(ref):
            return None
        return lzma.open(ref).read() == open(stem + ".bin", "rb").read()

    with ThreadPoolExecutor(o.jobs) as pool:
        list(pool.map(run, todo))
    if bad:
        print("problems:", *bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
