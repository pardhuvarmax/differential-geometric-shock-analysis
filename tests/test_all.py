"""Checks of the references, the locators, the stored data and the solver. Run: python3 -m pytest -q tests"""

import lzma
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "python"), os.path.join(ROOT, "scripts")]
import shock
from fields import load
from locators import averaged, offsets
from reference import Fitted, billig, oblique
from run_cases import read_cases
from verification import sod, sod_error, vortex_error

SOLVER = ROOT + "/bin/dgsa"
needs_solver = pytest.mark.skipif(not os.path.exists(SOLVER), reason="solver not built; run make")


def test_oblique_shock_textbook_value():
    b, r, p = oblique(3.0, np.radians(10))  # NACA 1135: 27.38 degrees, 2.054
    assert (np.degrees(b), p) == pytest.approx((27.38, 2.054), abs=5e-3)


def test_sod_plateaus():
    r, u, p = sod(np.array([0.5, 1.2]))  # textbook: p = 0.30313, u = 0.92745
    assert (p[0], u[0]) == pytest.approx((0.30313, 0.92745), abs=1e-5)
    assert r == pytest.approx((0.42632, 0.26557), abs=1e-5)


def test_fitted_flow_agrees_with_an_independent_solution():
    # steady spectral solver of the bow-shock repository, which shares no code with python/shockfit.py
    for M, delta, k in ((4, 0.54294, 0.38777), (6, 0.44659, 0.44294)):
        F = Fitted(M)
        assert F.delta == pytest.approx(delta, abs=2e-4)
        assert F.kappa0 == pytest.approx(k, abs=3e-4)
        assert F.kappa(0.0) == pytest.approx(F.kappa0, abs=1e-6)


def test_fitted_flow_satisfies_the_normal_shock_relations():
    for M in (4, 6, 10, 20):
        F = Fitted(M)
        r, p = F.state(np.array([F.radius(0.0) - 1e-9]), np.array([0.0]))
        assert r[0] == pytest.approx(2.4 * M * M / (0.4 * M * M + 2), rel=2e-3)
        assert p[0] == pytest.approx(1 + 2.8 / 2.4 * (M * M - 1), rel=2e-3)


def test_curvature_of_a_circle():
    t = (np.arange(40) + 0.5) * np.pi / 2 / 40
    P = 1.5 * np.c_[-np.cos(t), np.sin(t)]
    assert shock.nose(P) == pytest.approx((0.5, 1 / 1.5), abs=1e-3)


def test_equal_area_locator_is_exact_for_a_straight_jump():
    r = np.linspace(0, 1, 41)
    for s in (0.5, 0.507, 0.5249):
        frac = np.clip((s - r[:-1]) / np.diff(r), 0, 1)
        assert shock.locate_area(1 + 3 * frac, r, polar=False, deg=0) == pytest.approx(s, abs=1e-12)


def test_equal_area_locator_removes_the_scatter():
    F, area = offsets(6, 24, 0, "area")
    _, mid = offsets(6, 24, 0, "mid")
    assert area[:, 2].std() < 0.05 * mid[:, 2].std()
    assert area[:, 2].mean() == pytest.approx(F.kappa0, rel=0.005)


def test_every_run_has_a_log_and_a_field():
    failed = []
    for name, (group, args) in read_cases().items():
        assert os.path.exists(f"{ROOT}/data/logs/{name}.txt"), name
        if "NaN" in open(f"{ROOT}/data/logs/{name}.txt").read():
            failed.append(name)
        elif group != "vortex":
            assert os.path.exists(f"{ROOT}/data/fields/{name}.bin.xz"), name
    assert failed == ["cyl_teno_hllc_48_M10", "cyl_teno_hllc_48_M20"]  # reported in the README


def test_orders():
    assert np.log2(vortex_error("muscl", 40) / vortex_error("muscl", 80)) > 1.8
    assert np.log2(vortex_error("teno", 20) / vortex_error("teno", 40)) > 2.5
    for r in ("muscl", "wenoz", "teno"):
        assert 0.8 < np.log2(sod_error(r, 200) / sod_error(r, 400)) < 1.1


def test_ramp_pressure():
    M = 6.0
    _, rr, pr = oblique(M, np.radians(20))
    for r in ("muscl", "teno"):
        w = load(f"wedge_cart_{r}_hlle_200")[2]
        assert 1.4 * w[0, 120:180, 3].mean() == pytest.approx(pr, rel=0.005)


def test_stand_off_matches_the_pilot_solver():
    x, y, w = load("cyl_muscl_hlle_48")
    P = shock.points(x, y, w[:, :, 0], 1.4 * w[:, :, 3], "erf")
    assert shock.nose(P, 0.2)[0] == pytest.approx(0.4474, abs=5e-4)  # bow-shock repository, 96 x 240, same scheme


def test_stagnation_pressure():
    w = load("cyl_muscl_hlle_48")[2]
    pitot = (2.4**2 * 36 / (4 * 1.4 * 36 - 0.8)) ** 3.5 * (1 - 1.4 + 2.8 * 36) / 2.4
    assert 1.4 * w[0, 0, 3] == pytest.approx(pitot, rel=0.005)


@needs_solver
def test_solver_reproduces_a_stored_field(tmp_path):
    args = read_cases()["wedge_cart_muscl_hlle_100"][1]
    subprocess.run([SOLVER] + args + [f"out={tmp_path}/a"], check=True, capture_output=True)
    new = np.frombuffer(open(tmp_path / "a.bin", "rb").read(), "f8", offset=8)
    old = np.frombuffer(lzma.open(f"{ROOT}/data/fields/wedge_cart_muscl_hlle_100.bin.xz").read(), "f8", offset=8)
    assert np.abs(new - old).max() < 1e-6  # rounding may differ between compilers; make check asks for equal bytes
