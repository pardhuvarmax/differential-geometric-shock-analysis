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
from alignment import group
from fields import load
from locators import averaged, offsets
from reference import Fitted, billig, oblique
from riemann import PROBLEMS, sample, star
from rotated import growth, rotated
from run_cases import read_cases
from verification import riemann_error, sod, sod_error, vortex_error

SOLVER = ROOT + "/bin/dgsa"
needs_solver = pytest.mark.skipif(not os.path.exists(SOLVER), reason="solver not built; run make")


def test_oblique_shock_textbook_value():
    b, r, p = oblique(3.0, np.radians(10))  # NACA 1135: 27.38 degrees, 2.054
    assert (np.degrees(b), p) == pytest.approx((27.38, 2.054), abs=5e-3)


def test_sod_plateaus():
    r, u, p = sod(np.array([0.5, 1.2]))  # textbook: p = 0.30313, u = 0.92745
    assert (p[0], u[0]) == pytest.approx((0.30313, 0.92745), abs=1e-5)
    assert r == pytest.approx((0.42632, 0.26557), abs=1e-5)


def test_star_states():
    # Toro, Riemann Solvers and Numerical Methods, tests 1 and 2; Lax's problem
    for name, p, u in (("sod", 0.30313, 0.92745), ("123", 0.00189, 0.0), ("lax", 2.4661, 1.5287)):
        assert star(*PROBLEMS[name][:2]) == pytest.approx((p, u), abs=1e-4)


def test_exact_solution_satisfies_the_shock_relations():
    L, R, t = PROBLEMS["lax"]
    s = R[1] + np.sqrt(1.4 * R[2] / R[0] * (2.4 / 2.8 * star(L, R)[0] / R[2] + 0.4 / 2.8))
    (r1, r2), (u1, u2), (p1, p2) = sample(L, R, np.array([s - 1e-6, s + 1e-6]))
    assert r1 * (s - u1) == pytest.approx(r2 * (s - u2), rel=1e-5)
    assert p1 + r1 * (s - u1) ** 2 == pytest.approx(p2 + r2 * (s - u2) ** 2, rel=1e-5)


def test_riemann_problems_converge():
    for p in PROBLEMS:
        for r in ("first", "muscl", "wenoz", "teno"):
            for f in ("hlle", "hllc"):
                order = np.log2(riemann_error(p, r, f, 200) / riemann_error(p, r, f, 800)) / 2
                assert (0.5 if r == "first" else 0.75) < order < 1.1


def test_shock_keeps_its_place_at_every_angle():
    for k in ("0", "8", "18", "27", "45"):
        for r in ("muscl", "wenoz", "teno"):
            lead, ripple, _ = rotated(f"rotated_{k}_{r}_hlle_200")
            assert 0 < lead < 0.6 and ripple < 0.01


def test_odd_even_decoupling():
    for r in ("first", "muscl", "wenoz", "teno"):
        assert growth(f"oddeven_0_{r}_hllc")[1].max() > 0.1  # shock along the grid: HLLC lets the ripple grow
        assert growth(f"oddeven_0_{r}_hlle")[1].max() < 0.005  # HLLE does not
        assert growth(f"oddeven_8_{r}_hllc")[1].max() < 0.1  # nor does it grow once the shock is turned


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


def test_grid_that_follows_the_shock():
    for M in ("", "_M4", "_M10", "_M20"):
        for r in ("muscl", "teno"):
            polar, fit = (group(f"cyl_{r}_hlle_48{e}", M) for e in ("", "_fit"))
            assert polar["front"] > 5 and fit["front"] < 1.2
            assert abs(fit["nose"]) < 1.5 and abs(fit["nose"]) < abs(polar["nose"])


def test_shock_does_not_copy_a_wrong_grid():
    exact = Fitted(6).kappa0
    for r in ("muscl", "teno"):
        for M in (4, 10):  # noses that are 12% too flat and 7% too curved
            wrong = 100 * (Fitted(M).kappa0 / exact - 1)
            assert abs(group(f"cyl_{r}_hlle_48_w{M}")["nose"]) < 0.25 * abs(wrong)


def test_every_run_has_a_log_and_a_field():
    for name, (group, args) in read_cases().items():
        assert os.path.exists(f"{ROOT}/data/logs/{name}.txt"), name
        assert "NaN" not in open(f"{ROOT}/data/logs/{name}.txt").read(), name
        if group != "vortex":
            assert os.path.exists(f"{ROOT}/data/fields/{name}.bin.xz"), name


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
def test_solver_survives_a_near_vacuum(tmp_path):
    args = read_cases()["riemann_123_teno_hllc_100"][1]
    r = subprocess.run([SOLVER] + args + [f"out={tmp_path}/a"], check=True, capture_output=True, text=True)
    assert "repaired=" in r.stdout


@needs_solver
def test_solver_reproduces_a_stored_field(tmp_path):
    args = read_cases()["wedge_cart_muscl_hlle_100"][1]
    subprocess.run([SOLVER] + args + [f"out={tmp_path}/a"], check=True, capture_output=True)
    new = np.frombuffer(open(tmp_path / "a.bin", "rb").read(), "f8", offset=8)
    old = np.frombuffer(lzma.open(f"{ROOT}/data/fields/wedge_cart_muscl_hlle_100.bin.xz").read(), "f8", offset=8)
    assert np.abs(new - old).max() < 1e-6  # rounding may differ between compilers; make check asks for equal bytes
