"""Offline core physics & time-frame unit tests (no DE440s BSP required; CI-safe)."""

from __future__ import annotations

import pathlib
import sys
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import GM_EARTH, GM_MOON, GM_SUN, R_EARTH, R_MARS, R_MERCURY, R_MOON, R_VENUS
from lunar_hpop.elements import b_plane_params, rv_to_coe
from lunar_hpop.forces import (
    ForceModelConfig,
    HPOPForceModel,
    conical_shadow_factor,
    exponential_atmosphere_density,
    mars_atmosphere_density,
    venus_atmosphere_density,
)
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.interplanetary import build_earth_hyperbolic_departure_state, solve_lambert_universal
from lunar_hpop.time_frames import (
    earth_rotation_matrix,
    jd_tdb_to_utc_iso,
    mars_rotation_matrix,
    mercury_rotation_matrix,
    moon_rotation_matrix,
    parse_utc,
    tai_minus_utc,
    utc_to_jd_tdb,
    venus_rotation_matrix,
)


def check_time_frames() -> None:
    assert tai_minus_utc(parse_utc("1972-01-01T00:00:00Z")) == 10.0
    assert tai_minus_utc(parse_utc("1977-09-05T12:56:00Z")) == 16.0
    assert tai_minus_utc(parse_utc("1985-07-02T11:23:00Z")) == 23.0
    assert tai_minus_utc(parse_utc("1988-01-01T00:00:00Z")) == 24.0
    assert tai_minus_utc(parse_utc("2026-12-21T00:00:00Z")) == 37.0

    for label, iso, expected_jd, tol in (
        ("Luna 1", "1959-01-02T16:41:21Z", 2436571.195760, 1e-5),
        ("Apollo 11", "1969-07-16T13:32:00Z", 2440419.064349, 1e-5),
        ("Pioneer 10", "1972-03-03T01:49:04Z", 2441379.576229, 2e-6),
        ("Voyager 1", "1977-09-05T12:56:00Z", 2443392.039447, 2e-6),
    ):
        jd = utc_to_jd_tdb(iso)
        assert abs(jd - expected_jd) < tol, f"{label}: {jd:.6f} vs {expected_jd:.6f}"

    for iso in (
        "1959-01-02T16:41:21.000Z",
        "1969-07-16T13:32:00.000Z",
        "1972-07-01T00:00:05.000Z",
        "1977-09-05T12:56:00.000Z",
        "2024-05-03T09:27:00.000Z",
    ):
        back = jd_tdb_to_utc_iso(utc_to_jd_tdb(iso))
        dt_err = abs((parse_utc(back) - parse_utc(iso)).total_seconds())
        assert dt_err < 0.005, f"Round-trip failed for {iso}: {back} ({dt_err:.4f}s)"

    for jd in (utc_to_jd_tdb("1969-07-16T13:32:00Z"), utc_to_jd_tdb("2024-05-03T09:27:00Z")):
        for fn in (
            earth_rotation_matrix,
            moon_rotation_matrix,
            mars_rotation_matrix,
            venus_rotation_matrix,
            mercury_rotation_matrix,
        ):
            rot = fn(jd)
            assert float(np.linalg.norm(rot.T @ rot - np.eye(3))) < 1e-14
    print("[PASS] Offline time_frames (1957-2026+ Delta-T, IERS leap seconds, rotation matrices)")


def check_all_pines_gravity() -> None:
    grav_dir = ROOT / "data" / "gravity"
    specs = [
        ("earth_gravity.json", R_EARTH + 500.0),
        ("moon_gravity.json", R_MOON + 100.0),
        ("mars_gravity.json", R_MARS + 300.0),
        ("venus_gravity.json", R_VENUS + 300.0),
        ("mercury_gravity.json", R_MERCURY + 250.0),
    ]
    for fname, r_base in specs:
        grav = SphericalHarmonicsGravity.from_json(grav_dir / fname)
        h = max(1e-4, 2e-7 * r_base)  # km; optimal float64 central-diff step for low-J2 bodies like Venus
        for tag, pt in (
            ("general", np.array([0.62 * r_base, -0.49 * r_base, 0.71 * r_base])),
            ("north_pole", np.array([0.0, 0.0, r_base])),
            ("south_pole", np.array([0.0, 0.0, -r_base])),
        ):
            _, a_ana = grav.potential_and_accel_perturbation(pt, adaptive=False)
            assert np.all(np.isfinite(a_ana)), f"{fname} {tag} non-finite"
            a_fd = np.zeros(3)
            for i in range(3):
                dp = np.zeros(3)
                dp[i] = h
                u_p, _ = grav.potential_and_accel_perturbation(pt + dp, adaptive=False)
                u_m, _ = grav.potential_and_accel_perturbation(pt - dp, adaptive=False)
                a_fd[i] = (u_p - u_m) / (2.0 * h)
            rel_err = float(np.linalg.norm(a_ana - a_fd) / max(np.linalg.norm(a_ana), 1e-18))
            assert rel_err < 1e-8, f"{fname} {tag} rel_err={rel_err:.3e}"
        print(f"[PASS] Pines gradient {fname} (general + poles < 1e-8)")


def check_review_regressions() -> None:
    """Regression suite for HPOP-C1/C2/C3 & HPOP-H1/H3/H4/H8 fixes."""
    import math

    # HPOP-C2: 0-100 km Earth/Venus atmospheres + smooth C1 upper-boundary tapers
    rho_e0 = exponential_atmosphere_density(0.0)
    rho_e50 = exponential_atmosphere_density(50.0)
    rho_e950 = exponential_atmosphere_density(950.0)
    rho_e999 = exponential_atmosphere_density(999.0)
    assert abs(rho_e0 - 1.225) < 1e-3, f"Earth sea-level rho={rho_e0}"
    assert rho_e50 > 5e-4, f"Earth 50 km rho too low: {rho_e50}"
    assert 0.0 < rho_e999 < 0.01 * rho_e950, f"Earth C1 taper failed: {rho_e999} vs {rho_e950}"
    assert exponential_atmosphere_density(1000.0) == 0.0

    rho_v0 = venus_atmosphere_density(0.0)
    rho_v50 = venus_atmosphere_density(50.0)
    assert abs(rho_v0 - 65.0) < 0.5, f"Venus surface rho={rho_v0}"
    assert rho_v50 > 1.0, f"Venus 50 km rho too low: {rho_v50}"
    assert venus_atmosphere_density(250.0) == 0.0
    assert mars_atmosphere_density(300.0) == 0.0

    # Shadow zero-separation guard
    nu_zero = conical_shadow_factor(np.array([1000.0, 0.0, 0.0]), np.array([1.5e8, 0.0, 0.0]), R_EARTH)
    assert 0.0 <= nu_zero <= 1.0

    # HPOP-C3: b_plane_params incoming asymptote for e < sqrt(2) (e = 1.2)
    e_test = 1.2
    rp = R_MOON + 100.0
    a = -rp / (e_test - 1.0)
    v_inf = math.sqrt(-GM_MOON / a)
    p = rp * (1.0 + e_test)
    # Place spacecraft on incoming leg at true anomaly nu = -110 deg
    nu = math.radians(-110.0)
    r_mag = p / (1.0 + e_test * math.cos(nu))
    r_in = np.array([r_mag * math.cos(nu), r_mag * math.sin(nu), 0.0])
    fac = math.sqrt(GM_MOON / p)
    v_in = np.array([-fac * math.sin(nu), fac * (e_test + math.cos(nu)), 0.0])
    bp = b_plane_params(r_in, v_in, GM_MOON)
    b_expected = abs(a) * math.sqrt(e_test * e_test - 1.0)
    assert abs(bp["b_mag_km"] - b_expected) < 1e-6, f"b_mag={bp['b_mag_km']} vs {b_expected}"
    assert abs(math.hypot(bp["b_t_km"], bp["b_r_km"]) - b_expected) < 1e-6
    assert bp["b_t_km"] > 0.0, f"Unexpected b_t sign for prograde equatorial hyperbola: {bp['b_t_km']}"

    # HPOP-H1: Unconditional Brillouin-sphere guard (adaptive=False)
    grav_dir = ROOT / "data" / "gravity"
    grav_moon = SphericalHarmonicsGravity.from_json(grav_dir / "moon_gravity.json")
    u_in, a_in = grav_moon.potential_and_accel_perturbation(np.array([0.5 * R_MOON, 0.0, 0.0]), adaptive=False)
    assert u_in == 0.0 and float(np.linalg.norm(a_in)) == 0.0

    # HPOP-H3: build_earth_hyperbolic_departure_state respects inc_deg
    v_inf_vec = np.array([2.5, 1.5, 0.5])  # dec ~ 9.7 deg
    r_p, v_p = build_earth_hyperbolic_departure_state(v_inf_vec, hp_km=200.0, inc_deg=51.6)
    coe = rv_to_coe(r_p, v_p, GM_EARTH)
    assert abs(coe["inc_deg"] - 51.6) < 1e-5, f"Departure inc={coe['inc_deg']:.4f} vs 51.6"

    # HPOP-H4: solve_lambert_universal singular 0-deg guard & round-trip
    r1 = np.array([1.496e8, 0.0, 0.0])
    try:
        solve_lambert_universal(r1, r1.copy(), 100.0 * 86400.0, mu=GM_SUN)
        raise AssertionError("Expected ValueError for 0-deg Lambert transfer")
    except ValueError:
        pass
    r2 = np.array([-1.0e8, 1.8e8, 0.1e8])
    v1_l, v2_l = solve_lambert_universal(r1, r2, 180.0 * 86400.0, mu=GM_SUN)
    assert np.all(np.isfinite(v1_l)) and np.all(np.isfinite(v2_l))

    # HPOP-H8: Unknown central_body raises ValueError
    fm_bad = HPOPForceModel(None, None, None, force_config=ForceModelConfig(central_body="jupiter"))
    try:
        fm_bad.acceleration(2460000.5, np.array([1e5, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
        raise AssertionError("Expected ValueError for unknown central_body='jupiter'")
    except ValueError:
        pass
    print("[PASS] Review regressions (HPOP-C2/C3, H1/H3/H4/H8, shadow & C1 tapers)")


def main() -> None:
    check_time_frames()
    check_all_pines_gravity()
    check_review_regressions()
    print("ALL OFFLINE CORE CHECKS PASSED.")


if __name__ == "__main__":
    main()
