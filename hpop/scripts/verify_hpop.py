"""Physics and numerical validation suite for the unified Lunar HPOP."""

from __future__ import annotations

import pathlib
import numpy as np

from lunar_hpop.constants import GM_EARTH, GM_MARS, R_EARTH, R_MARS, R_MERCURY, R_MOON, R_VENUS
from lunar_hpop.elements import rv_to_coe
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import (
    ForceModelConfig,
    HPOPForceModel,
    SpacecraftConfig,
    conical_shadow_factor,
    exponential_atmosphere_density,
    mars_atmosphere_density,
)
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.propagator import HPOPPropagator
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

ROOT = pathlib.Path(__file__).resolve().parents[1]


def check_de440(ephem: DE440Ephemeris) -> None:
    jd = utc_to_jd_tdb("2024-05-03T09:27:00Z")
    r_m, v_m = ephem.moon_geocentric_state(jd)
    r_s, _ = ephem.sun_geocentric_state(jd)
    d_m = float(np.linalg.norm(r_m))
    d_s = float(np.linalg.norm(r_s))
    v_m_mag = float(np.linalg.norm(v_m))
    assert 356000.0 <= d_m <= 407000.0, f"Unexpected Moon distance: {d_m}"
    assert 1.47e8 <= d_s <= 1.53e8, f"Unexpected Sun distance: {d_s}"
    assert 0.9 <= v_m_mag <= 1.15, f"Unexpected Moon speed: {v_m_mag}"
    print(f"[PASS] DE440s sanity: d_Moon={d_m:.2f} km, v_Moon={v_m_mag:.4f} km/s, d_Sun={d_s/1e6:.3f}M km")


def check_pines_gradient(grav: SphericalHarmonicsGravity, label: str, r_base: float) -> None:
    pts = [
        ("general", np.array([0.62 * r_base, -0.49 * r_base, 0.71 * r_base])),
        ("north_pole", np.array([0.0, 0.0, r_base])),
        ("south_pole", np.array([0.0, 0.0, -r_base])),
    ]
    h = max(1e-4, 2e-7 * r_base)  # km; optimal float64 central-diff step for low-J2 bodies like Venus
    for tag, pt in pts:
        _, a_ana = grav.potential_and_accel_perturbation(pt, adaptive=False)
        assert np.all(np.isfinite(a_ana)), f"{label} {tag} non-finite!"
        a_fd = np.zeros(3)
        for i in range(3):
            dp = np.zeros(3)
            dp[i] = h
            u_plus, _ = grav.potential_and_accel_perturbation(pt + dp, adaptive=False)
            u_minus, _ = grav.potential_and_accel_perturbation(pt - dp, adaptive=False)
            a_fd[i] = (u_plus - u_minus) / (2.0 * h)
        rel_err = float(np.linalg.norm(a_ana - a_fd) / max(np.linalg.norm(a_ana), 1e-18))
        assert rel_err < 1e-8, f"{label} {tag} gradient error {rel_err:.3e}"
        print(f"[PASS] Pines gradient {label} ({tag}): rel_err={rel_err:.3e}")


def check_two_body_conservation(ephem: DE440Ephemeris, eg: SphericalHarmonicsGravity, mg: SphericalHarmonicsGravity) -> None:
    cfg = ForceModelConfig(
        use_earth_harmonics=False,
        use_moon=False,
        use_moon_harmonics=False,
        use_sun_and_planets=False,
        use_srp=False,
        use_drag=False,
        use_relativity=False,
    )
    fm = HPOPForceModel(ephem, eg, mg, SpacecraftConfig(), cfg)
    prop = HPOPPropagator(fm)
    jd0 = utc_to_jd_tdb("2020-11-23T20:30:00Z")
    r0 = np.array([6578.137, 0.0, 0.0])
    v0 = np.array([0.0, 10.89, 0.0])
    coe0 = rv_to_coe(r0, v0, GM_EARTH)
    seg = prop.propagate(jd0, r0, v0, 10.0 * 86400.0, rtol=1e-12, atol=1e-12, dense_step_s=3600.0)
    coe1 = rv_to_coe(seg.final_r, seg.final_v, GM_EARTH)
    dE = abs((coe1["energy_km2_s2"] - coe0["energy_km2_s2"]) / coe0["energy_km2_s2"])
    dh = abs((coe1["h_km2_s"] - coe0["h_km2_s"]) / coe0["h_km2_s"])
    assert dE < 1e-11 and dh < 1e-11, f"Two-body drift dE={dE:.3e}, dh={dh:.3e}"
    print(f"[PASS] 2-body conservation (10 d): |dE/E|={dE:.3e}, |dh/h|={dh:.3e}")


def check_full_hpop_reversibility(ephem: DE440Ephemeris, eg: SphericalHarmonicsGravity, mg: SphericalHarmonicsGravity) -> None:
    dt = 5.0 * 86400.0
    jd0 = utc_to_jd_tdb("2024-05-03T09:27:00Z")

    # 1. Sunlit cislunar arc with FULL force model (Earth 8x8 + Moon 8x8 + N-body + SRP + 1PN)
    cfg_full = ForceModelConfig(
        earth_degree=8,
        moon_degree=8,
        use_earth_harmonics=True,
        use_moon=True,
        use_moon_harmonics=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_drag=False,
        use_relativity=True,
        adaptive_harmonics=False,
    )
    prop_full = HPOPPropagator(HPOPForceModel(ephem, eg, mg, SpacecraftConfig(mass_kg=2400.0, area_m2=15.0), cfg_full))
    r_sunlit = np.array([150000.0, 50000.0, 80000.0])
    v_sunlit = np.array([-0.5, 1.4, 0.3])
    fwd_s = prop_full.propagate(jd0, r_sunlit, v_sunlit, dt, rtol=1e-12, atol=1e-13, dense_step_s=1800.0)
    bwd_s = prop_full.propagate(fwd_s.final_jd, fwd_s.final_r, fwd_s.final_v, -dt, rtol=1e-12, atol=1e-13, dense_step_s=1800.0)
    pos_err_s = float(np.linalg.norm(bwd_s.final_r - r_sunlit))
    vel_err_s = float(np.linalg.norm(bwd_s.final_v - v_sunlit))
    assert pos_err_s < 1e-4 and vel_err_s < 1e-7, f"Sunlit reversibility err pos={pos_err_s:.3e}, vel={vel_err_s:.3e}"
    print(f"[PASS] Full-HPOP 5-day sunlit reversibility: pos_err={pos_err_s:.3e} km, vel_err={vel_err_s:.3e} km/s")

    # 2. Low-perigee eccentric arc crossing Earth umbra/penumbra (validates shadow-crossing robustness < 50 m)
    r_ecl = np.array([6580.0, 1200.0, 500.0])
    v_ecl = np.array([-1.5, 10.4, 2.2])
    fwd_e = prop_full.propagate(jd0, r_ecl, v_ecl, dt, rtol=1e-12, atol=1e-13, dense_step_s=1800.0)
    bwd_e = prop_full.propagate(fwd_e.final_jd, fwd_e.final_r, fwd_e.final_v, -dt, rtol=1e-12, atol=1e-13, dense_step_s=1800.0)
    pos_err_e = float(np.linalg.norm(bwd_e.final_r - r_ecl))
    vel_err_e = float(np.linalg.norm(bwd_e.final_v - v_ecl))
    assert pos_err_e < 5e-2, f"Eclipse-crossing reversibility err pos={pos_err_e:.3e} km"
    print(f"[PASS] Full-HPOP 5-day eclipse-crossing reversibility: pos_err={pos_err_e:.3e} km, vel_err={vel_err_e:.3e} km/s")


def check_shadow_and_drag() -> None:
    r_sun = np.array([1.496e8, 0.0, 0.0])
    nu_umbra = conical_shadow_factor(np.array([-10000.0, 0.0, 0.0]), r_sun, R_EARTH)
    nu_lit = conical_shadow_factor(np.array([10000.0, 0.0, 0.0]), r_sun, R_EARTH)
    nu_pen = conical_shadow_factor(np.array([-10000.0, R_EARTH + 40.0, 0.0]), r_sun, R_EARTH)
    assert nu_umbra == 0.0, f"Expected umbra 0.0, got {nu_umbra}"
    assert nu_lit == 1.0, f"Expected lit 1.0, got {nu_lit}"
    assert 0.0 < nu_pen < 1.0, f"Expected penumbra (0,1), got {nu_pen}"
    rho_200 = exponential_atmosphere_density(200.0)
    rho_1200 = exponential_atmosphere_density(1200.0)
    assert rho_200 > 1e-10 and rho_1200 == 0.0
    print(f"[PASS] Shadow & drag checks: nu_umbra={nu_umbra}, nu_pen={nu_pen:.4f}, nu_lit={nu_lit}, rho200={rho_200:.3e}")


def check_mars_and_interplanetary(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    mars_g: SphericalHarmonicsGravity,
) -> None:
    jd = utc_to_jd_tdb("2021-02-10T11:52:00Z")
    r_mh, v_mh = ephem.mars_heliocentric_state(jd)
    r_eh, v_eh = ephem.earth_heliocentric_state(jd)
    d_mars_sun = float(np.linalg.norm(r_mh))
    d_earth_sun = float(np.linalg.norm(r_eh))
    assert 2.0e8 <= d_mars_sun <= 2.6e8, f"Unexpected Mars-Sun distance: {d_mars_sun}"
    assert 1.45e8 <= d_earth_sun <= 1.55e8, f"Unexpected Earth-Sun distance: {d_earth_sun}"

    rot_m = mars_rotation_matrix(jd)
    ortho_err = float(np.linalg.norm(rot_m.T @ rot_m - np.eye(3)))
    assert ortho_err < 1e-14, f"Mars rotation matrix orthogonality err={ortho_err}"

    check_pines_gradient(mars_g, "Mars_GMM3_8x8", R_MARS + 300.0)

    # Mars-centered 5-day reversibility with full Mars 8x8 + N-body + SRP + 1PN
    cfg_m = ForceModelConfig(
        central_body="mars",
        mars_degree=8,
        use_mars_harmonics=True,
        use_sun_and_planets=True,
        use_srp=True,
        use_mars_drag=False,
        use_relativity=True,
        adaptive_harmonics=False,
    )
    fm_m = HPOPForceModel(ephem, eg, mg, SpacecraftConfig(mass_kg=3000.0, area_m2=18.0), cfg_m, mars_gravity=mars_g)
    prop_m = HPOPPropagator(fm_m)
    r0 = np.array([R_MARS + 400.0, 0.0, 0.0])
    v0 = np.array([0.0, 4.15, 0.4])
    dt = 2.0 * 86400.0
    fwd = prop_m.propagate(jd, r0, v0, dt, rtol=1e-12, atol=1e-12, dense_step_s=1800.0)
    bwd = prop_m.propagate(fwd.final_jd, fwd.final_r, fwd.final_v, -dt, rtol=1e-12, atol=1e-12, dense_step_s=1800.0)
    pos_err = float(np.linalg.norm(bwd.final_r - r0))
    assert pos_err < 5e-2, f"Mars-centered reversibility err={pos_err:.3e} km"
    rho_m100 = mars_atmosphere_density(100.0)
    assert rho_m100 > 1e-8 and mars_atmosphere_density(350.0) == 0.0
    print(
        f"[PASS] Mars & Interplanetary checks: d_MarsSun={d_mars_sun/1e6:.2f}M km, "
        f"MCI 2-day rev_err={pos_err:.3e} km, rho_Mars(100km)={rho_m100:.3e}"
    )


def check_historical_time_frames() -> None:
    """Validate 1957–2026+ historical Delta-T, IERS leap seconds, round-trip UTC, and rotation matrices."""
    # Exact IERS Bulletin C leap seconds (1972–2026)
    assert tai_minus_utc(parse_utc("1972-03-03T01:49:04Z")) == 10.0
    assert tai_minus_utc(parse_utc("1977-09-05T12:56:00Z")) == 16.0
    assert tai_minus_utc(parse_utc("1985-07-02T11:23:00Z")) == 23.0
    assert tai_minus_utc(parse_utc("1988-01-01T00:00:00Z")) == 24.0
    assert tai_minus_utc(parse_utc("2024-05-03T09:27:00Z")) == 37.0

    # Historical reference JD_TDB checks (Luna 1, Apollo 11, Pioneer 10, Voyager 1)
    ref_cases = [
        ("Luna 1 (1959)", "1959-01-02T16:41:21Z", 2436571.195760, 1e-5),
        ("Apollo 11 (1969)", "1969-07-16T13:32:00Z", 2440419.064349, 1e-5),
        ("Pioneer 10 (1972)", "1972-03-03T01:49:04Z", 2441379.576229, 2e-6),
        ("Voyager 1 (1977)", "1977-09-05T12:56:00Z", 2443392.039447, 2e-6),
    ]
    for label, iso, expected_jd, tol in ref_cases:
        jd = utc_to_jd_tdb(iso)
        err = abs(jd - expected_jd)
        assert err < tol, f"{label}: JD_TDB={jd:.6f}, expected={expected_jd:.6f} (err={err:.2e})"

    # Round-trip UTC <-> JD_TDB including 5 s after a historical leap-second boundary
    rt_epochs = [
        "1959-01-02T16:41:21.000Z",
        "1969-07-16T13:32:00.000Z",
        "1972-07-01T00:00:05.000Z",
        "1977-09-05T12:56:00.000Z",
        "2024-05-03T09:27:00.000Z",
    ]
    for iso in rt_epochs:
        back = jd_tdb_to_utc_iso(utc_to_jd_tdb(iso))
        dt_err = abs((parse_utc(back) - parse_utc(iso)).total_seconds())
        assert dt_err < 0.005, f"Round-trip UTC failed for {iso}: got {back} (err={dt_err:.4f}s)"

    # Rotation matrix orthogonality across historical & modern epochs
    for jd_test in (utc_to_jd_tdb("1969-07-16T13:32:00Z"), utc_to_jd_tdb("2024-05-03T09:27:00Z")):
        for name, fn in (
            ("Earth", earth_rotation_matrix),
            ("Moon", moon_rotation_matrix),
            ("Mars", mars_rotation_matrix),
            ("Venus", venus_rotation_matrix),
            ("Mercury", mercury_rotation_matrix),
        ):
            rot = fn(jd_test)
            ortho_err = float(np.linalg.norm(rot.T @ rot - np.eye(3)))
            assert ortho_err < 1e-14, f"{name} rotation orthogonality err={ortho_err:.3e}"
    print("[PASS] Historical time frames (1959/1969/1972/1977), leap-second round-trips & planetary rotation matrices")


def check_venus_and_mercury(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    venus_g: SphericalHarmonicsGravity | None,
    mercury_g: SphericalHarmonicsGravity | None,
) -> None:
    if venus_g is not None:
        check_pines_gradient(venus_g, "Venus_MGNP180U_6x6", R_VENUS + 300.0)
        jd_v = utc_to_jd_tdb("1990-08-15T00:00:00Z")
        cfg_v = ForceModelConfig(
            central_body="venus",
            venus_degree=6,
            use_venus_harmonics=True,
            use_sun_and_planets=True,
            use_srp=True,
            use_venus_drag=False,
            use_relativity=True,
            adaptive_harmonics=False,
        )
        fm_v = HPOPForceModel(ephem, eg, mg, SpacecraftConfig(mass_kg=1035.0, area_m2=12.0), cfg_v, venus_gravity=venus_g)
        prop_v = HPOPPropagator(fm_v)
        r0_v = np.array([R_VENUS + 350.0, 0.0, 0.0])
        v0_v = np.array([0.0, 7.15, 0.5])
        dt = 2.0 * 86400.0
        fwd_v = prop_v.propagate(jd_v, r0_v, v0_v, dt, rtol=1e-12, atol=1e-12, dense_step_s=1800.0)
        bwd_v = prop_v.propagate(fwd_v.final_jd, fwd_v.final_r, fwd_v.final_v, -dt, rtol=1e-12, atol=1e-12, dense_step_s=1800.0)
        pos_err_v = float(np.linalg.norm(bwd_v.final_r - r0_v))
        assert pos_err_v < 5e-2, f"Venus-centered reversibility err={pos_err_v:.3e} km"
        print(f"[PASS] Venus MGNP180U 6x6 VCI 2-day reversibility: pos_err={pos_err_v:.3e} km")

    if mercury_g is not None:
        check_pines_gradient(mercury_g, "Mercury_HgM008_6x6", R_MERCURY + 250.0)
        jd_me = utc_to_jd_tdb("2011-03-20T00:00:00Z")
        cfg_me = ForceModelConfig(
            central_body="mercury",
            mercury_degree=6,
            use_mercury_harmonics=True,
            use_sun_and_planets=True,
            use_srp=True,
            use_relativity=True,
            adaptive_harmonics=False,
        )
        fm_me = HPOPForceModel(ephem, eg, mg, SpacecraftConfig(mass_kg=513.0, area_m2=6.0), cfg_me, mercury_gravity=mercury_g)
        prop_me = HPOPPropagator(fm_me)
        r0_me = np.array([R_MERCURY + 300.0, 0.0, 0.0])
        v0_me = np.array([0.0, 2.85, 0.35])
        dt = 2.0 * 86400.0
        fwd_me = prop_me.propagate(jd_me, r0_me, v0_me, dt, rtol=1e-12, atol=1e-12, dense_step_s=1800.0)
        bwd_me = prop_me.propagate(fwd_me.final_jd, fwd_me.final_r, fwd_me.final_v, -dt, rtol=1e-12, atol=1e-12, dense_step_s=1800.0)
        pos_err_me = float(np.linalg.norm(bwd_me.final_r - r0_me))
        assert pos_err_me < 5e-2, f"Mercury-centered reversibility err={pos_err_me:.3e} km"
        print(f"[PASS] Mercury HgM008 6x6 MeCI 2-day reversibility: pos_err={pos_err_me:.3e} km")


def main() -> None:
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    mars_grav_path = ROOT / "data" / "gravity" / "mars_gravity.json"
    mars_g = SphericalHarmonicsGravity.from_json(mars_grav_path) if mars_grav_path.exists() else None
    venus_grav_path = ROOT / "data" / "gravity" / "venus_gravity.json"
    venus_g = SphericalHarmonicsGravity.from_json(venus_grav_path) if venus_grav_path.exists() else None
    mercury_grav_path = ROOT / "data" / "gravity" / "mercury_gravity.json"
    mercury_g = SphericalHarmonicsGravity.from_json(mercury_grav_path) if mercury_grav_path.exists() else None
    try:
        check_historical_time_frames()
        check_de440(ephem)
        check_pines_gradient(eg, "Earth_8x8", R_EARTH + 500.0)
        check_pines_gradient(mg, "Moon_8x8", R_MOON + 100.0)
        check_two_body_conservation(ephem, eg, mg)
        check_full_hpop_reversibility(ephem, eg, mg)
        check_shadow_and_drag()
        if mars_g is not None:
            check_mars_and_interplanetary(ephem, eg, mg, mars_g)
        check_venus_and_mercury(ephem, eg, mg, venus_g, mercury_g)
        print("ALL HPOP PHYSICS & NUMERICAL CHECKS PASSED.")
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
