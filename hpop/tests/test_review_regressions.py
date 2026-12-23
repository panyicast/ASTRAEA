"""Regression unit tests for code-review fixes:
1. DE440Ephemeris atomic snapshot cache & preload_helio_window() clamping.
2. HPOPPropagator finite-burn dry-mass guard & forwarding in centered helpers.
3. webui/serve.py NoCacheHTTPRequestHandler._is_forbidden_path() boundaries.
"""

from __future__ import annotations

import concurrent.futures
import importlib.util
import pathlib
import threading
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import SpacecraftConfig
from lunar_hpop.propagator import HPOPPropagator, PropagationSegment


class _FakeSegment:
    """Minimal SPK-like segment returning smooth linear trajectories."""

    def __init__(self, offset: float, start_jd: float = 2450000.0, end_jd: float = 2460000.0) -> None:
        self.offset = offset
        self.start_jd = start_jd
        self.end_jd = end_jd

    def compute(self, jd_grid: np.ndarray) -> np.ndarray:
        t = np.asarray(jd_grid, dtype=float) - 2455000.0
        return np.vstack((
            self.offset + 10.0 * t,
            2.0 * self.offset + 5.0 * t,
            -0.5 * self.offset + t,
        ))


def _make_fake_ephem(start_jd: float = 2450000.0, end_jd: float = 2460000.0) -> DE440Ephemeris:
    ephem = DE440Ephemeris.__new__(DE440Ephemeris)
    ephem._s03 = _FakeSegment(1000.0, start_jd, end_jd)
    ephem._s3_399 = _FakeSegment(10.0, start_jd, end_jd)
    ephem._s3_301 = _FakeSegment(384400.0, start_jd, end_jd)
    ephem._s0_10 = _FakeSegment(0.0, start_jd, end_jd)
    ephem._s0_1 = _FakeSegment(57.9e6, start_jd, end_jd)
    ephem._s0_2 = _FakeSegment(108.2e6, start_jd, end_jd)
    ephem._s0_4 = _FakeSegment(227.9e6, start_jd, end_jd)
    ephem._s0_5 = _FakeSegment(778.5e6, start_jd, end_jd)
    ephem._s0_6 = _FakeSegment(1433.5e6, start_jd, end_jd)
    ephem._s0_7 = _FakeSegment(2872.5e6, start_jd, end_jd)
    ephem._s0_8 = _FakeSegment(4495.1e6, start_jd, end_jd)
    ephem._c_dt = 0.5
    ephem._c_inv_dt = 1.0 / ephem._c_dt
    ephem._c_snap = None
    ephem._default_h_dt = 1.0
    ephem._h_snap = None
    ephem._lock = threading.Lock()
    ephem._spk_jd_min = start_jd
    ephem._spk_jd_max = end_jd
    return ephem


def _load_serve_handler():
    serve_path = pathlib.Path(__file__).resolve().parents[2] / "webui" / "serve.py"
    spec = importlib.util.spec_from_file_location("webui_serve_test", serve_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.NoCacheHTTPRequestHandler


class TestReviewRegressions(unittest.TestCase):
    def test_ephemeris_preload_clamps_to_spk_bounds(self) -> None:
        ephem = _make_fake_ephem(start_jd=2450000.0, end_jd=2451000.0)
        ephem.preload_helio_window(2449000.0, 2452000.0, dt_days=5.0)
        self.assertIsNotNone(ephem._h_snap)
        jd0, jd1 = ephem._h_snap[0], ephem._h_snap[1]
        self.assertGreaterEqual(jd0, 2450001.0)
        self.assertLessEqual(jd1, 2450999.0)

    def test_ephemeris_atomic_snapshot_concurrent_reads(self) -> None:
        ephem = _make_fake_ephem(start_jd=2450000.0, end_jd=2455000.0)

        def worker(offset_days: float) -> float:
            total = 0.0
            for k in range(20):
                jd = 2451000.0 + offset_days + k * 40.0
                r_geo = ephem.moon_geocentric_pos(jd)
                r_hel, v_hel = ephem.earth_heliocentric_state(jd)
                self.assertEqual(r_geo.shape, (3,))
                self.assertEqual(r_hel.shape, (3,))
                self.assertEqual(v_hel.shape, (3,))
                total += float(np.linalg.norm(r_geo))
            return total

        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            results = list(pool.map(worker, [0.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0]))
        self.assertTrue(all(np.isfinite(val) for val in results))

    def test_finite_burn_rejects_dry_mass_exhaustion(self) -> None:
        fake_fm = SimpleNamespace(
            sc=SpacecraftConfig(mass_kg=100.0, dry_mass_kg=95.0, area_m2=1.0, isp_s=300.0),
            ephem=None,
        )
        prop = HPOPPropagator(fake_fm)
        with self.assertRaises(ValueError):
            prop.propagate_finite_burn(
                jd0_tdb=2460000.0,
                r0_km=np.array([7000.0, 0.0, 0.0]),
                v0_kms=np.array([0.0, 7.5, 0.0]),
                mass0_kg=100.0,
                thrust_n=1000.0,
                isp_s=300.0,
                burn_sec=30.0,
                dry_mass_kg=95.0,
            )

    def test_centered_lunar_brake_forwards_dry_mass(self) -> None:
        sc = SpacecraftConfig(mass_kg=1000.0, dry_mass_kg=642.5, area_m2=2.0, isp_s=310.0)
        fake_ephem = SimpleNamespace(
            moon_geocentric_state=lambda _jd: (np.array([384400.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
        )
        fake_fm = SimpleNamespace(sc=sc, ephem=fake_ephem)
        prop = HPOPPropagator(fake_fm)
        dummy_seg = PropagationSegment(
            phase="burn",
            jd_tdb=np.array([2460000.0, 2460000.01]),
            r_km=np.array([[386400.0, 0.0, 0.0], [386400.0, 10.0, 0.0]]),
            v_kms=np.array([[0.0, 2.0, 0.0], [0.0, 1.9, 0.0]]),
            mass_kg=np.array([1000.0, 960.0]),
        )
        with patch.object(prop, "propagate", return_value=dummy_seg), patch.object(
            prop, "propagate_finite_burn", return_value=dummy_seg
        ) as mock_burn:
            prop.execute_centered_lunar_brake(
                name="LOI-1",
                jd_p=2460000.0,
                r_p=np.array([386400.0, 0.0, 0.0]),
                v_p=np.array([0.0, 2.0, 0.0]),
                mass_kg=1000.0,
                a_target_km=2500.0,
                thrust_n=400.0,
                isp_s=310.0,
                engine_name="Main",
            )
            self.assertEqual(mock_burn.call_args.kwargs.get("dry_mass_kg"), 642.5)

    def test_serve_forbidden_paths(self) -> None:
        handler_cls = _load_serve_handler()

        def is_blocked(path: str) -> bool:
            inst = object.__new__(handler_cls)
            inst.path = path
            return inst._is_forbidden_path()

        for bad in (
            "/.git/config",
            "/.env",
            "/serve.py",
            "/serve.py#x",
            "/serve.py.",
            "/serve.py::$DATA",
            "/build_data.py?foo=1",
            "/foo.pyc",
            "/foo/../.hidden",
            "/a%5c.env",
        ):
            self.assertTrue(is_blocked(bad), f"Expected blocked: {bad}")
        for good in ("/", "/index.html", "/catalog.json?v=1", "/assets/earth.jpg"):
            self.assertFalse(is_blocked(good), f"Expected allowed: {good}")

    def test_lambert_short_arc_and_hyperbolic(self) -> None:
        import math
        from lunar_hpop.constants import GM_SUN
        from lunar_hpop.interplanetary import solve_lambert_universal

        r1 = np.array([1.496e8, 0.0, 0.0])
        ang = math.radians(1.0)
        r2 = np.array([1.496e8 * math.cos(ang), 1.496e8 * math.sin(ang), 0.0])
        v1, v2 = solve_lambert_universal(r1, r2, 86400.0, GM_SUN)
        self.assertTrue(np.all(np.isfinite(v1)) and np.all(np.isfinite(v2)))

        v1h, v2h = solve_lambert_universal(r1, np.array([0.0, 2.279e8, 0.0]), 15.0 * 86400.0, GM_SUN)
        self.assertTrue(np.all(np.isfinite(v1h)) and np.all(np.isfinite(v2h)))
        self.assertGreater(float(np.linalg.norm(v1h)), 40.0)

        with self.assertRaises(ValueError):
            solve_lambert_universal(r1, r2, 0.0, GM_SUN)

    def test_retrograde_equatorial_and_parabolic_elements(self) -> None:
        from lunar_hpop.constants import GM_EARTH
        from lunar_hpop.elements import coe_to_rv, rv_to_coe

        r_eq = np.array([7000.0, 0.0, 0.0])
        v_eq = np.array([0.0, -7.8, 0.0])
        coe = rv_to_coe(r_eq, v_eq, GM_EARTH)
        r_rt, v_rt = coe_to_rv(coe["a_km"], coe["e"], coe["inc_deg"], coe["raan_deg"], coe["argp_deg"], coe["nu_deg"], GM_EARTH)
        self.assertLess(float(np.linalg.norm(r_rt - r_eq)), 1e-6)
        self.assertLess(float(np.linalg.norm(v_rt - v_eq)), 1e-9)

        with self.assertRaises(ValueError):
            coe_to_rv(10000.0, 1.0, 0.0, 0.0, 0.0, 0.0, GM_EARTH)

    def test_leap_second_utc_monotonicity(self) -> None:
        from lunar_hpop.time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb

        jd0 = utc_to_jd_tdb("2016-12-31T23:59:59Z")
        jds = [jd0 + k / 86400.0 for k in np.linspace(0.0, 2.5, 26)]
        utcs = [jd_tdb_to_utc_iso(j) for j in jds]
        self.assertEqual(utcs, sorted(utcs))

    def test_conical_shadow_behind_sun_returns_lit(self) -> None:
        from lunar_hpop.constants import R_EARTH
        from lunar_hpop.forces import conical_shadow_factor

        # Body at origin, Sun at (1e8, 0, 0), spacecraft at (2e8, 0, 0): body is behind Sun relative to SC
        nu = conical_shadow_factor(np.array([2.0e8, 0.0, 0.0]), np.array([1.0e8, 0.0, 0.0]), R_EARTH)
        self.assertEqual(nu, 1.0)

    def test_pines_adaptive_fade_gradient_consistency(self) -> None:
        from lunar_hpop.gravity import SphericalHarmonicsGravity

        grav_path = pathlib.Path(__file__).resolve().parents[1] / "data" / "gravity" / "earth_gravity.json"
        if not grav_path.exists():
            self.skipTest("earth_gravity.json not available")
        grav = SphericalHarmonicsGravity.from_json(grav_path, max_degree=8)
        for mult in (11.0, 28.0):
            r0 = np.array([0.7, 0.4, 0.58])
            r0 = r0 / np.linalg.norm(r0) * (mult * grav.r_ref)
            _, acc = grav.potential_and_accel_perturbation(r0, degree_limit=8, adaptive=True)
            eps = 1e-2
            grad = np.zeros(3, dtype=float)
            for k in range(3):
                dr = np.zeros(3, dtype=float)
                dr[k] = eps
                up, _ = grav.potential_and_accel_perturbation(r0 + dr, degree_limit=8, adaptive=True)
                um, _ = grav.potential_and_accel_perturbation(r0 - dr, degree_limit=8, adaptive=True)
                grad[k] = (up - um) / (2.0 * eps)
            rel_err = float(np.linalg.norm(acc - grad) / max(np.linalg.norm(grad), 1e-18))
            self.assertLess(rel_err, 1e-7, f"Fade-zone grad mismatch at {mult} R_ref: {rel_err}")

    def test_oblate_ellipsoid_polar_drag_altitude(self) -> None:
        from lunar_hpop.constants import R_EARTH
        from lunar_hpop.forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
        from lunar_hpop.time_frames import utc_to_jd_tdb

        sc = SpacecraftConfig(mass_kg=500.0, dry_mass_kg=400.0, area_m2=10.0, cd=2.2)
        cfg = ForceModelConfig(
            use_earth_harmonics=False, use_moon=False, use_moon_harmonics=False,
            use_sun_and_planets=False, use_srp=False, use_drag=True, use_relativity=False,
        )
        fm = HPOPForceModel(None, None, None, sc, cfg)
        jd = utc_to_jd_tdb("2020-01-01T00:00:00Z")
        r_eq = np.array([R_EARTH + 200.0, 0.0, 0.0])
        v_eq = np.array([0.0, 7.78, 0.0])
        r_pole = np.array([0.0, 0.0, R_EARTH + 200.0])
        v_pole = np.array([7.78, 0.0, 0.0])
        # Subtract central gravity to isolate drag magnitude
        a_eq = fm.acceleration(jd, r_eq, v_eq, 500.0)
        a_pole = fm.acceleration(jd, r_pole, v_pole, 500.0)
        drag_eq = float(abs(np.dot(a_eq, v_eq / np.linalg.norm(v_eq))))
        drag_pole = float(abs(np.dot(a_pole, v_pole / np.linalg.norm(v_pole))))
        self.assertGreater(drag_eq, 0.0)
        self.assertGreater(drag_pole, 0.0)
        # At the same geocentric radius, polar altitude is ~21.4 km higher than equatorial -> smaller drag
        self.assertLess(drag_pole, drag_eq * 0.7)

    def test_export_ccsds_oem_splits_on_velocity_jump_and_time_gap(self) -> None:
        import tempfile
        from lunar_hpop.propagator import PropagationSegment, export_ccsds_oem

        seg1 = PropagationSegment(
            phase="coast1",
            jd_tdb=np.array([2451545.0, 2451545.01]),
            r_km=np.array([[7000.0, 0.0, 0.0], [7000.0, 100.0, 0.0]]),
            v_kms=np.array([[0.0, 7.5, 0.0], [0.0, 7.5, 0.0]]),
            mass_kg=np.array([1000.0, 1000.0]),
        )
        # Same epoch & mass, but impulsive dv jump (> 1e-4 km/s)
        seg2 = PropagationSegment(
            phase="coast2",
            jd_tdb=np.array([2451545.01, 2451545.02]),
            r_km=np.array([[7000.0, 100.0, 0.0], [7000.0, 200.0, 0.0]]),
            v_kms=np.array([[0.0, 8.2, 0.0], [0.0, 8.2, 0.0]]),
            mass_kg=np.array([1000.0, 1000.0]),
        )
        # Time gap (> 1e-6 days)
        seg3 = PropagationSegment(
            phase="coast3",
            jd_tdb=np.array([2451545.10, 2451545.11]),
            r_km=np.array([[7000.0, 500.0, 0.0], [7000.0, 600.0, 0.0]]),
            v_kms=np.array([[0.0, 8.2, 0.0], [0.0, 8.2, 0.0]]),
            mass_kg=np.array([1000.0, 1000.0]),
        )
        with tempfile.TemporaryDirectory() as tmp:
            out = pathlib.Path(tmp) / "test.oem"
            export_ccsds_oem([seg1, seg2, seg3], out, object_name="TEST", object_id="2026-001A")
            text = out.read_text(encoding="utf-8")
        self.assertEqual(text.count("META_START"), 3)

    def test_astro_js_time_frames_parity(self) -> None:
        import re
        from lunar_hpop.time_frames import _HISTORICAL_DELTA_T_KNOTS, _LEAP_SECOND_EPOCHS

        astro_path = pathlib.Path(__file__).resolve().parents[2] / "webui" / "astro.js"
        if not astro_path.is_file():
            self.skipTest("webui/astro.js not available")
        text = astro_path.read_text(encoding="utf-8")

        m_ls = re.search(r"LEAP_SECOND_JD_EPOCHS\s*=\s*\[(.*?)\];", text, re.S)
        self.assertIsNotNone(m_ls)
        js_ls = [
            (int(y), int(m) + 1, int(d), int(ls))
            for y, m, d, ls in re.findall(r"Date\.UTC\((\d+),\s*(\d+),\s*(\d+)\)[^,]*,\s*(\d+)", m_ls.group(1))
        ]
        py_ls = [(dt.year, dt.month, dt.day, ls) for dt, ls in _LEAP_SECOND_EPOCHS]
        self.assertEqual(js_ls, py_ls)

        m_dt = re.search(r"HISTORICAL_DELTA_T_KNOTS\s*=\s*\[(.*?)\];", text, re.S)
        self.assertIsNotNone(m_dt)
        js_dt = [(float(y), float(v)) for y, v in re.findall(r"\[\s*([0-9.]+)\s*,\s*([0-9.]+)\s*\]", m_dt.group(1))]
        self.assertEqual(js_dt, list(_HISTORICAL_DELTA_T_KNOTS))


if __name__ == "__main__":
    unittest.main()
