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

        for bad in ("/.git/config", "/.env", "/serve.py", "/foo.pyc", "/foo/../.hidden", "/a%5c.env"):
            self.assertTrue(is_blocked(bad), f"Expected blocked: {bad}")
        for good in ("/", "/index.html", "/catalog.json?v=1", "/assets/earth.jpg"):
            self.assertFalse(is_blocked(good), f"Expected allowed: {good}")


if __name__ == "__main__":
    unittest.main()
