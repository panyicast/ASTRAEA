"""Unit tests for thread-safe Pines gravity, C1 blending, shadow, and oblate drag."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import unittest
import numpy as np

from lunar_hpop.constants import F_EARTH, F_MARS, GM_EARTH, R_EARTH, R_MARS
from lunar_hpop.forces import conical_shadow_factor, exponential_atmosphere_density, mars_atmosphere_density
from lunar_hpop.gravity import SphericalHarmonicsGravity


def _make_test_gravity() -> SphericalHarmonicsGravity:
    c = np.zeros((5, 5), dtype=float)
    s = np.zeros((5, 5), dtype=float)
    c[2, 0] = -4.84165e-4
    c[2, 2] = 2.439e-6
    s[2, 2] = -1.400e-6
    c[3, 0] = 9.571e-7
    c[4, 0] = 5.399e-7
    return SphericalHarmonicsGravity(GM_EARTH, R_EARTH, c, s, 4)


class TestGravityAndForces(unittest.TestCase):
    def test_pines_gradient_and_pole_safety(self) -> None:
        g = _make_test_gravity()
        eps = 1e-3
        for pos in (
            np.array([7000.0, 1200.0, 2300.0]),
            np.array([0.0, 0.0, 7200.0]),
            np.array([0.0, 0.0, -7200.0]),
        ):
            _, acc = g.potential_and_accel_perturbation(pos, adaptive=False)
            self.assertTrue(np.all(np.isfinite(acc)))
            grad = np.zeros(3, dtype=float)
            for i in range(3):
                dp = np.zeros(3, dtype=float)
                dp[i] = eps
                up, _ = g.potential_and_accel_perturbation(pos + dp, adaptive=False)
                um, _ = g.potential_and_accel_perturbation(pos - dp, adaptive=False)
                grad[i] = (up - um) / (2.0 * eps)
            rel_err = float(np.linalg.norm(acc - grad) / np.linalg.norm(grad))
            self.assertLess(rel_err, 1e-8)

    def test_pines_thread_safety(self) -> None:
        g = _make_test_gravity()
        pos = np.array([7000.0, 1200.0, 2300.0])
        ref = g.accel_perturbation(pos)
        with ThreadPoolExecutor(max_workers=8) as pool:
            results = list(pool.map(lambda _: g.accel_perturbation(pos), range(64)))
        for res in results:
            np.testing.assert_array_equal(res, ref)

    def test_pines_c1_smooth_fade_boundaries(self) -> None:
        g = _make_test_gravity()
        a1 = g.accel_perturbation(np.array([11.999 * R_EARTH, 0.0, 0.0]), adaptive=True)
        a2 = g.accel_perturbation(np.array([12.001 * R_EARTH, 0.0, 0.0]), adaptive=True)
        self.assertLess(float(np.linalg.norm(a1 - a2)), 1e-11)

        a3 = g.accel_perturbation(np.array([29.999 * R_EARTH, 0.0, 0.0]), adaptive=True)
        a4 = g.accel_perturbation(np.array([30.001 * R_EARTH, 0.0, 0.0]), adaptive=True)
        self.assertLess(float(np.linalg.norm(a3 - a4)), 1e-12)
        self.assertEqual(float(np.linalg.norm(a4)), 0.0)

    def test_flattening_and_atmosphere_sanity(self) -> None:
        self.assertAlmostEqual(R_EARTH * (1.0 - F_EARTH), 6356.7514, places=2)
        self.assertAlmostEqual(R_MARS * (1.0 - F_MARS), 3376.20, places=2)
        self.assertGreater(exponential_atmosphere_density(200.0), 0.0)
        self.assertEqual(exponential_atmosphere_density(1200.0), 0.0)
        self.assertGreater(mars_atmosphere_density(100.0), 0.0)
        self.assertEqual(mars_atmosphere_density(350.0), 0.0)

    def test_conical_shadow_factor(self) -> None:
        sun_pos = np.array([1.496e8, 0.0, 0.0])
        self.assertEqual(conical_shadow_factor(np.array([7000.0, 0.0, 0.0]), sun_pos, R_EARTH), 1.0)
        self.assertEqual(conical_shadow_factor(np.array([-7000.0, 0.0, 0.0]), sun_pos, R_EARTH), 0.0)


if __name__ == "__main__":
    unittest.main()
