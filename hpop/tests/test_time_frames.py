"""Unit tests for historical time frames, leap seconds, and rotation matrices."""

from __future__ import annotations

import unittest
import numpy as np

from lunar_hpop.constants import SECONDS_PER_DAY
from lunar_hpop.time_frames import (
    earth_rotation_matrix,
    jd_tdb_to_utc_iso,
    mars_rotation_matrix,
    mercury_rotation_matrix,
    moon_rotation_matrix,
    utc_to_jd_tdb,
    venus_rotation_matrix,
    vnb_frame,
)


class TestTimeFrames(unittest.TestCase):
    def test_historical_utc_tdb_round_trips(self) -> None:
        epochs = [
            "1959-01-02T16:41:21.000Z",
            "1969-07-16T13:32:00.000Z",
            "1972-03-03T01:49:04.000Z",
            "1977-09-05T12:56:00.000Z",
            "2000-01-01T12:00:00.000Z",
            "2017-01-01T00:00:00.000Z",
            "2026-04-01T00:00:00.000Z",
        ]
        for ep in epochs:
            jd = utc_to_jd_tdb(ep)
            back = jd_tdb_to_utc_iso(jd)
            dt_s = abs(utc_to_jd_tdb(back) - jd) * SECONDS_PER_DAY
            self.assertLess(dt_s, 1e-2, f"Round-trip drift {dt_s}s for {ep}: got {back}")

    def test_rotation_matrices_orthonormal(self) -> None:
        jd = utc_to_jd_tdb("2024-06-01T00:00:00Z")
        for fn in (
            earth_rotation_matrix,
            moon_rotation_matrix,
            mars_rotation_matrix,
            venus_rotation_matrix,
            mercury_rotation_matrix,
        ):
            mat = fn(jd)
            self.assertEqual(mat.shape, (3, 3))
            np.testing.assert_allclose(mat @ mat.T, np.eye(3), atol=1e-12)
            self.assertAlmostEqual(float(np.linalg.det(mat)), 1.0, places=12)

    def test_vnb_frame_orthonormal(self) -> None:
        r = np.array([7000.0, 1200.0, -500.0])
        v = np.array([-1.2, 7.4, 0.9])
        rot = vnb_frame(r, v)
        np.testing.assert_allclose(rot @ rot.T, np.eye(3), atol=1e-12)
        self.assertAlmostEqual(float(np.linalg.det(rot)), 1.0, places=12)
        np.testing.assert_allclose(rot[:, 0], v / np.linalg.norm(v), atol=1e-12)


if __name__ == "__main__":
    unittest.main()
