"""Unit tests for elements, segment trimming, multi-block CCSDS OEM, and TLI perigee states."""

from __future__ import annotations

import math
import pathlib
import tempfile
import unittest
import numpy as np

from lunar_hpop.constants import GM_EARTH
from lunar_hpop.elements import coe_to_rv, rv_to_coe
from lunar_hpop.propagator import PropagationSegment, export_ccsds_oem, trim_segment_before_epoch
from lunar_hpop.targeting import _perigee_state_from_vp


class TestPropagatorAndTargeting(unittest.TestCase):
    def test_coe_rv_round_trip(self) -> None:
        r, v = coe_to_rv(24000.0, 0.72, 28.5, 42.0, 178.0, 35.0, GM_EARTH)
        coe = rv_to_coe(r, v, GM_EARTH)
        self.assertAlmostEqual(coe["a_km"], 24000.0, places=6)
        self.assertAlmostEqual(coe["e"], 0.72, places=8)
        self.assertAlmostEqual(coe["inc_deg"], 28.5, places=6)
        self.assertAlmostEqual(coe["raan_deg"], 42.0, places=6)
        self.assertAlmostEqual(coe["argp_deg"], 178.0, places=6)

    def test_trim_segment_before_epoch_boundary(self) -> None:
        seg = PropagationSegment(
            phase="coast",
            jd_tdb=np.array([2460000.0, 2460000.5, 2460001.0]),
            r_km=np.array([[7000.0, 0.0, 0.0], [7000.0, 100.0, 0.0], [7000.0, 200.0, 0.0]]),
            v_kms=np.array([[0.0, 7.5, 0.0], [0.0, 7.5, 0.0], [0.0, 7.5, 0.0]]),
            mass_kg=np.array([1000.0, 1000.0, 1000.0]),
        )
        # Cutoff before or equal to start must not create reversed timestamps
        trimmed_early = trim_segment_before_epoch(
            seg, 2459999.9, np.array([7000.0, -10.0, 0.0]), np.array([0.0, 7.5, 0.0]), 1000.0
        )
        self.assertEqual(len(trimmed_early.jd_tdb), 1)
        self.assertAlmostEqual(float(trimmed_early.jd_tdb[0]), 2459999.9, places=9)

        # Normal interior cutoff remains strictly monotonic
        trimmed_mid = trim_segment_before_epoch(
            seg, 2460000.75, np.array([7000.0, 150.0, 0.0]), np.array([0.0, 7.5, 0.0]), 1000.0
        )
        self.assertTrue(np.all(np.diff(trimmed_mid.jd_tdb) > 0.0))
        self.assertAlmostEqual(float(trimmed_mid.jd_tdb[-1]), 2460000.75, places=9)

    def test_export_ccsds_oem_multi_block_across_maneuver(self) -> None:
        s1 = PropagationSegment(
            "coast1",
            np.array([2460000.0, 2460000.1]),
            np.array([[7000.0, 0.0, 0.0], [7000.0, 100.0, 0.0]]),
            np.array([[0.0, 7.5, 0.0], [0.0, 7.5, 0.0]]),
            np.array([1000.0, 1000.0]),
        )
        s2 = PropagationSegment(
            "burn",
            np.array([2460000.1, 2460000.11]),
            np.array([[7000.0, 100.0, 0.0], [7000.0, 110.0, 0.0]]),
            np.array([[0.0, 7.5, 0.0], [0.0, 8.2, 0.0]]),
            np.array([1000.0, 950.0]),
        )
        s3 = PropagationSegment(
            "coast2",
            np.array([2460000.11, 2460000.2]),
            np.array([[7000.0, 110.0, 0.0], [7000.0, 210.0, 0.0]]),
            np.array([[0.0, 8.2, 0.0], [0.0, 8.2, 0.0]]),
            np.array([950.0, 950.0]),
        )
        s4 = PropagationSegment(
            "coast3",
            np.array([2460000.2, 2460000.3]),
            np.array([[7000.0, 210.0, 0.0], [7000.0, 310.0, 0.0]]),
            np.array([[0.0, 8.2, 0.0], [0.0, 8.2, 0.0]]),
            np.array([950.0, 950.0]),
        )
        with tempfile.TemporaryDirectory() as td:
            out = pathlib.Path(td) / "test.oem"
            export_ccsds_oem([s1, s2, s3, s4], out, "TEST", "2026-001A")
            txt = out.read_text(encoding="utf-8")
        # coast1 | burn | (coast2 + coast3 merged) => 3 blocks
        self.assertEqual(txt.count("META_START"), 3)
        self.assertEqual(txt.count("META_STOP"), 3)

    def test_perigee_state_from_vp_all_conics(self) -> None:
        rp = 6578.0
        # Elliptic
        r_e, v_e, a_e, e_e = _perigee_state_from_vp(rp, 10.9, 28.5, 45.0, 120.0, GM_EARTH)
        self.assertGreater(a_e, rp)
        self.assertLess(e_e, 1.0)
        self.assertAlmostEqual(float(np.linalg.norm(r_e)), rp, places=9)
        self.assertAlmostEqual(float(np.linalg.norm(v_e)), 10.9, places=9)
        self.assertAlmostEqual(float(np.dot(r_e, v_e)), 0.0, places=9)

        # Parabolic
        v_esc = math.sqrt(2.0 * GM_EARTH / rp)
        r_p, v_p, a_p, e_p = _perigee_state_from_vp(rp, v_esc, 28.5, 45.0, 120.0, GM_EARTH)
        self.assertTrue(math.isinf(a_p))
        self.assertAlmostEqual(e_p, 1.0, places=12)
        self.assertAlmostEqual(float(np.dot(r_p, v_p)), 0.0, places=9)

        # Hyperbolic
        r_h, v_h, a_h, e_h = _perigee_state_from_vp(rp, 12.0, 28.5, 45.0, 120.0, GM_EARTH)
        self.assertLess(a_h, 0.0)
        self.assertGreater(e_h, 1.0)
        self.assertAlmostEqual(float(np.linalg.norm(r_h)), rp, places=9)
        self.assertAlmostEqual(float(np.linalg.norm(v_h)), 12.0, places=9)
        self.assertAlmostEqual(float(np.dot(r_h, v_h)), 0.0, places=9)


if __name__ == "__main__":
    unittest.main()
