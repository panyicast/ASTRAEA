"""Unified JPL DE440s ephemeris provider in geocentric EME2000/ICRF coordinates (km, km/s)."""

from __future__ import annotations

import pathlib
import threading
import numpy as np
from jplephem.spk import SPK
from scipy.interpolate import CubicSpline

from .constants import SECONDS_PER_DAY


class DE440Ephemeris:
    """Wrapper around JPL DE440s SPK ephemeris kernel."""

    def __init__(self, bsp_path: str | pathlib.Path) -> None:
        self.bsp_path = pathlib.Path(bsp_path)
        if not self.bsp_path.exists():
            raise FileNotFoundError(f"Ephemeris file not found: {self.bsp_path}")
        self._kernel = SPK.open(str(self.bsp_path))
        self._s03 = self._kernel[0, 3]
        self._s3_399 = self._kernel[3, 399]
        self._s3_301 = self._kernel[3, 301]
        self._s0_10 = self._kernel[0, 10]
        self._s0_1 = self._kernel[0, 1]
        self._s0_2 = self._kernel[0, 2]
        self._s0_4 = self._kernel[0, 4]
        self._s0_5 = self._kernel[0, 5]
        self._s0_6 = self._kernel[0, 6]
        self._s0_7 = self._kernel[0, 7]
        self._s0_8 = self._kernel[0, 8]
        self._c_dt = 0.01
        self._c_inv_dt = 1.0 / self._c_dt
        self._c_snap: tuple | None = None

        # Heliocentric C2 cubic-spline cache for interplanetary & Mars-centered propagation
        self._default_h_dt = 0.05
        self._h_snap: tuple | None = None
        self._lock = threading.Lock()
        self._spk_jd_min = float(getattr(self._s03, "start_jd", 2287184.5))
        self._spk_jd_max = float(getattr(self._s03, "end_jd", 2688976.5))

    def __enter__(self) -> "DE440Ephemeris":
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close()

    def _build_helio_snapshot(self, jd_lo: float, jd_hi: float, dt: float) -> tuple:
        dt = float(dt)
        jd_lo = max(self._spk_jd_min + 1.0, float(jd_lo))
        jd_hi = min(self._spk_jd_max - 1.0, float(jd_hi))
        if jd_hi <= jd_lo:
            raise ValueError(f"Invalid heliocentric cache window: [{jd_lo}, {jd_hi}]")
        jd_grid = np.arange(jd_lo, jd_hi, dt, dtype=float)
        if len(jd_grid) == 0:
            jd_grid = np.array([jd_lo, jd_hi], dtype=float)
        elif jd_grid[-1] < jd_hi - 1e-6:
            jd_grid = np.append(jd_grid, jd_hi)
        elif jd_grid[-1] < jd_hi:
            jd_grid[-1] = jd_hi
        r_sun = self._s0_10.compute(jd_grid).T
        r_emb = self._s03.compute(jd_grid).T
        r_e_rel = self._s3_399.compute(jd_grid).T
        r_m_rel = self._s3_301.compute(jd_grid).T
        r_earth_h = (r_emb + r_e_rel) - r_sun
        r_moon_h = (r_emb + r_m_rel) - r_sun
        pos_all = np.stack(
            (
                r_earth_h,
                r_moon_h,
                self._s0_2.compute(jd_grid).T - r_sun,
                self._s0_4.compute(jd_grid).T - r_sun,
                self._s0_5.compute(jd_grid).T - r_sun,
                self._s0_6.compute(jd_grid).T - r_sun,
                self._s0_1.compute(jd_grid).T - r_sun,
                self._s0_7.compute(jd_grid).T - r_sun,
                self._s0_8.compute(jd_grid).T - r_sun,
            ),
            axis=1,
        )
        cs = CubicSpline(jd_grid, pos_all, axis=0)
        return (
            float(jd_grid[0]),
            float(jd_grid[-1]),
            dt,
            1.0 / dt,
            len(jd_grid) - 1,
            np.ascontiguousarray(cs.c[0]),
            np.ascontiguousarray(cs.c[1]),
            np.ascontiguousarray(cs.c[2]),
            np.ascontiguousarray(cs.c[3]),
        )

    def _build_helio_cache(self, jd_ref: float) -> tuple:
        """Build a C2 cubic-spline heliocentric cache [jd_ref-150d, jd_ref+350d] with 0.05d knots."""
        snap = self._build_helio_snapshot(jd_ref - 150.0, jd_ref + 350.0, self._default_h_dt)
        self._h_snap = snap
        return snap

    def preload_helio_window(self, jd_start: float, jd_end: float, dt_days: float = 0.5) -> None:
        """Preload a single C2 cubic-spline heliocentric cache spanning [jd_start, jd_end] for fast multi-decade N-body runs."""
        with self._lock:
            self._h_snap = self._build_helio_snapshot(jd_start, jd_end, dt_days)

    def _ensure_helio_cache(self, jd_tdb: float) -> tuple[tuple, int, float]:
        snap = self._h_snap
        if snap is None or not (snap[0] <= jd_tdb <= snap[1]):
            with self._lock:
                snap = self._h_snap
                if snap is None or not (snap[0] <= jd_tdb <= snap[1]):
                    snap = self._build_helio_cache(jd_tdb)
        jd0, _jd1, dt, inv_dt, nseg = snap[0], snap[1], snap[2], snap[3], snap[4]
        idx = int((jd_tdb - jd0) * inv_dt)
        if idx < 0:
            idx = 0
        elif idx >= nseg:
            idx = nseg - 1
        s = jd_tdb - (jd0 + idx * dt)
        return snap, idx, s

    def _build_cache(self, jd_ref: float) -> tuple:
        """Build a C2 cubic-spline sliding-window cache [jd_ref-100d, jd_ref+140d] with 0.01d knots."""
        dt = self._c_dt
        jd_lo = max(self._spk_jd_min + 1.0, jd_ref - 100.0)
        jd_hi = min(self._spk_jd_max - 1.0, jd_ref + 140.0)
        jd_grid = np.arange(jd_lo, jd_hi, dt, dtype=float)
        if len(jd_grid) == 0:
            jd_grid = np.array([jd_lo, jd_hi], dtype=float)
        elif jd_grid[-1] < jd_hi - 1e-6:
            jd_grid = np.append(jd_grid, jd_hi)
        elif jd_grid[-1] < jd_hi:
            jd_grid[-1] = jd_hi
        r_emb = self._s03.compute(jd_grid).T
        r_e_rel = self._s3_399.compute(jd_grid).T
        r_m_rel = self._s3_301.compute(jd_grid).T
        r_earth_ssb = r_emb + r_e_rel
        pos_all = np.stack(
            (
                r_m_rel - r_e_rel,
                self._s0_10.compute(jd_grid).T - r_earth_ssb,
                self._s0_2.compute(jd_grid).T - r_earth_ssb,
                self._s0_4.compute(jd_grid).T - r_earth_ssb,
                self._s0_5.compute(jd_grid).T - r_earth_ssb,
                self._s0_6.compute(jd_grid).T - r_earth_ssb,
            ),
            axis=1,
        )
        cs = CubicSpline(jd_grid, pos_all, axis=0)
        snap = (
            float(jd_grid[0]),
            float(jd_grid[-1]),
            dt,
            1.0 / dt,
            len(jd_grid) - 1,
            np.ascontiguousarray(cs.c[0]),
            np.ascontiguousarray(cs.c[1]),
            np.ascontiguousarray(cs.c[2]),
            np.ascontiguousarray(cs.c[3]),
            np.ascontiguousarray(cs.c[0, :, 0, :]),
            np.ascontiguousarray(cs.c[1, :, 0, :]),
            np.ascontiguousarray(cs.c[2, :, 0, :]),
            np.ascontiguousarray(cs.c[3, :, 0, :]),
        )
        self._c_snap = snap
        return snap

    def _ensure_cache(self, jd_tdb: float) -> tuple[tuple, int, float]:
        snap = self._c_snap
        if snap is None or not (snap[0] <= jd_tdb <= snap[1]):
            with self._lock:
                snap = self._c_snap
                if snap is None or not (snap[0] <= jd_tdb <= snap[1]):
                    snap = self._build_cache(jd_tdb)
        jd0, _jd1, dt, inv_dt, nseg = snap[0], snap[1], snap[2], snap[3], snap[4]
        idx = int((jd_tdb - jd0) * inv_dt)
        if idx < 0:
            idx = 0
        elif idx >= nseg:
            idx = nseg - 1
        s = jd_tdb - (jd0 + idx * dt)
        return snap, idx, s

    def close(self) -> None:
        self._kernel.close()

    def _seg(self, center: int, target: int, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        pos, vel_per_day = self._kernel[center, target].compute_and_differentiate(jd_tdb)
        return np.asarray(pos, dtype=float), np.asarray(vel_per_day, dtype=float) / SECONDS_PER_DAY

    def earth_ssb_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Earth (399) barycentric position (km) and velocity (km/s)."""
        r_emb, v_emb = self._seg(0, 3, jd_tdb)
        r_e_rel, v_e_rel = self._seg(3, 399, jd_tdb)
        return r_emb + r_e_rel, v_emb + v_e_rel

    def sun_ssb_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Sun (10) barycentric position (km) and velocity (km/s)."""
        return self._seg(0, 10, jd_tdb)

    def earth_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Earth (399) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(0, jd_tdb)

    def mercury_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Mercury barycenter (1) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(6, jd_tdb)

    def venus_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Venus barycenter (2) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(2, jd_tdb)

    def mars_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Mars barycenter (4) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(3, jd_tdb)

    def _helio_cache_state(self, body_idx: int, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        snap, idx, s = self._ensure_helio_cache(jd_tdb)
        c0 = snap[5][idx, body_idx]
        c1 = snap[6][idx, body_idx]
        c2 = snap[7][idx, body_idx]
        c3 = snap[8][idx, body_idx]
        pos = ((c0 * s + c1) * s + c2) * s + c3
        vel = ((3.0 * c0 * s + 2.0 * c1) * s + c2) / SECONDS_PER_DAY
        return pos, vel

    def jupiter_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Jupiter barycenter (5) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(4, jd_tdb)

    def saturn_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Saturn barycenter (6) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(5, jd_tdb)

    def uranus_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Uranus barycenter (7) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(7, jd_tdb)

    def neptune_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Neptune barycenter (8) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        return self._helio_cache_state(8, jd_tdb)

    def pluto_heliocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Pluto-Charon barycenter (9) heliocentric (wrt Sun 10) position (km) and velocity (km/s)."""
        r_p, v_p = self._seg(0, 9, jd_tdb)
        r_s, v_s = self._seg(0, 10, jd_tdb)
        return r_p - r_s, v_p - v_s

    def mars_geocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Mars barycenter (4) geocentric (wrt Earth 399) position (km) and velocity (km/s)."""
        r_m, v_m = self._seg(0, 4, jd_tdb)
        r_e, v_e = self.earth_ssb_state(jd_tdb)
        return r_m - r_e, v_m - v_e

    def mars_geocentric_pos(self, jd_tdb: float) -> np.ndarray:
        """Fast position-only Mars (4) geocentric vector wrt Earth (399) in km."""
        snap, idx, s = self._ensure_cache(jd_tdb)
        vals = ((snap[5][idx] * s + snap[6][idx]) * s + snap[7][idx]) * s + snap[8][idx]
        return vals[3]

    def moon_geocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Moon (301) geocentric (wrt 399) position (km) and velocity (km/s)."""
        snap, idx, s = self._ensure_cache(jd_tdb)
        c0 = snap[9][idx]
        c1 = snap[10][idx]
        c2 = snap[11][idx]
        c3 = snap[12][idx]
        pos = ((c0 * s + c1) * s + c2) * s + c3
        vel = ((3.0 * c0 * s + 2.0 * c1) * s + c2) / SECONDS_PER_DAY
        return pos, vel

    def sun_geocentric_state(self, jd_tdb: float) -> tuple[np.ndarray, np.ndarray]:
        """Return Sun (10) geocentric position (km) and velocity (km/s)."""
        r_sun_ssb, v_sun_ssb = self._seg(0, 10, jd_tdb)
        r_earth_ssb, v_earth_ssb = self.earth_ssb_state(jd_tdb)
        return r_sun_ssb - r_earth_ssb, v_sun_ssb - v_earth_ssb

    def planet_geocentric_pos(self, body_id: int, jd_tdb: float) -> np.ndarray:
        """Return geocentric position (km) for planetary barycenter body_id (2=Venus, 4=Mars, 5=Jupiter, 6=Saturn)."""
        r_body_ssb, _ = self._seg(0, body_id, jd_tdb)
        r_earth_ssb, _ = self.earth_ssb_state(jd_tdb)
        return r_body_ssb - r_earth_ssb

    def _pos(self, center: int, target: int, jd_tdb: float) -> np.ndarray:
        return np.asarray(self._kernel[center, target].compute(jd_tdb), dtype=float)

    def moon_geocentric_pos(self, jd_tdb: float) -> np.ndarray:
        """Fast position-only Moon (301) geocentric vector wrt Earth (399) in km."""
        snap, idx, s = self._ensure_cache(jd_tdb)
        return ((snap[9][idx] * s + snap[10][idx]) * s + snap[11][idx]) * s + snap[12][idx]

    def all_perturbing_positions_geocentric(self, jd_tdb: float) -> dict[str, np.ndarray]:
        """Fast position-only geocentric lookup for Moon, Sun, Venus, Mars, Jupiter, Saturn."""
        snap, idx, s = self._ensure_cache(jd_tdb)
        vals = ((snap[5][idx] * s + snap[6][idx]) * s + snap[7][idx]) * s + snap[8][idx]
        return {
            "moon": vals[0],
            "sun": vals[1],
            "venus": vals[2],
            "mars": vals[3],
            "jupiter": vals[4],
            "saturn": vals[5],
        }

    def all_perturbing_positions_heliocentric(self, jd_tdb: float) -> dict[str, np.ndarray]:
        """Fast position-only heliocentric (wrt Sun) lookup for all major planets and Moon."""
        snap, idx, s = self._ensure_helio_cache(jd_tdb)
        vals = ((snap[5][idx] * s + snap[6][idx]) * s + snap[7][idx]) * s + snap[8][idx]
        return {
            "earth": vals[0],
            "moon": vals[1],
            "venus": vals[2],
            "mars": vals[3],
            "jupiter": vals[4],
            "saturn": vals[5],
            "mercury": vals[6],
            "uranus": vals[7],
            "neptune": vals[8],
        }

    def all_perturbing_positions_mars_centered(self, jd_tdb: float) -> dict[str, np.ndarray]:
        """Fast position-only Mars-centered lookup for Sun, Earth, Moon, Venus, Jupiter, Saturn."""
        snap, idx, s = self._ensure_helio_cache(jd_tdb)
        vals = ((snap[5][idx] * s + snap[6][idx]) * s + snap[7][idx]) * s + snap[8][idx]
        r_mars = vals[3]
        return {
            "sun": -r_mars,
            "earth": vals[0] - r_mars,
            "moon": vals[1] - r_mars,
            "venus": vals[2] - r_mars,
            "jupiter": vals[4] - r_mars,
            "saturn": vals[5] - r_mars,
        }

    def all_perturbing_positions_mercury_centered(self, jd_tdb: float) -> dict[str, np.ndarray]:
        """Fast position-only Mercury-centered lookup for Sun, Earth, Moon, Venus, Mars, Jupiter, Saturn."""
        snap, idx, s = self._ensure_helio_cache(jd_tdb)
        vals = ((snap[5][idx] * s + snap[6][idx]) * s + snap[7][idx]) * s + snap[8][idx]
        r_merc = vals[6]
        return {
            "sun": -r_merc,
            "earth": vals[0] - r_merc,
            "moon": vals[1] - r_merc,
            "venus": vals[2] - r_merc,
            "mars": vals[3] - r_merc,
            "jupiter": vals[4] - r_merc,
            "saturn": vals[5] - r_merc,
        }

    def all_perturbing_positions_venus_centered(self, jd_tdb: float) -> dict[str, np.ndarray]:
        """Fast position-only Venus-centered lookup for Sun, Earth, Moon, Mercury, Mars, Jupiter, Saturn."""
        snap, idx, s = self._ensure_helio_cache(jd_tdb)
        vals = ((snap[5][idx] * s + snap[6][idx]) * s + snap[7][idx]) * s + snap[8][idx]
        r_venus = vals[2]
        return {
            "sun": -r_venus,
            "earth": vals[0] - r_venus,
            "moon": vals[1] - r_venus,
            "mercury": vals[6] - r_venus,
            "mars": vals[3] - r_venus,
            "jupiter": vals[4] - r_venus,
            "saturn": vals[5] - r_venus,
        }

    def all_perturbing_bodies_geocentric(self, jd_tdb: float) -> dict[str, tuple[np.ndarray, np.ndarray | None]]:
        """Return geocentric positions (and velocities where needed) for Moon, Sun, Venus, Mars, Jupiter, Saturn."""
        r_emb, v_emb = self._seg(0, 3, jd_tdb)
        r_e_rel, v_e_rel = self._seg(3, 399, jd_tdb)
        r_m_rel, v_m_rel = self._seg(3, 301, jd_tdb)

        r_earth_ssb = r_emb + r_e_rel
        v_earth_ssb = v_emb + v_e_rel
        r_moon = r_m_rel - r_e_rel
        v_moon = v_m_rel - v_e_rel

        r_sun_ssb, v_sun_ssb = self._seg(0, 10, jd_tdb)
        r_sun = r_sun_ssb - r_earth_ssb
        v_sun = v_sun_ssb - v_earth_ssb

        out: dict[str, tuple[np.ndarray, np.ndarray | None]] = {
            "moon": (r_moon, v_moon),
            "sun": (r_sun, v_sun),
        }
        for name, bid in (("venus", 2), ("mars", 4), ("jupiter", 5), ("saturn", 6)):
            r_b, _ = self._seg(0, bid, jd_tdb)
            out[name] = (r_b - r_earth_ssb, None)
        return out
