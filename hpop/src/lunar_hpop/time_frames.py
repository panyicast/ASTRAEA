"""Time conversions (UTC <-> JD_TDB) and coordinate frame transformations."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import math
import numpy as np

from .constants import GM_EARTH, GM_MOON, JD_J2000, SECONDS_PER_DAY, TT_MINUS_TAI

# Complete IERS Bulletin C 72 leap seconds (TAI - UTC) table valid 1972-01-01 through 2026+
# Primary sources: IERS Leap_Second.dat / Bulletin C 72, USNO tai-utc.dat
_LEAP_SECOND_EPOCHS: list[tuple[datetime, int]] = [
    (datetime(1972, 1, 1, tzinfo=timezone.utc), 10),
    (datetime(1972, 7, 1, tzinfo=timezone.utc), 11),
    (datetime(1973, 1, 1, tzinfo=timezone.utc), 12),
    (datetime(1974, 1, 1, tzinfo=timezone.utc), 13),
    (datetime(1975, 1, 1, tzinfo=timezone.utc), 14),
    (datetime(1976, 1, 1, tzinfo=timezone.utc), 15),
    (datetime(1977, 1, 1, tzinfo=timezone.utc), 16),
    (datetime(1978, 1, 1, tzinfo=timezone.utc), 17),
    (datetime(1979, 1, 1, tzinfo=timezone.utc), 18),
    (datetime(1980, 1, 1, tzinfo=timezone.utc), 19),
    (datetime(1981, 7, 1, tzinfo=timezone.utc), 20),
    (datetime(1982, 7, 1, tzinfo=timezone.utc), 21),
    (datetime(1983, 7, 1, tzinfo=timezone.utc), 22),
    (datetime(1985, 7, 1, tzinfo=timezone.utc), 23),
    (datetime(1988, 1, 1, tzinfo=timezone.utc), 24),
    (datetime(1990, 1, 1, tzinfo=timezone.utc), 25),
    (datetime(1991, 1, 1, tzinfo=timezone.utc), 26),
    (datetime(1992, 7, 1, tzinfo=timezone.utc), 27),
    (datetime(1993, 7, 1, tzinfo=timezone.utc), 28),
    (datetime(1994, 7, 1, tzinfo=timezone.utc), 29),
    (datetime(1996, 1, 1, tzinfo=timezone.utc), 30),
    (datetime(1997, 7, 1, tzinfo=timezone.utc), 31),
    (datetime(1999, 1, 1, tzinfo=timezone.utc), 32),
    (datetime(2006, 1, 1, tzinfo=timezone.utc), 33),
    (datetime(2009, 1, 1, tzinfo=timezone.utc), 34),
    (datetime(2012, 7, 1, tzinfo=timezone.utc), 35),
    (datetime(2015, 7, 1, tzinfo=timezone.utc), 36),
    (datetime(2017, 1, 1, tzinfo=timezone.utc), 37),
]

# USNO historic_deltat.data half-year knots for pre-1972 Delta-T = TT - UT1 (seconds)
# Covers 1957.000 (Sputnik/Luna era) through 1972.000 (< 0.03 s piecewise-linear accuracy)
_HISTORICAL_DELTA_T_KNOTS: list[tuple[float, float]] = [
    (1957.0, 31.677), (1957.5, 31.923),
    (1958.0, 32.166), (1958.5, 32.449),
    (1959.0, 32.671), (1959.5, 32.919),
    (1960.0, 33.150), (1960.5, 33.397),
    (1961.0, 33.584), (1961.5, 33.804),
    (1962.0, 33.992), (1962.5, 34.240),
    (1963.0, 34.466), (1963.5, 34.731),
    (1964.0, 35.030), (1964.5, 35.400),
    (1965.0, 35.738), (1965.5, 36.147),
    (1966.0, 36.546), (1966.5, 36.995),
    (1967.0, 37.429), (1967.5, 37.879),
    (1968.0, 38.291), (1968.5, 38.753),
    (1969.0, 39.204), (1969.5, 39.707),
    (1970.0, 40.182), (1970.5, 40.706),
    (1971.0, 41.170), (1971.5, 41.686),
    (1972.0, 42.227),
]
_UTC_LEAP_ERA_START = _LEAP_SECOND_EPOCHS[0][0]


def _decimal_year_utc(dt_utc: datetime) -> float:
    """Convert an aware UTC datetime to calendar decimal year."""
    y = dt_utc.year
    y0 = datetime(y, 1, 1, tzinfo=timezone.utc)
    y1 = datetime(y + 1, 1, 1, tzinfo=timezone.utc)
    return y + (dt_utc - y0).total_seconds() / (y1 - y0).total_seconds()


def historical_delta_t_seconds(decimal_year: float) -> float:
    """Return piecewise-linear USNO historical Delta-T (TT - UT1) in seconds for pre-1972 epochs."""
    if decimal_year <= _HISTORICAL_DELTA_T_KNOTS[0][0]:
        return _HISTORICAL_DELTA_T_KNOTS[0][1]
    if decimal_year >= _HISTORICAL_DELTA_T_KNOTS[-1][0]:
        return _HISTORICAL_DELTA_T_KNOTS[-1][1]
    for i in range(len(_HISTORICAL_DELTA_T_KNOTS) - 1):
        y0, dt0 = _HISTORICAL_DELTA_T_KNOTS[i]
        y1, dt1 = _HISTORICAL_DELTA_T_KNOTS[i + 1]
        if y0 <= decimal_year <= y1:
            frac = (decimal_year - y0) / (y1 - y0)
            return dt0 + frac * (dt1 - dt0)
    return _HISTORICAL_DELTA_T_KNOTS[-1][1]


def parse_utc(iso_utc: str) -> datetime:
    """Parse an ISO-8601 UTC string into an aware UTC datetime."""
    s = iso_utc.strip()
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def tai_minus_utc(dt_utc: datetime) -> float:
    """Return TAI - UTC (seconds) for a UTC datetime.

    - For >= 1972-01-01T00:00:00Z: exact IERS Bulletin C integer leap seconds (10..37).
    - For < 1972-01-01T00:00:00Z (pre-leap-second era): USNO historical Delta-T(TT - UT1)
      minus TT_MINUS_TAI (32.184 s), ensuring accurate historical TT/TDB conversion.
    """
    if dt_utc < _UTC_LEAP_ERA_START:
        return historical_delta_t_seconds(_decimal_year_utc(dt_utc)) - TT_MINUS_TAI
    val = 10
    for epoch, ls in _LEAP_SECOND_EPOCHS:
        if dt_utc >= epoch:
            val = ls
        else:
            break
    return float(val)


def datetime_to_jd(dt: datetime) -> float:
    """Convert an aware UTC/TT/TDB datetime to Julian Date."""
    dt = dt.astimezone(timezone.utc)
    y = dt.year
    m = dt.month
    d = dt.day
    if m <= 2:
        y -= 1
        m += 12
    a = y // 100
    b = 2 - a + (a // 4)
    day_frac = (
        dt.hour * 3600.0 + dt.minute * 60.0 + dt.second + dt.microsecond * 1e-6
    ) / SECONDS_PER_DAY
    return math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + d + b - 1524.5 + day_frac


def jd_to_utc_iso(jd_utc: float) -> str:
    """Convert a UTC Julian Date back to an ISO-8601 UTC timestamp string."""
    z_plus = jd_utc + 0.5
    z = math.floor(z_plus)
    f = z_plus - z
    if z < 2299161:
        a = z
    else:
        alpha = math.floor((z - 1867216.25) / 36524.25)
        a = z + 1 + alpha - math.floor(alpha / 4)
    b = a + 1524
    c = math.floor((b - 122.1) / 365.25)
    d = math.floor(365.25 * c)
    e = math.floor((b - d) / 30.6001)
    day = b - d - math.floor(30.6001 * e) + f
    month = e - 1 if e < 14 else e - 13
    year = c - 4716 if month > 2 else c - 4715
    day_int = int(math.floor(day))
    sec_of_day = (day - day_int) * SECONDS_PER_DAY
    dt = datetime(year, month, day_int, tzinfo=timezone.utc) + timedelta(seconds=sec_of_day)
    return dt.strftime("%Y-%m-%dT%H:%M:%S.%f")[:-3] + "Z"


def utc_to_jd_tdb(iso_utc: str) -> float:
    """Convert UTC ISO string to Julian Date in TDB (Barycentric Dynamical Time)."""
    dt = parse_utc(iso_utc)
    jd_utc = datetime_to_jd(dt)
    tt_offset_sec = tai_minus_utc(dt) + TT_MINUS_TAI
    jd_tt = jd_utc + tt_offset_sec / SECONDS_PER_DAY
    t_cent = (jd_tt - JD_J2000) / 36525.0
    g = math.radians(357.53 + 35999.050 * t_cent)
    tdb_minus_tt = 0.001657 * math.sin(g) + 0.000014 * math.sin(2.0 * g)
    return jd_tt + tdb_minus_tt / SECONDS_PER_DAY


def jd_tdb_to_utc_iso(jd_tdb: float) -> str:
    """Convert Julian Date TDB to ISO-8601 UTC string (within ~1 ms, 1957–2026+)."""
    t_cent = (jd_tdb - JD_J2000) / 36525.0
    g = math.radians(357.53 + 35999.050 * t_cent)
    tdb_minus_tt = 0.001657 * math.sin(g) + 0.000014 * math.sin(2.0 * g)
    jd_tt = jd_tdb - tdb_minus_tt / SECONDS_PER_DAY
    if jd_tt < _JD_TT_1972:
        offset_sec = _tt_minus_ut1_approx_from_jd_tt(jd_tt)
        return jd_to_utc_iso(jd_tt - offset_sec / SECONDS_PER_DAY)
    # Direct monotonic lookup against _LEAP_SECOND_JD_TT avoids oscillation across leap seconds
    offset_sec = _LEAP_SECOND_JD_TT[0][1]
    next_bound: tuple[float, float] | None = None
    for jd_bound, off_s in _LEAP_SECOND_JD_TT:
        if jd_tt >= jd_bound:
            offset_sec = off_s
        else:
            next_bound = (jd_bound, off_s)
            break
    jd_utc = jd_tt - offset_sec / SECONDS_PER_DAY
    if next_bound is not None:
        jd_next_utc = next_bound[0] - next_bound[1] / SECONDS_PER_DAY
        if jd_utc > jd_next_utc:
            jd_utc = jd_next_utc
    return jd_to_utc_iso(jd_utc)


# Precomputed (jd_tt_boundary, tt_minus_utc_sec) table for fast O(1)/O(28) numeric lookup in ODE loops
_LEAP_SECOND_JD_TT: list[tuple[float, float]] = [
    (datetime_to_jd(epoch) + (ls + TT_MINUS_TAI) / SECONDS_PER_DAY, float(ls) + TT_MINUS_TAI)
    for epoch, ls in _LEAP_SECOND_EPOCHS
]
_JD_TT_1972 = _LEAP_SECOND_JD_TT[0][0]


def _tt_minus_ut1_approx_from_jd_tt(jd_tt: float) -> float:
    """Fast numeric TT - UT1/UTC approximation (seconds) without datetime allocations."""
    if jd_tt < _JD_TT_1972:
        year_approx = 2000.0 + (jd_tt - JD_J2000) / 365.25
        return historical_delta_t_seconds(year_approx)
    val = _LEAP_SECOND_JD_TT[0][1]
    for jd_bound, off_s in _LEAP_SECOND_JD_TT:
        if jd_tt >= jd_bound:
            val = off_s
        else:
            break
    return val


def _rot_x(angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]], dtype=float)


def _rot_z(angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]], dtype=float)


def earth_rotation_matrix(jd_tdb: float) -> np.ndarray:
    """Return 3x3 rotation matrix from EME2000/J2000 inertial to Earth-fixed (ECEF) frame.

    Uses IAU 2006/2000A Earth Rotation Angle (ERA) combined with Lieske/IAU precession
    angles (zeta, z, theta) for accurate sub-arcminute inertial-to-ECEF transformation.
    """
    t = (jd_tdb - JD_J2000) / 36525.0
    arcsec_to_rad = math.pi / (180.0 * 3600.0)
    zeta = (2306.2181 * t + 0.30188 * t * t + 0.017998 * t**3) * arcsec_to_rad
    z = (2306.2181 * t + 1.09468 * t * t + 0.018203 * t**3) * arcsec_to_rad
    theta = (2004.3109 * t - 0.42665 * t * t - 0.041833 * t**3) * arcsec_to_rad
    # Precession matrix from J2000 to mean equator/equinox of date (MOD): R_z(-z) @ R_y(theta) @ R_z(-zeta)
    cy, sy = math.cos(theta), math.sin(theta)
    r_y = np.array([[cy, 0.0, -sy], [0.0, 1.0, 0.0], [sy, 0.0, cy]], dtype=float)
    p_mat = _rot_z(-z) @ r_y @ _rot_z(-zeta)

    # Epoch-accurate UT1 via dynamic TT - UT1/UTC (sub-second accuracy across 1957–2026+)
    delta_t_sec = _tt_minus_ut1_approx_from_jd_tt(jd_tdb)
    jd_ut1 = jd_tdb - delta_t_sec / SECONDS_PER_DAY
    d_ut1 = jd_ut1 - JD_J2000
    era = 2.0 * math.pi * (0.7790572732640 + 1.00273781191135448 * d_ut1)
    # IAU 2006 GMST (Capitaine et al. 2003 / SOFA iauGmst06) matches MOD mean-equinox frame
    gmst = era + (
        0.014506
        + 4612.156534 * t
        + 1.3915817 * t * t
        - 0.00000044 * (t**3)
        - 0.000029956 * (t**4)
        - 0.0000000368 * (t**5)
    ) * arcsec_to_rad
    gmst %= 2.0 * math.pi
    return _rot_z(gmst) @ p_mat


def moon_rotation_matrix(jd_tdb: float) -> np.ndarray:
    """Return 3x3 rotation matrix from EME2000/ICRF to IAU Moon body-fixed frame.

    Implements IAU 2015 Working Group cartographic coordinates for the Moon
    including principal physical libration harmonic terms.
    """
    d = jd_tdb - JD_J2000
    t = d / 36525.0

    e1 = math.radians(125.045 - 0.0529921 * d)
    e2 = math.radians(250.089 - 0.1059842 * d)
    e3 = math.radians(260.008 + 13.0120009 * d)
    e4 = math.radians(176.625 + 13.3407154 * d)
    e5 = math.radians(357.529 + 0.9856003 * d)
    e6 = math.radians(311.589 + 26.4057084 * d)
    e7 = math.radians(134.963 + 13.0649930 * d)
    e8 = math.radians(276.617 + 0.3287146 * d)
    e9 = math.radians(34.226 + 1.7484877 * d)
    e10 = math.radians(15.134 - 0.1589763 * d)
    e11 = math.radians(119.743 + 0.0036096 * d)
    e12 = math.radians(239.961 + 0.1643573 * d)
    e13 = math.radians(25.053 + 12.9590088 * d)

    alpha0_deg = (
        269.9949
        + 0.0031 * t
        - 3.8787 * math.sin(e1)
        - 0.1204 * math.sin(e2)
        + 0.0700 * math.sin(e3)
        - 0.0172 * math.sin(e4)
        + 0.0072 * math.sin(e6)
        - 0.0052 * math.sin(e10)
        + 0.0043 * math.sin(e13)
    )
    delta0_deg = (
        66.5392
        + 0.0130 * t
        + 1.5419 * math.cos(e1)
        + 0.0239 * math.cos(e2)
        - 0.0278 * math.cos(e3)
        + 0.0068 * math.cos(e4)
        - 0.0029 * math.cos(e6)
        + 0.0009 * math.cos(e7)
        + 0.0008 * math.cos(e10)
        - 0.0009 * math.cos(e13)
    )
    w_deg = (
        38.3213
        + 13.17635815 * d
        - 1.4e-12 * d * d
        + 3.5610 * math.sin(e1)
        + 0.1208 * math.sin(e2)
        - 0.0642 * math.sin(e3)
        + 0.0158 * math.sin(e4)
        + 0.0252 * math.sin(e5)
        - 0.0066 * math.sin(e6)
        - 0.0047 * math.sin(e7)
        - 0.0046 * math.sin(e8)
        + 0.0028 * math.sin(e9)
        + 0.0052 * math.sin(e10)
        + 0.0040 * math.sin(e11)
        + 0.0019 * math.sin(e12)
        - 0.0044 * math.sin(e13)
    )

    alpha0 = math.radians(alpha0_deg)
    delta0 = math.radians(delta0_deg)
    w = math.radians(w_deg % 360.0)
    return _rot_z(w) @ _rot_x(math.pi / 2.0 - delta0) @ _rot_z(math.pi / 2.0 + alpha0)


def mars_rotation_matrix(jd_tdb: float) -> np.ndarray:
    """Return 3x3 rotation matrix from EME2000/ICRF to IAU 2015 Mars body-fixed frame.

    Implements IAU 2015 Working Group on Cartographic Coordinates and Rotational Elements
    for Mars (Archinal et al., 2018, Celestial Mechanics & Dynamical Astronomy 130:22).
    """
    d = jd_tdb - JD_J2000
    t = d / 36525.0
    alpha0_deg = 317.68143 - 0.1061 * t
    delta0_deg = 52.88650 - 0.0609 * t
    w_deg = (176.630 + 350.89198226 * d) % 360.0
    alpha0 = math.radians(alpha0_deg)
    delta0 = math.radians(delta0_deg)
    w = math.radians(w_deg)
    return _rot_z(w) @ _rot_x(math.pi / 2.0 - delta0) @ _rot_z(math.pi / 2.0 + alpha0)


def venus_rotation_matrix(jd_tdb: float) -> np.ndarray:
    """Return 3x3 rotation matrix from EME2000/ICRF to IAU 2015 Venus body-fixed frame.

    Source: Archinal et al. (2018) / NAIF pck00011.tpc (Venus retrograde rotation).
    """
    d = jd_tdb - JD_J2000
    alpha0 = math.radians(272.76)
    delta0 = math.radians(67.16)
    w = math.radians((160.20 - 1.4813688 * d) % 360.0)
    return _rot_z(w) @ _rot_x(math.pi / 2.0 - delta0) @ _rot_z(math.pi / 2.0 + alpha0)


def mercury_rotation_matrix(jd_tdb: float) -> np.ndarray:
    """Return 3x3 rotation matrix from EME2000/ICRF to IAU 2015 Mercury body-fixed frame.

    Source: Archinal et al. (2018) / NAIF pck00011.tpc including principal libration terms.
    """
    d = jd_tdb - JD_J2000
    t = d / 36525.0
    alpha0_deg = 281.0103 - 0.0328 * t
    delta0_deg = 61.4155 - 0.0049 * t
    m1 = math.radians(174.7910857 + 4.092335 * d)
    w_deg = (
        329.5988
        + 6.1385108 * d
        + 0.01067257 * math.sin(m1)
        - 0.00112309 * math.sin(2.0 * m1)
        - 0.00011040 * math.sin(3.0 * m1)
        - 0.00002539 * math.sin(4.0 * m1)
        - 0.00000571 * math.sin(5.0 * m1)
    ) % 360.0
    alpha0 = math.radians(alpha0_deg)
    delta0 = math.radians(delta0_deg)
    w = math.radians(w_deg)
    return _rot_z(w) @ _rot_x(math.pi / 2.0 - delta0) @ _rot_z(math.pi / 2.0 + alpha0)


def vnb_frame(r: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Return 3x3 matrix whose columns are [V_hat, N_hat, B_hat] in inertial frame.

    V_hat: unit velocity vector
    N_hat: orbit normal (r x v) / |r x v|
    B_hat: binormal (V_hat x N_hat), roughly outward radial
    """
    v_norm = np.linalg.norm(v)
    v_hat = v / v_norm
    h = np.cross(r, v)
    n_hat = h / np.linalg.norm(h)
    b_hat = np.cross(v_hat, n_hat)
    return np.column_stack((v_hat, n_hat, b_hat))


def eme2000_to_synodic(
    r_sc: np.ndarray,
    r_moon: np.ndarray,
    v_moon: np.ndarray,
    center: str = "earth",
) -> np.ndarray:
    """Transform geocentric EME2000 position into instantaneous Earth-Moon rotating frame (km).

    x-axis points Earth -> Moon, z-axis aligns with instantaneous lunar angular momentum,
    y-axis completes the right-handed triad.
    If center='emb', shifts origin to Earth-Moon barycenter (mu_ratio ~ 0.0121505856).
    """
    d = np.linalg.norm(r_moon)
    x_hat = r_moon / d
    h_m = np.cross(r_moon, v_moon)
    z_hat = h_m / np.linalg.norm(h_m)
    y_hat = np.cross(z_hat, x_hat)
    rot = np.vstack((x_hat, y_hat, z_hat))
    if center == "emb":
        mu_ratio = GM_MOON / (GM_EARTH + GM_MOON)
        r_rel = r_sc - mu_ratio * r_moon
    else:
        r_rel = r_sc
    return rot @ r_rel
