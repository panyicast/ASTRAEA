"""Time conversions (UTC <-> JD_TDB) and coordinate frame transformations."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import math
import numpy as np

from .constants import JD_J2000, SECONDS_PER_DAY, TT_MINUS_TAI

# Leap seconds (TAI - UTC) table valid across 1988–2026+
_LEAP_SECOND_EPOCHS: list[tuple[datetime, int]] = [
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


def parse_utc(iso_utc: str) -> datetime:
    """Parse an ISO-8601 UTC string into an aware UTC datetime."""
    s = iso_utc.strip()
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def tai_minus_utc(dt_utc: datetime) -> int:
    """Return TAI - UTC (leap seconds) for a UTC datetime."""
    val = 27
    for epoch, ls in _LEAP_SECOND_EPOCHS:
        if dt_utc >= epoch:
            val = ls
    return val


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
    """Convert Julian Date TDB to ISO-8601 UTC string (within ~1 ms)."""
    t_cent = (jd_tdb - JD_J2000) / 36525.0
    g = math.radians(357.53 + 35999.050 * t_cent)
    tdb_minus_tt = 0.001657 * math.sin(g) + 0.000014 * math.sin(2.0 * g)
    jd_tt = jd_tdb - tdb_minus_tt / SECONDS_PER_DAY
    # Approximate leap second lookup using jd_tt - 69.184 s
    approx_utc = jd_tt - (37.0 + TT_MINUS_TAI) / SECONDS_PER_DAY
    dt_approx = parse_utc(jd_to_utc_iso(approx_utc))
    ls = tai_minus_utc(dt_approx)
    jd_utc = jd_tt - (ls + TT_MINUS_TAI) / SECONDS_PER_DAY
    return jd_to_utc_iso(jd_utc)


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
    # Precession matrix from J2000 to mean equator/equinox of date
    p_mat = _rot_z(-z) @ _rot_x(0.0)
    # Standard R_z(-z) @ R_y(theta) @ R_z(-zeta)
    cy, sy = math.cos(theta), math.sin(theta)
    r_y = np.array([[cy, 0.0, -sy], [0.0, 1.0, 0.0], [sy, 0.0, cy]], dtype=float)
    p_mat = _rot_z(-z) @ r_y @ _rot_z(-zeta)

    # Approximate UT1 via TDB - 69.184 s (sub-second accuracy)
    jd_ut1 = jd_tdb - (37.0 + TT_MINUS_TAI) / SECONDS_PER_DAY
    d_ut1 = jd_ut1 - JD_J2000
    era = 2.0 * math.pi * (0.7790572732640 + 1.00273781191135448 * d_ut1)
    era %= 2.0 * math.pi
    return _rot_z(era) @ p_mat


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
        mu_ratio = 4902.800118 / (398600.435507 + 4902.800118)
        r_rel = r_sc - mu_ratio * r_moon
    else:
        r_rel = r_sc
    return rot @ r_rel
