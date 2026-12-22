"""Orbital element conversions, lunar B-plane parameters, and transfer helpers."""

from __future__ import annotations

import math
import numpy as np


def rv_to_coe(r: np.ndarray, v: np.ndarray, mu: float) -> dict[str, float]:
    """Convert Cartesian state (r [km], v [km/s]) to Classical Orbital Elements.

    Works cleanly for circular, elliptical (e<1), parabolic/hyperbolic (e>=1),
    equatorial, polar (90 deg), and retrograde (>90 deg) orbits. Angles in degrees.
    """
    r_mag = float(np.linalg.norm(r))
    v_mag = float(np.linalg.norm(v))
    h = np.cross(r, v)
    h_mag = float(np.linalg.norm(h))
    k_hat = np.array([0.0, 0.0, 1.0])
    n = np.cross(k_hat, h)
    n_mag = float(np.linalg.norm(n))

    e_vec = ((v_mag * v_mag - mu / r_mag) * r - float(np.dot(r, v)) * v) / mu
    e = float(np.linalg.norm(e_vec))
    energy = 0.5 * v_mag * v_mag - mu / r_mag

    if abs(energy) > 1e-14:
        a = -mu / (2.0 * energy)
    else:
        a = float("inf")

    inc = math.degrees(math.acos(max(-1.0, min(1.0, h[2] / h_mag)))) if h_mag > 0 else 0.0

    if n_mag > 1e-12:
        raan = math.degrees(math.atan2(n[1], n[0])) % 360.0
    else:
        raan = 0.0

    if n_mag > 1e-12 and e > 1e-10:
        cos_w = max(-1.0, min(1.0, float(np.dot(n, e_vec)) / (n_mag * e)))
        argp = math.degrees(math.acos(cos_w))
        if e_vec[2] < 0.0:
            argp = 360.0 - argp
    elif e > 1e-10:
        argp = math.degrees(math.atan2(-e_vec[1] if h[2] < 0.0 else e_vec[1], e_vec[0])) % 360.0
    else:
        argp = 0.0

    if e > 1e-10:
        cos_nu = max(-1.0, min(1.0, float(np.dot(e_vec, r)) / (e * r_mag)))
        nu = math.degrees(math.acos(cos_nu))
        if float(np.dot(r, v)) < 0.0:
            nu = 360.0 - nu
    elif n_mag > 1e-12:
        cos_u = max(-1.0, min(1.0, float(np.dot(n, r)) / (n_mag * r_mag)))
        nu = math.degrees(math.acos(cos_u))
        if r[2] < 0.0:
            nu = 360.0 - nu
    else:
        nu = math.degrees(math.atan2(-r[1] if h[2] < 0.0 else r[1], r[0])) % 360.0

    if e < 1.0 and a > 0:
        rp = a * (1.0 - e)
        ra = a * (1.0 + e)
        period_s = 2.0 * math.pi * math.sqrt(a**3 / mu)
    else:
        rp = (h_mag * h_mag / mu) / (1.0 + e) if h_mag > 0 else r_mag
        ra = float("inf")
        period_s = float("inf")

    return {
        "a_km": a,
        "e": e,
        "inc_deg": inc,
        "raan_deg": raan,
        "argp_deg": argp,
        "nu_deg": nu,
        "rp_km": rp,
        "ra_km": ra,
        "period_s": period_s,
        "energy_km2_s2": energy,
        "h_km2_s": h_mag,
    }


def coe_to_rv(
    a_km: float,
    e: float,
    inc_deg: float,
    raan_deg: float,
    argp_deg: float,
    nu_deg: float,
    mu: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Convert Classical Orbital Elements (angles in deg) to Cartesian state (km, km/s)."""
    inc = math.radians(inc_deg)
    raan = math.radians(raan_deg)
    argp = math.radians(argp_deg)
    nu = math.radians(nu_deg)

    if abs(1.0 - e) < 1e-12 or not math.isfinite(a_km):
        raise ValueError(f"Parabolic/degenerate orbit (e={e}, a_km={a_km}) is not supported by coe_to_rv")
    p = a_km * (1.0 - e * e)
    if not math.isfinite(p) or p <= 0.0:
        raise ValueError(f"Invalid semi-latus rectum p={p} for a_km={a_km}, e={e}")
    r_mag = p / (1.0 + e * math.cos(nu))
    r_pf = np.array([r_mag * math.cos(nu), r_mag * math.sin(nu), 0.0], dtype=float)
    v_pf = math.sqrt(mu / p) * np.array([-math.sin(nu), e + math.cos(nu), 0.0], dtype=float)

    cO, sO = math.cos(raan), math.sin(raan)
    co, so = math.cos(argp), math.sin(argp)
    ci, si = math.cos(inc), math.sin(inc)

    rot = np.array(
        [
            [cO * co - sO * so * ci, -cO * so - sO * co * ci, sO * si],
            [sO * co + cO * so * ci, -sO * so + cO * co * ci, -cO * si],
            [so * si, co * si, ci],
        ],
        dtype=float,
    )
    return rot @ r_pf, rot @ v_pf


def b_plane_params(r_lci: np.ndarray, v_lci: np.ndarray, mu_moon: float) -> dict[str, float]:
    """Compute selenocentric hyperbolic B-plane parameters (B.T, B.R, B_mag, v_inf)."""
    r_mag = float(np.linalg.norm(r_lci))
    v_mag = float(np.linalg.norm(v_lci))
    energy = 0.5 * v_mag * v_mag - mu_moon / r_mag
    h = np.cross(r_lci, v_lci)
    h_mag = float(np.linalg.norm(h))
    e_vec = ((v_mag * v_mag - mu_moon / r_mag) * r_lci - float(np.dot(r_lci, v_lci)) * v_lci) / mu_moon
    e = float(np.linalg.norm(e_vec))

    if energy <= 0.0 or e <= 1.0:
        return {"v_inf_kms": 0.0, "b_mag_km": h_mag / max(v_mag, 1e-9), "b_t_km": 0.0, "b_r_km": 0.0}

    v_inf = math.sqrt(2.0 * energy)
    if h_mag <= 1e-12:
        return {"v_inf_kms": v_inf, "b_mag_km": 0.0, "b_t_km": 0.0, "b_r_km": 0.0}
    a = -mu_moon / (2.0 * energy)
    beta = math.acos(max(-1.0, min(1.0, 1.0 / e)))
    p_hat = e_vec / e
    q_hat = np.cross(h / h_mag, p_hat)
    # Incoming asymptote unit vector S_hat in perifocal frame (exact for all e > 1)
    s_hat = math.cos(beta) * p_hat + math.sin(beta) * q_hat
    k_ref = np.array([0.0, 0.0, 1.0])
    t_hat = np.cross(s_hat, k_ref)
    t_norm = float(np.linalg.norm(t_hat))
    t_hat = t_hat / t_norm if t_norm > 1e-12 else np.array([1.0, 0.0, 0.0])
    r_hat = np.cross(s_hat, t_hat)

    b_mag = abs(a) * math.sqrt(e * e - 1.0)
    b_vec = np.cross(s_hat, h / v_inf)
    return {
        "v_inf_kms": v_inf,
        "b_mag_km": b_mag,
        "b_t_km": float(np.dot(b_vec, t_hat)),
        "b_r_km": float(np.dot(b_vec, r_hat)),
    }
