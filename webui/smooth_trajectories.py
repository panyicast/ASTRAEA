#!/usr/bin/env python3
"""
Physically-grounded 3D trajectory smoother for all lunar mission WebUI JSONs.

For every interval [i, i+1] whose EME2000 or LCI angular curvature exceeds the
smoothness threshold (or at a burn->coast phase boundary with a large time step),
inserts intermediate samples using 3-body (Earth + Moon) RK4 forward-backward
Hermite-blended propagation so that:
  - Endpoints (r0, v0) and (r1, v1) are matched with C1 continuity;
  - Near-perigee and near-perilune arcs follow true Newtonian gravity instead of
    straight chords;
  - Burn->coast phase transitions assign intermediate coast points to the coast
    phase (eliminating burn-color straight-line bleed such as Artemis II TLI);
  - All 4 WebUI frames (EME2000, LCI, SYNODIC, SE_SYNODIC) remain mutually
    consistent.
"""

from __future__ import annotations
import glob
import json
import math
import os
import pathlib
import sys
from datetime import datetime, timedelta, timezone

_HPOP_SRC = pathlib.Path(__file__).resolve().parents[1] / "hpop" / "src"
if _HPOP_SRC.exists() and str(_HPOP_SRC) not in sys.path:
    sys.path.insert(0, str(_HPOP_SRC))

from lunar_hpop.constants import GM_EARTH as MU_EARTH, GM_MOON as MU_MOON
from lunar_hpop.time_frames import jd_tdb_to_utc_iso as _jd_tdb_to_utc_iso

R_MOON_SOI = 150000.0  # km, check lunar curvature inside this radius

# --- Vector helpers ---
def v_add(a, b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def v_sub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def v_mul(a, s): return (a[0]*s, a[1]*s, a[2]*s)
def v_dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
def v_cross(a, b):
    return (a[1]*b[2] - a[2]*b[1],
            a[2]*b[0] - a[0]*b[2],
            a[0]*b[1] - a[1]*b[0])
def v_norm(a): return math.sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2])

def v_angle_deg(a, b):
    na = v_norm(a); nb = v_norm(b)
    if na < 1e-9 or nb < 1e-9:
        return 0.0
    c = max(-1.0, min(1.0, v_dot(a, b) / (na * nb)))
    return math.degrees(math.acos(c))

def hermite_pos_vel(p0, v0, p1, v1, dt, u):
    u2 = u * u
    u3 = u2 * u
    h00 = 2*u3 - 3*u2 + 1
    h10 = u3 - 2*u2 + u
    h01 = -2*u3 + 3*u2
    h11 = u3 - u2
    pos = (
        h00*p0[0] + h10*dt*v0[0] + h01*p1[0] + h11*dt*v1[0],
        h00*p0[1] + h10*dt*v0[1] + h01*p1[1] + h11*dt*v1[1],
        h00*p0[2] + h10*dt*v0[2] + h01*p1[2] + h11*dt*v1[2],
    )
    dh00 = (6*u2 - 6*u) / dt
    dh10 = 3*u2 - 4*u + 1
    dh01 = (-6*u2 + 6*u) / dt
    dh11 = 3*u2 - 2*u
    vel = (
        dh00*p0[0] + dh10*v0[0] + dh01*p1[0] + dh11*v1[0],
        dh00*p0[1] + dh10*v0[1] + dh01*p1[1] + dh11*v1[1],
        dh00*p0[2] + dh10*v0[2] + dh01*p1[2] + dh11*v1[2],
    )
    return pos, vel

def accel_3body(r, r_moon):
    rn = v_norm(r)
    if rn < 100.0:
        rn = 100.0
    inv_r3 = -MU_EARTH / (rn * rn * rn)
    ax = r[0] * inv_r3
    ay = r[1] * inv_r3
    az = r[2] * inv_r3

    d = v_sub(r, r_moon)
    dn = v_norm(d)
    if dn < 50.0:
        dn = 50.0
    inv_d3 = -MU_MOON / (dn * dn * dn)

    rmn = v_norm(r_moon)
    if rmn < 1000.0:
        rmn = 1000.0
    inv_rm3 = -MU_MOON / (rmn * rmn * rmn)

    ax += d[0] * inv_d3 + r_moon[0] * inv_rm3
    ay += d[1] * inv_d3 + r_moon[1] * inv_rm3
    az += d[2] * inv_d3 + r_moon[2] * inv_rm3
    return (ax, ay, az)

def rk4_propagate(r_start, v_start, rm0, vm0, rm1, vm1, dt_total, n_steps, direction=1):
    """Propagate from u=0->1 (direction=1) or u=1->0 (direction=-1), returning n_steps+1 states."""
    h = (dt_total / n_steps) * direction
    r = r_start
    v = v_start
    out_r = [r]
    out_v = [v]
    for s in range(n_steps):
        u0 = (s / n_steps) if direction == 1 else (1.0 - s / n_steps)
        um = ((s + 0.5) / n_steps) if direction == 1 else (1.0 - (s + 0.5) / n_steps)
        u1 = ((s + 1.0) / n_steps) if direction == 1 else (1.0 - (s + 1.0) / n_steps)

        rm_0, _ = hermite_pos_vel(rm0, vm0, rm1, vm1, dt_total, u0)
        rm_m, _ = hermite_pos_vel(rm0, vm0, rm1, vm1, dt_total, um)
        rm_1, _ = hermite_pos_vel(rm0, vm0, rm1, vm1, dt_total, u1)

        k1r = v
        k1v = accel_3body(r, rm_0)

        r2 = v_add(r, v_mul(k1r, 0.5 * h))
        v2 = v_add(v, v_mul(k1v, 0.5 * h))
        k2r = v2
        k2v = accel_3body(r2, rm_m)

        r3 = v_add(r, v_mul(k2r, 0.5 * h))
        v3 = v_add(v, v_mul(k2v, 0.5 * h))
        k3r = v3
        k3v = accel_3body(r3, rm_m)

        r4 = v_add(r, v_mul(k3r, h))
        v4 = v_add(v, v_mul(k3v, h))
        k4r = v4
        k4v = accel_3body(r4, rm_1)

        r = (
            r[0] + (h / 6.0) * (k1r[0] + 2*k2r[0] + 2*k3r[0] + k4r[0]),
            r[1] + (h / 6.0) * (k1r[1] + 2*k2r[1] + 2*k3r[1] + k4r[1]),
            r[2] + (h / 6.0) * (k1r[2] + 2*k2r[2] + 2*k3r[2] + k4r[2]),
        )
        v = (
            v[0] + (h / 6.0) * (k1v[0] + 2*k2v[0] + 2*k3v[0] + k4v[0]),
            v[1] + (h / 6.0) * (k1v[1] + 2*k2v[1] + 2*k3v[1] + k4v[1]),
            v[2] + (h / 6.0) * (k1v[2] + 2*k2v[2] + 2*k3v[2] + k4v[2]),
        )
        out_r.append(r)
        out_v.append(v)
    if direction == -1:
        out_r.reverse()
        out_v.reverse()
    return out_r, out_v

def to_synodic(r_e, rm, vm):
    rmn = v_norm(rm)
    if rmn < 1e-6:
        return r_e
    xh = v_mul(rm, 1.0 / rmn)
    hvec = v_cross(rm, vm)
    hn = v_norm(hvec)
    if hn < 1e-9:
        return r_e
    zh = v_mul(hvec, 1.0 / hn)
    yh = v_cross(zh, xh)
    return (v_dot(r_e, xh), v_dot(r_e, yh), v_dot(r_e, zh))

def jd_to_utc(jd_tdb):
    return _jd_tdb_to_utc_iso(float(jd_tdb))

def fit_rotation_se(r_e0, rm_e0, r_se0, rm_se0):
    """Build 3x3 orthogonal matrix mapping EME2000 -> SE_SYNODIC from two non-collinear vectors."""
    # Use Moon vector as primary axis (always ~384,000 km), spacecraft vector as secondary
    a1 = rm_e0
    b1 = rm_se0
    na1 = v_norm(a1); nb1 = v_norm(b1)
    if na1 < 1e-3 or nb1 < 1e-3:
        return None
    u1 = v_mul(a1, 1.0 / na1)
    w1 = v_mul(b1, 1.0 / nb1)
    c_a = v_cross(u1, r_e0)
    c_b = v_cross(w1, r_se0)
    nca = v_norm(c_a); ncb = v_norm(c_b)
    if nca < 1e-3 or ncb < 1e-3:
        return None
    u3 = v_mul(c_a, 1.0 / nca)
    w3 = v_mul(c_b, 1.0 / ncb)
    u2 = v_cross(u3, u1)
    w2 = v_cross(w3, w1)
    # R = [w1 w2 w3] * [u1 u2 u3]^T
    R = []
    for row in range(3):
        R.append((
            w1[row]*u1[0] + w2[row]*u2[0] + w3[row]*u3[0],
            w1[row]*u1[1] + w2[row]*u2[1] + w3[row]*u3[1],
            w1[row]*u1[2] + w2[row]*u2[2] + w3[row]*u3[2],
        ))
    return R

def mat_vec(R, v):
    return (
        R[0][0]*v[0] + R[0][1]*v[1] + R[0][2]*v[2],
        R[1][0]*v[0] + R[1][1]*v[1] + R[1][2]*v[2],
        R[2][0]*v[0] + R[2][1]*v[1] + R[2][2]*v[2],
    )

def smooth_trajectory(traj, phases=None, max_added_points=18000, target_deg=2.5, trigger_deg=4.0):
    n = len(traj["jd"])
    if n < 2:
        return traj, 0

    jd = traj["jd"]
    utc = traj["utc"]
    phase_idx = traj["phase_idx"]
    mass_kg = traj["mass_kg"]
    r_e = traj["r_eme2000"]
    v_e = traj["v_eme2000"]
    r_m = traj["r_lci"]
    v_m = traj["v_lci"]
    r_syn = traj["r_synodic"]
    has_se = "r_se_synodic" in traj and len(traj["r_se_synodic"]) == n
    r_se = traj.get("r_se_synodic", [])
    rm_e = traj["r_moon_eme2000"]
    has_rmse = "r_moon_se_synodic" in traj and len(traj["r_moon_se_synodic"]) == n
    rm_se = traj.get("r_moon_se_synodic", [])
    re_km = traj["r_earth_km"]
    rm_km = traj["r_moon_km"]

    # First pass: determine subdivision factor K for each interval [i, i+1]
    subdivs = [1] * (n - 1)
    planned_add = 0

    # Check synodic convention on first point (is Earth at origin or barycenter?)
    rm0_t = tuple(rm_e[0])
    vm0_t = v_sub(tuple(v_e[0]), tuple(v_m[0]))
    syn_check = to_synodic(tuple(r_e[0]), rm0_t, vm0_t)
    syn_err = v_norm(v_sub(syn_check, tuple(r_syn[0])))
    use_exact_synodic = syn_err < 5.0

    # Exclude lunar-surface, sampling, powered descent/ascent, burn, and impact phases from free-fall RK4
    skip_phase_indices = set()
    burn_phase_indices = set()
    if phases:
        _SKIP_KW = ("surface", "sampling", "stay", "landed", "descent", "ascent", "impact", "burn")
        for idx_p, p_info in enumerate(phases):
            p_name = str(p_info.get("phase", p_info.get("id", "")) if isinstance(p_info, dict) else p_info).lower()
            p_idx_val = p_info.get("index", idx_p) if isinstance(p_info, dict) else idx_p
            if any(kw in p_name for kw in _SKIP_KW):
                skip_phase_indices.add(p_idx_val)
            if "burn" in p_name:
                burn_phase_indices.add(p_idx_val)

    for i in range(n - 1):
        is_boundary = (phase_idx[i] != phase_idx[i+1])
        # Skip interior intervals of surface/landing/impact phases; allow burn-to-coast boundary gaps to smooth
        if not is_boundary and phase_idx[i] in skip_phase_indices:
            continue
        if is_boundary and phase_idx[i] in skip_phase_indices and phase_idx[i+1] in skip_phase_indices:
            continue
        if min(rm_km[i], rm_km[i+1]) < 1765.0:
            continue
        if min(rm_km[i], rm_km[i+1]) < 2500.0 and min(v_norm(tuple(v_m[i])), v_norm(tuple(v_m[i+1]))) < 0.3:
            continue
        dt = (jd[i+1] - jd[i]) * 86400.0
        if dt <= 1.0 or dt > 86400.0:
            continue
        # Never subdivide stroboscopically aliased low lunar orbit steps (T~7200s => dt>1200s sweeps >60 deg)
        if min(rm_km[i], rm_km[i+1]) < 4500.0 and dt > 1200.0:
            continue
        p0 = tuple(r_e[i]); p1 = tuple(r_e[i+1])
        v0 = tuple(v_e[i]); v1 = tuple(v_e[i+1])
        dr_e = v_sub(p1, p0)
        if v_norm(dr_e) < 1e-3:
            continue

        theta_e = v_angle_deg(v0, dr_e) + v_angle_deg(dr_e, v1)

        pm0 = tuple(r_m[i]); pm1 = tuple(r_m[i+1])
        vm0_s = tuple(v_m[i]); vm1_s = tuple(v_m[i+1])
        theta_m = 0.0
        min_rm = min(v_norm(pm0), v_norm(pm1))
        if min_rm < R_MOON_SOI:
            dr_m = v_sub(pm1, pm0)
            if v_norm(dr_m) > 1e-3:
                theta_m = v_angle_deg(vm0_s, dr_m) + v_angle_deg(dr_m, vm1_s)

        # Ignore severely aliased multi-orbit jumps (>140 deg chord bend & long dt)
        max_th = max(theta_e, theta_m)
        if max_th > 140.0 and dt > 1500.0:
            continue

        is_boundary = (phase_idx[i] != phase_idx[i+1])
        eff_trigger = 2.5 if (is_boundary and dt > 90.0) else trigger_deg
        if max_th > eff_trigger:
            k = int(math.ceil(max_th / target_deg))
            k = max(2, min(24, k))
            subdivs[i] = k
            planned_add += (k - 1)

    # If a huge mission (like CE1/CE2) would exceed max_added_points, scale down only far-from-body cruise/dwell
    if planned_add > max_added_points:
        protected = sum(
            (subdivs[i] - 1) for i in range(n - 1)
            if subdivs[i] > 1 and (phase_idx[i] != phase_idx[i+1] or min(re_km[i], re_km[i+1]) < 130000.0)
        )
        rest = max(1, planned_add - protected)
        rem_budget = max(0, max_added_points - protected)
        scale = min(1.0, rem_budget / float(rest))
        for i in range(n - 1):
            if subdivs[i] > 1:
                # Always preserve phase boundaries and Earth phasing orbits / near-Earth departures
                if phase_idx[i] != phase_idx[i+1] or min(re_km[i], re_km[i+1]) < 130000.0:
                    continue
                subdivs[i] = max(1, 1 + int((subdivs[i] - 1) * scale))

    # Build output arrays
    out = {k: [] for k in traj.keys()}
    _HANDLED_KEYS = {
        "jd", "utc", "phase_idx", "mass_kg",
        "r_eme2000", "v_eme2000", "r_lci", "v_lci",
        "r_synodic", "r_moon_eme2000", "r_earth_km", "r_moon_km",
    }
    if has_se:
        _HANDLED_KEYS.add("r_se_synodic")
    if has_rmse:
        _HANDLED_KEYS.add("r_moon_se_synodic")
    extra_parallel_keys = [
        k for k, v in traj.items()
        if k not in _HANDLED_KEYS and isinstance(v, list) and len(v) == n
    ]
    added = 0

    def append_raw(idx):
        for k in out:
            out[k].append(traj[k][idx])

    for i in range(n - 1):
        append_raw(i)
        K = subdivs[i]
        if K <= 1:
            continue

        dt = (jd[i+1] - jd[i]) * 86400.0
        p0 = tuple(r_e[i]); p1 = tuple(r_e[i+1])
        v0 = tuple(v_e[i]); v1 = tuple(v_e[i+1])
        rm0 = tuple(rm_e[i]); rm1 = tuple(rm_e[i+1])
        vmoon0 = v_sub(v0, tuple(v_m[i]))
        vmoon1 = v_sub(v1, tuple(v_m[i+1]))

        # 3-body RK4 forward + backward
        rk_steps = max(K, K * 2)
        rf, vf = rk4_propagate(p0, v0, rm0, vmoon0, rm1, vmoon1, dt, rk_steps, direction=1)
        rb, vb = rk4_propagate(p1, v1, rm0, vmoon0, rm1, vmoon1, dt, rk_steps, direction=-1)

        chord = v_norm(v_sub(p1, p0))
        err_fwd = v_norm(v_sub(rf[-1], p1))
        use_rk4 = (err_fwd < 0.35 * chord + 500.0)

        # Rotation matrix for SE_SYNODIC if present
        R_se0 = fit_rotation_se(p0, rm0, tuple(r_se[i]), tuple(rm_se[i])) if (has_se and has_rmse) else None
        R_se1 = fit_rotation_se(p1, rm1, tuple(r_se[i+1]), tuple(rm_se[i+1])) if (has_se and has_rmse) else None

        # Assign inserted points to next phase only on burn->coast transitions
        if phase_idx[i] != phase_idx[i+1] and phase_idx[i] in burn_phase_indices and phase_idx[i+1] not in burn_phase_indices:
            ins_phase = phase_idx[i+1]
        else:
            ins_phase = phase_idx[i]

        for s in range(1, K):
            u = s / float(K)
            rm_u, vm_u = hermite_pos_vel(rm0, vmoon0, rm1, vmoon1, dt, u)
            if use_rk4:
                idx_rk = s * (rk_steps // K)
                w = 3*u*u - 2*u*u*u
                re_u = v_add(v_mul(rf[idx_rk], 1.0 - w), v_mul(rb[idx_rk], w))
                ve_u = v_add(v_mul(vf[idx_rk], 1.0 - w), v_mul(vb[idx_rk], w))
            else:
                # Fallback to Hermite in dominant body frame
                if min(rm_km[i], rm_km[i+1]) < 40000.0:
                    rl_u, vl_u = hermite_pos_vel(tuple(r_m[i]), tuple(v_m[i]), tuple(r_m[i+1]), tuple(v_m[i+1]), dt, u)
                    re_u = v_add(rl_u, rm_u)
                    ve_u = v_add(vl_u, vm_u)
                else:
                    re_u, ve_u = hermite_pos_vel(p0, v0, p1, v1, dt, u)

            rl_u = v_sub(re_u, rm_u)
            vl_u = v_sub(ve_u, vm_u)

            if use_exact_synodic:
                rsyn_u = to_synodic(re_u, rm_u, vm_u)
            else:
                rsyn_u = tuple(r_syn[i][c]*(1.0-u) + r_syn[i+1][c]*u for c in range(3))

            if has_se:
                if R_se0 is not None and R_se1 is not None:
                    se0_u = mat_vec(R_se0, re_u)
                    se1_u = mat_vec(R_se1, re_u)
                    rse_u = v_add(v_mul(se0_u, 1.0 - u), v_mul(se1_u, u))
                elif R_se0 is not None:
                    rse_u = mat_vec(R_se0, re_u)
                else:
                    rse_u = tuple(r_se[i][c]*(1.0-u) + r_se[i+1][c]*u for c in range(3))

            if has_rmse:
                rmse_u = tuple(rm_se[i][c]*(1.0-u) + rm_se[i+1][c]*u for c in range(3))

            jd_u = jd[i] + u * (jd[i+1] - jd[i])
            out["jd"].append(round(jd_u, 7))
            out["utc"].append(jd_to_utc(jd_u))
            out["phase_idx"].append(ins_phase)
            out["mass_kg"].append(round(mass_kg[i]*(1.0-u) + mass_kg[i+1]*u, 2))
            out["r_eme2000"].append([round(re_u[0], 2), round(re_u[1], 2), round(re_u[2], 2)])
            out["v_eme2000"].append([round(ve_u[0], 4), round(ve_u[1], 4), round(ve_u[2], 4)])
            out["r_lci"].append([round(rl_u[0], 2), round(rl_u[1], 2), round(rl_u[2], 2)])
            out["v_lci"].append([round(vl_u[0], 4), round(vl_u[1], 4), round(vl_u[2], 4)])
            out["r_synodic"].append([round(rsyn_u[0], 2), round(rsyn_u[1], 2), round(rsyn_u[2], 2)])
            if has_se:
                out["r_se_synodic"].append([round(rse_u[0], 2), round(rse_u[1], 2), round(rse_u[2], 2)])
            out["r_moon_eme2000"].append([round(rm_u[0], 2), round(rm_u[1], 2), round(rm_u[2], 2)])
            if has_rmse:
                out["r_moon_se_synodic"].append([round(rmse_u[0], 2), round(rmse_u[1], 2), round(rmse_u[2], 2)])
            out["r_earth_km"].append(round(v_norm(re_u), 2))
            out["r_moon_km"].append(round(v_norm(rl_u), 2))
            for ek in extra_parallel_keys:
                a_val = traj[ek][i]
                b_val = traj[ek][i + 1]
                if isinstance(a_val, (int, float)) and isinstance(b_val, (int, float)):
                    out[ek].append(round(a_val * (1.0 - u) + b_val * u, 4))
                elif (
                    isinstance(a_val, list)
                    and isinstance(b_val, list)
                    and len(a_val) == len(b_val)
                    and all(isinstance(x, (int, float)) for x in a_val)
                    and all(isinstance(x, (int, float)) for x in b_val)
                ):
                    out[ek].append([round(a_val[c] * (1.0 - u) + b_val[c] * u, 4) for c in range(len(a_val))])
                else:
                    out[ek].append(a_val)
            added += 1

    append_raw(n - 1)

    # Update phase sample_count metadata if provided
    if isinstance(phases, list):
        counts = {}
        for pi in out["phase_idx"]:
            counts[pi] = counts.get(pi, 0) + 1
        for idx, ph in enumerate(phases):
            if isinstance(ph, dict) and "sample_count" in ph:
                ph["sample_count"] = counts.get(idx, 0)

    return out, added

_LUNAR_CATEGORIES = {"china_lunar", "apollo_lunar", "us_lunar", "intl_lunar", "lunar", "artemis_cislunar", "ussr_lunar"}
_REQUIRED_TRAJ_KEYS = ("jd", "utc", "phase_idx", "mass_kg", "r_eme2000", "v_eme2000", "r_lci", "v_lci", "r_synodic", "r_moon_eme2000", "r_earth_km", "r_moon_km")

def process_file(path, force=False):
    with open(path, "r", encoding="utf-8") as f:
        d = json.load(f)
    if not isinstance(d, dict) or not isinstance(d.get("trajectory"), dict):
        return os.path.basename(path), 0, 0, 0, 0
    if not force and d.get("category") not in _LUNAR_CATEGORIES:
        return os.path.basename(path), len(d["trajectory"].get("jd", [])), len(d["trajectory"].get("jd", [])), 0, 0
    traj = d["trajectory"]
    if not all(k in traj for k in _REQUIRED_TRAJ_KEYS):
        return os.path.basename(path), len(traj.get("jd", [])), len(traj.get("jd", [])), 0, 0
    old_n = len(traj["jd"])
    d["trajectory"], add_main = smooth_trajectory(traj, d.get("phases"))
    add_br = 0
    for b in d.get("branches", []):
        bt = b.get("trajectory")
        if bt and bt.get("jd") and all(k in bt for k in _REQUIRED_TRAJ_KEYS):
            b["trajectory"], ab = smooth_trajectory(bt, b.get("phases"))
            add_br += ab
    if add_main > 0 or add_br > 0:
        with open(path, "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, separators=(",", ":"))
    return os.path.basename(path), old_n, len(d["trajectory"]["jd"]), add_main, add_br

def main():
    targets = sys.argv[1:]
    explicit = bool(targets)
    if not targets:
        targets = sorted(glob.glob(os.path.join(os.path.dirname(__file__), "data", "missions", "*.json")))
    for p in targets:
        name, old_n, new_n, am, ab = process_file(p, force=explicit)
        if explicit or am > 0 or ab > 0:
            print(f"{name:16s} | {old_n:5d} -> {new_n:5d} (+{am:5d} main, +{ab:4d} branch)")

if __name__ == "__main__":
    main()
