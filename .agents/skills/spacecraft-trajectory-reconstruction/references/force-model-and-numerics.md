# Force Model & Numerical Engineering Reference

Proven numerical patterns extracted from `hpop/src/lunar_hpop/` (`constants.py`, `time_frames.py`, `ephemeris.py`, `gravity.py`, `forces.py`, `propagator.py`).

## 1. Units, Frames & Time Standards

- **Internal units**: `km`, `s`, `kg`. Acceleration is `km/s^2`; force conversions from SI `N = kg·m/s^2` multiply by `1e-3` when dividing by `m_kg`.
- **Time baseline**:
  - Dynamics & ephemeris queries: `JD TDB`.
  - Event logs, CSV `epoch_utc`, maneuver records, and CCSDS OEM epochs: `UTC ISO-8601` with trailing `Z`.
  - TDB↔UTC conversion uses the built-in **IERS Bulletin C leap-second table (1972–2026+)** + **USNO 1957–1972 ΔT knots** in `time_frames.py` (mirrored identically in `webui/astro.js`). Never hardcode `37.0 s` or treat `JD TDB` as UTC.
- **Reference frames**:
  - **Integration frame**: Geocentric `EME2000/ICRF` for Earth-Moon missions (switch to heliocentric ICRF for interplanetary cruise; planetocentric ICRF inside a target planet's SOI).
  - **Lunar-centered inertial (`LCI`)**: `r_lci = r_eme - r_moon_eme`, `v_lci = v_eme - v_moon_eme`.
  - **Instantaneous pulsating Synodic frame** (`_synodic_triad`):
    ```python
    d = np.linalg.norm(r_moon)
    d_dot = np.dot(r_moon, v_moon) / d
    x_hat = r_moon / d
    h_m = np.cross(r_moon, v_moon)
    z_hat = h_m / np.linalg.norm(h_m)
    y_hat = np.cross(z_hat, x_hat)
    omega = np.linalg.norm(h_m) / (d * d)
    rot_eme_to_syn = np.vstack((x_hat, y_hat, z_hat))
    ```
    When converting between inertial and pulsating synodic velocity, **always** include the radial distance rate `(d_dot / d) * r_syn` term alongside `omega × r`:
    ```python
    v_puls = v_syn - (d_dot / d) * r_syn
    # Inverse when seeding a Halo/Lissajous node:
    v_syn_i = rot_t @ np.array([(d_dot / d) * r_syn[0], vy_syn, (d_dot / d) * r_syn[2]])
    v_i = v_syn_i + np.cross(omega * z_hat, r_i)
    ```
    Omitting `(d_dot / d) * r_syn` introduces velocity bias on the eccentric Moon orbit ($e \approx 0.055$) and corrupts Halo/Lissajous periodicity residuals.
  - **VNB frame**: `vnb_frame(r, v)` builds `[V_hat, N_hat, B_hat]` columns for velocity-aligned, orbit-normal, and binormal burns.

## 2. JPL DE440s / DE440 Ephemeris Acceleration (`ephemeris.py`)

Calling `jplephem.SPK.compute_and_differentiate()` on every DOP853 RHS evaluation slows multi-day shooting by roughly 20–50×.

- **Solution**: Maintain a **$C^2$ cubic-spline sliding-window cache**:
  - Window span: `[jd_ref - 100 d, jd_ref + 140 d]` with knot spacing `_c_dt = 0.01 d` (14.4 min).
  - Precompute geocentric positions for Moon (`301`), Sun (`10`), Venus (`2`), Mars (`4`), Jupiter (`5`), Saturn (`6`) in one vectorized `CubicSpline(..., axis=0)` call.
  - Store `np.ascontiguousarray(cs.c[k])` coefficients and evaluate positions (and analytical derivative velocities) via scalar Horner's rule:
    ```python
    pos = ((c0 * s + c1) * s + c2) * s + c3
    vel = ((3.0 * c0 * s + 2.0 * c1) * s + c2) / SECONDS_PER_DAY
    ```
  - Expose a **position-only** lookup (`all_perturbing_positions_geocentric`) for the force model so gravity/SRP don't compute unused velocities.
- **DE440s vs. DE440**: `de440s.bsp` covers 1849–2150 compactly (ideal for 1958–2026 lunar missions). Switch to full `de440.bsp` if you need extended precision for outer-planet missions or spans outside `de440s`.

## 3. Non-Singular Pines Spherical Harmonics (`gravity.py`)

Standard associated Legendre formulations divide by $\cos\phi = \sqrt{x^2 + y^2}/r$, causing singularities at exact lunar/Earth polar orbits (`inc = 90°`).

- **Use Pines normalized Cartesian recursion** parameterized by $(s, t, u) = (x/r, y/r, z/r)$ and $\rho = R_{\text{ref}}/r$. Valid everywhere including exact north/south poles `(0, 0, ±r)`.
- **CPython hot-loop & thread safety**: Copy recursion tables into native Python `list[float]` and allocate per-thread scratch buffers (`R`, `I`, `A`, `dA`) via `threading.local()` (`_get_workspace()`) rather than mutating shared instance buffers—retaining zero per-call allocation while remaining thread-safe.
- **Distance-adaptive $C^1$ smooth degree fade**:
  - `r / r_ref < 0.99`: return `0` (Brillouin-sphere safety guard inside body radius).
  - `n > 2` terms: weight `1.0` for `r / r_ref <= 10.0`, $C^1$ cubic Hermite smooth fade to `0.0` over `[10.0, 12.0]`, omitted beyond `12.0`.
  - `n = 2` ($J_2/C_{22}$) terms: weight `1.0` for `r / r_ref <= 26.0`, $C^1$ cubic Hermite smooth fade to `0.0` over `[26.0, 30.0]`, omitted beyond `30.0`.
- Note: Set `adaptive_harmonics=False` in strict numerical verification tests (`verify_hpop.py`) so central finite-difference gradient checks evaluate exact unmodified harmonics at any altitude.

## 4. Smooth Perturbations for High-Order RK (`forces.py`)

High-order adaptive integrators like `DOP853` collapse their step size to milliseconds if acceleration derivatives jump discontinuously.

- **Atmospheric drag (Earth $h < 1000\text{ km}$, Mars $h < 300\text{ km}$)**:
  - Compute altitude above the **oblate reference ellipsoid** (`F_EARTH` WGS-84, `F_MARS` IAU 2015 from `constants.py`) using body-fixed $z$ (`r_surf = R_eq*(1-f)/sqrt((1-f)^2*(1-sin^2 lat) + sin^2 lat)`), eliminating ~20 km polar altitude bias; only transform to body-fixed inside the atmosphere envelope (`r < R_eq + h_max + 50 km`).
  - Build a **$C^1$ `PchipInterpolator`** over `log(rho)` from the US76/Vallado table (`100..1000 km`).
  - Below `100 km`, smoothly clamp altitude with `alt_km = 100.0 - 10.0 * math.tanh((100.0 - alt_km) / 10.0)` so re-entry grazing during shooting never overflows `exp(...)`.
  - Use co-rotating atmosphere velocity `v_atm = [-OMEGA_EARTH * y, OMEGA_EARTH * x, 0]`.
  - Watch the unit conversion: `v_rel` is in `km/s` (`= 1e-3 * v_rel_ms`), so `factor = -0.5 * rho * Cd * (A/m) * v_rel_mag_ms` yields `km/s^2` directly when multiplied by `v_rel`.
- **Dual conical umbra/penumbra SRP**:
  - Compute `conical_shadow_factor` for both Earth (`R_EARTH`) and Moon (`R_MOON`), taking `nu = min(nu_earth, nu_moon)`.
  - Model full disk-disk overlap in penumbra (plus annular case when `a > b`) so eclipse ingress/egress varies smoothly instead of stepping `0 -> 1`.
  - Note: Check `proj = dot(b_vec, s_hat) <= 0.0` first to fast-return `1.0` when the occulting body is behind the spacecraft relative to the Sun.
- **1PN General Relativity**: Earth Schwarzschild correction `coef = GM_EARTH / (C_LIGHT**2 * r**3)`. Small for cislunar trajectories, included for full-HPOP consistency and low-perigee precision.
- **Third-body indirect term**: For every perturbing body `b` in geocentric frame, always include `-gm * ((r - r_b)/|r - r_b|^3 + r_b/|r_b|^3)`.

## 5. Integrator Tiering & Event Handling (`propagator.py`)

| Stage | Method | `rtol` / `atol` | `save_dense` | Notes |
| --- | --- | --- | --- | --- |
| Coarse epoch/grid scan | `RK45` | `1e-6` | `False` | Fast 2- or 3-body (`_make_fast_propagator` or no-Moon) |
| Shooting residual eval | `RK45` | `1e-7..1e-8` | `False` | Attach `make_impact_events`; catch `RuntimeError` |
| Full-HPOP polish eval | `RK45` | `1e-8..1e-9` | `False` | Full 8×8 force model |
| Final exported arc | `DOP853` | `1e-10..1e-11` | `True` | Dense output for smooth CSV/OEM/WebUI |
| Verification / reversibility | `DOP853` | `1e-12` / `1e-13` | `True` | Strict round-trip check |

- **`solve_ivp` dense-output rule with `events`**: SciPy ignores `t_eval` after a terminal event triggers cleanly if you want the exact event endpoint. When `events is not None` and `save_dense=True`, pass `t_eval=None, dense_output=True`, then manually evaluate `sol.sol(np.linspace(0.0, float(sol.t[-1]), n_ev_steps))`.
- **No discontinuous step-gated events**: Never gate a `solve_ivp` event callback with `if t_s < t_min: return ±1e5`—SciPy's Brent root-finder sees a sign jump right at `t_min` and can false-trigger. Always use **two-phase wait-arc propagation** (propagate `t_min` with no event, then attach the smooth ungated terminal event) or **smooth non-terminal events** (`terminal=False`) with post-filtering.
- **Terminal impact guards during shooting**: Attach `make_impact_events(ephem, jd0)` (`moon_impact` at `500 km` radius, `earth_impact` at `R_EARTH + 40 km`, both `terminal=True, direction=-1.0`). Prevents integration inside the central-body singularity when an optimizer trial step dives through the Moon or Earth.

## 6. 7D Variable-Mass Finite Burns

- Integrate `[rx, ry, rz, vx, vy, vz, m]` with `mdot = -thrust_n / (isp_s * 9.80665)` (using standard `g0 = 9.80665 m/s^2`, `G0_KM_S2 = 9.80665e-3 km/s^2`).
- Clamp `m_cur = max(1.0, float(y[6]))` inside RHS to prevent division-by-zero if an unconstrained trial burn over-depletes mass.
- Thrust acceleration in `km/s^2`: `a_thrust = (thrust_n / m_cur) * 1e-3 * t_hat`.
- **Supported attitude laws**:
  - `PROGRADE_VNB` — align with geocentric velocity `v_cur`
  - `RETROGRADE_LCI` / `PROGRADE_LCI` — align against/with selenocentric velocity `v_cur - v_moon`
  - `VNB_VEC` — fixed unit vector in instantaneous VNB frame
  - `INERTIAL_VEC` — fixed unit vector in EME2000/ICRF
- **Centered straddling convention**:
  1. Estimate `t_burn` via Tsiolkovsky: `m_prop = m0 * (1 - exp(-dv / (isp * g0)))`, `t_burn = m_prop / mdot`.
  2. Propagate `-0.5 * t_burn` backward from nominal node `(jd_p, r_p, v_p)` at constant mass `mass_kg`.
  3. Propagate 7D finite burn forward for `t_burn`.
  4. Trim the preceding coast segment via `trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg)` so segment timestamps never overlap or reverse.
  5. Record `dv_actual_ms = isp_s * 9.80665 * log(m0 / m_after)` and `gravity_loss_ms = dv_actual_ms - dv_impulsive_ms`.

## 7. Scaling to Interplanetary Missions

When extending this HPOP architecture beyond Earth-Moon (Mars, Venus, outer planets, small bodies):
- **Primary integration frame**: Switch to **heliocentric ICRF** (origin at Sun `10` or SSB `0`) for cruise, with Earth/planets as third bodies + solar SRP (no Earth shadow/drag outside Earth SOI).
- **Planetocentric switching**: Inside `r < k * R_SOI` (typically `k ≈ 1..3`), optionally switch center body to the target planet to preserve floating-point precision during low-altitude capture, aerobraking, or orbiter science phases.
- **Gravity & atmosphere**: Load target-body spherical harmonics (e.g., GMM-3 for Mars, SHGJ180U for Venus) and target atmospheric density tables (for Mars/Venus aerobraking & EDL).
- **Ephemeris**: Ensure `de440.bsp` covers the target mission era (especially 1958–1960s or 2030+ projections) and adjust the sliding-window cache span if cruise exceeds 240 days.
