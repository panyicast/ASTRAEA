# Targeting & Differential Corrector Recipes

Copy-adaptable solver architectures proven across ASTRAEA's 164 reconstructed multi-domain missions (`targeting.py`, `propagator.py`, `interplanetary.py`, `venus_wave*_missions.py`, `mercury_classic_missions.py`, `bepicolombo_mission.py`, `small_body_*.py`, and outer-planet/lunar modules).

## Universal Two-Stage Warm-Start Pattern

Never run finite-difference shooting straight inside full 8×8 HPOP with `DOP853` and `rtol=1e-11`. Always wrap solvers in two stages:

1. **Fast warm-start**: `_make_fast_propagator(prop)` (Earth + Moon DE440s point mass, `use_earth_harmonics=False`, `use_moon_harmonics=False`, `use_sun_and_planets=False`, `use_srp=False`, `use_drag=False`, `use_relativity=False`), using `RK45`, `rtol=1e-6..1e-8`, `save_dense=False`.
   - **Exception**: For Earth-Moon L1/L2 Lissajous, Halo, NRHO, Sun-Earth L1/L2, or WSB/BLT transfers, set `use_sun_and_planets=True` even in the warm-start propagator—Sun tidal gravity is essential for stability.
2. **Full-HPOP polish**: Seed `scipy.optimize.least_squares` with `sol_fast.x` under full 8×8 HPOP (`RK45`, `rtol=1e-8..1e-9`, `max_nfev=20..25`), verify `sol.success` (or residual norm tolerance) and surface `"converged"` in the returned dict, then run one final forward `DOP853` (`rtol=1e-10..1e-11`, `save_dense=True`) for export.
3. **Optimizer hygiene**:
   - Explicitly scale variables (`x_scale`) so angles (`deg`), distances (`km`), and velocities (`km/s`) have comparable Jacobian columns.
   - Normalize every residual component to order `O(1)` near target (e.g., `(hp - target) / 10.0`, `(inc - target) / 0.5`).
   - Guard `prop.propagate` with `try/except RuntimeError: return np.full(n_res, 1e4)` and attach `make_impact_events`.
   - Always pass realistic `bounds` and `diff_step=1e-4..1e-5` (too small hits `rtol` noise; too large crosses nonlinear ridges).

---

## Recipe 1: Direct Lunar Arrival (`targeting.py:shoot_direct_lunar_arrival`)

Best for: Apollo, CE-1/2/3/4/5/6, LRO, Clementine, Lunar Prospector, LADEE, Kaguya.

1. **Dual nodal branch candidates & universal perigee state** (`_build_transfer_candidates`, `_perigee_state_from_vp`):
   - Evaluate Moon declination `dec_m` and right ascension `ra_m` at nominal arrival `jd_arr = jd_tli + tof_days`.
   - Enforce `inc_e = max(inc_earth_deg, |dec_m| + 1.5°)` so `sin(u) = sin(dec_m) / sin(inc_e)` stays inside `[-0.995, 0.995]`.
   - Generate **both** branches: `u1 = asin(sin_u)` and `u2 = pi - u1`. Test small `dargp` offsets (`-4°, +2°`) in `fast_prop` and pick the closest Moon miss.
   - Construct `(r0, v0)` directly at perigee via `_perigee_state_from_vp(rp_e, vp, inc_e, raan, argp)` rather than `coe_to_rv(a, e, ...)`—this smoothly supports elliptic ($e < 1$), parabolic ($e = 1$), and hyperbolic escape ($e > 1$) TLI trajectories without `a` blowing up.
2. **Stage 1A — Smooth 3D Cartesian Moon-center hit**:
   - Target `r_moon(jd_arr) + aim_off` where `aim_off = [3500*cos(inc_m), 0, 3500*sin(inc_m)]` km biases the incoming asymptote toward the desired lunar inclination without singular orbital elements.
3. **Stage 1B/2 — Perilune orbital-element polish**:
   - Propagate via `propagate_to_perilune` (two-phase wait-arc to `min_days`, then smooth ungated terminal event `dot(r_lci, v_lci) = 0`, `direction=+1.0`).
   - Residuals: `[(hp_m - target_hp)/25, (inc_m - target_inc)/0.5, third_err]` where `third_err` is `argp_m` or `(tof - tof_days)`.
   - Warm-start in `fast_prop`, then polish in full HPOP.
4. **Midcourse TCM polish**:
   - If `|hp_m - target_hp| > 5 km` or `|inc_m - target_inc| > 0.4°` (or `|argp_m - target_argp| > 4°`), insert a 3-axis VNB TCM at `t ~ 0.35 * TOF` (bounded `±0.25 km/s`) in full HPOP.

---

## Recipe 2: Multi-Burn Apsis Capture & Lowering (LOI, PRM, EBN)

Source: `propagator.py:execute_centered_lunar_brake`, `us_lunar_missions.py:_execute_lunar_apsis_burn`.

- **Never shoot directly on semi-major axis `a` across capture**: `a` jumps from `-∞` (hyperbolic) to `+∞` (elliptic) at parabolic escape (`e = 1`).
- **Use reciprocal semi-major axis `1/a` (or specific orbital energy $\varepsilon = v^2/2 - \mu/r$)**:
  ```python
  inv_a_post = 2.0 / np.linalg.norm(r_lci) - np.dot(v_lci, v_lci) / GM_MOON
  residual = inv_a_post - (1.0 / a_target_km)
  ```
  `1/a` is strictly smooth and monotonic across the hyperbolic -> parabolic -> elliptic transition.
- **Root-finder**: Use a 1D secant loop (4–6 evals with `RK45`, `rtol=1e-7`) to solve burn duration `t_burn`, then run one final centered `DOP853` (`rtol=1e-11`) finite burn. If using `least_squares` on `a_f`, return a smooth energy-based penalty `1e5 + 1e5 * (eps_f - eps_tgt)` whenever `a_f <= 0 or e_f >= 1.0`.
- **Low-thrust finite-burn LOI (22–44 N thrusters, e.g., Lunar Prospector, GRAIL)**:
  - Burns lasting 30–60 minutes suffer significant gravity loss and sag perilune inward during capture.
  - Aim the **arrival** perilune higher (`~175–200 km` instead of final 55–100 km science altitude).
  - Raise `max_burn_s` to `6500 s` (or split into multi-burn LOI-1/2/3).
  - Perform an apolune **perilune trim** before multi-burn PRM lowering so subsequent burns fire safely and efficiently near perilune.
- **Wait-guarded apsis detection** (`_propagate_to_lunar_apsis` / `_propagate_to_earth_apsis`): Always propagate `min_wait_s` *without* the apsis event first, then attach the event for the remainder, concatenating `[seg_wait, seg_find[1:]]` (skipping the duplicate junction sample).

---

## Recipe 3: Free-Return & Earth Entry Interface (EI)

Source: `targeting.py:shoot_free_return`, `artemis_missions.py:_shoot_return_to_ei`.

- **The EI-event cliff**: An Earth Entry Interface terminal event at `alt = 121.92 km` becomes discontinuous when a trial trajectory misses Earth slightly (`hp > 121.92 km`), causing `least_squares` Jacobians to jump catastrophically.
- **Smooth vacuum-perigee proxy**:
  1. First shoot the return burn (or free-return TLI) to hit a **vacuum Earth perigee** `hp_e` using a smooth non-terminal event (`dot(r, v) = 0, direction=+1.0, terminal=False`) and post-filtering crossings with `t_ev > 5.5 d` (or two-phase wait-arc propagation). For example, `hp_e ≈ 47.0 km` produces `FPA ≈ -6.10°` at `121.92 km` EI for Artemis-class returns.
  2. Test the converged state against the actual `EI_ALT_KM` terminal event and measure `fpa_chk`.
  3. If `|fpa_chk - target_fpa_deg| > 0.08°`, perform a **1-step outer sensitivity update**:
     ```python
     hp_e_target = max(10.0, min(95.0, hp_e_target + (target_fpa_deg - fpa_chk) * 24.0))
     ```
     and re-polish on the smooth vacuum-perigee residual.
  4. Execute the final `DOP853` (`rtol=1e-11`) leg terminating at the EI event.
- **Multi-rev phasing/free-return**: For figure-8 free returns (CE-5T1, Apollo 13, Artemis II), scan a small grid of `(raan ± 5°, argp ± 6°, vp ± 0.012 km/s)` on both nodal branches before starting `least_squares`.

---

## Recipe 4: WSB / Ballistic Lunar Transfer (BLT) — 4-Stage Gravity Homotopy

Source: `us_lunar_missions.py` (GRAIL), `intl_lunar_missions.py` (SLIM, Hiten).

Direct shooting across 90–120 days from Earth/WSB apogee to lunar perilune fails because lunar gravity makes the Jacobian chaotic. Use **4-stage gravity homotopy**:

- **Stage 0 — Departure epoch & Sun-Earth azimuth scan (no-Moon propagator)**:
  - Build `prop_nm` with `use_moon=False`, `use_sun_and_planets=True`.
  - Sweep departure epoch `±15 d` around nominal launch/swingby with Sun-Earth apogee azimuth `az ≈ ±29°` and `vp_e = sqrt(2*GM_EARTH/rp_e - 0.68)`.
  - Reject any outbound leg that passes within `80,000 km` of the Moon (prevents unintended lunar swingby).
  - Record `(jd_dep, jd_wsb_apogee, jd_loi_target)` minimizing inbound Moon miss distance.
- **Stage 1 — No-Moon Cartesian shoot**:
  - From WSB apogee `(jd_wsb, r_wsb)`, adjust `v_wsb` in `prop_nm` to hit `r_moon(jd_loi_target) + [0, 0, 4500..6500]` km (`scale=100`).
- **Stage 2 — 4-body continuation**:
  - Turn Moon point-mass ON (`blt_fast`: Earth + Moon + Sun). Seed with Stage 1's velocity and tighten offset to `[0, 0, 2600]` km (`scale=50`).
- **Stage 3 — Perilune orbital-element shoot**:
  - In `blt_fast`, shoot `(hp_m, inc_m, jd_p)` via `propagate_to_perilune`. Execute the resulting WSB deep-space maneuver (`WSB-DSM / TCM-WSB`) as a centered 7D finite burn.
- **Stage 4 — Full 8×8 HPOP approach TCM**:
  - Propagate forward in full HPOP to `jd_loi_target - 4.0 d`, then solve a small 3-axis TCM (`bounds=±0.18..0.25 km/s`) targeting exact `(hp_m, inc_m, jd_loi_target)` before finite-burn LOI.

---

## Recipe 5: Three-Body Periodic / Quasi-Periodic Orbits

### 5A. Earth-Moon L1/L2 Halo & Lissajous
Source: `targeting.py:solve_l2_halo_orbit`, `intl_lunar_missions.py:_shoot_lissajous_half_rev`, `missions.py` (Queqiao).
- **Mandatory physics**: Always enable `use_sun_and_planets=True` for 6–7+ day stability.
- Geocentric libration ratios: `L1 ≈ 0.84907 * d_em`, `L2 ≈ 1.16783 * d_em`.
- Anchor at `y_syn = 0` with fixed `z_syn` (`±az_km`), shoot `(rx_syn, vy_syn)` until the next `y_syn = 0` crossing (`t_s > 4.5 d`), driving pulsating residuals `v_puls_x = v_puls_z = 0`.
- For **multi-revolution** maintenance in full ephemeris, switch to **quarter-period (~3.7 d) multiple shooting** rather than single shooting across multiple orbits (single-shot sensitivity grows exponentially with Lyapunov exponent $\sim e^{\lambda t}$).

### 5B. 9:2 Southern L2 NRHO (CAPSTONE / Gateway)
Source: `capstone_mission.py:solve_southern_l2_nrho`.
- Anchor at North-Pole perilune: `r_syn = [rx_rel, 0, +(R_MOON + hp_km)]` (nominal `hp ≈ 1609 km`, half-period `3.281 d`).
- Shoot `(rx_rel, vy_syn)` in bounds `([-1500, 1.55], [2000, 1.85])` to `y_syn = 0` crossing (`t_s > 2.2 d`, `direction=-1.0`), zeroing `[v_syn_x, v_syn_z]`.

### 5C. Lunar Distant Retrograde Orbit (DRO)
Source: `targeting.py:solve_lunar_dro_state`.
- Seed in Moon-centered rotating frame at `r_rel_syn = [dro_radius_km, 0, 0]` with retrograde guess `vy_rot = -sqrt(GM_MOON / R) - 1.15 * omega * R`.
- Optimize `vy_rot` to minimize lunar distance spread `(d_i - dro_radius_km) / 10000` over `14.5 d`.

### 5D. Sun-Earth L1/L2 Extended Missions (CE-2, CE-5, CE-6)
Source: `ce5_full_mission.py`, `missions.py`.
- Use the instantaneous Sun-Earth rotating frame (`_se_frame`) and 4-body (`Sun+Earth+Moon`) fast propagator (`_make_4body_fast_prop`).
- Target `rx ≈ 1.48e6 km` (L1) / `~1.52e6 km` (L2), half-period `~88 d` with `r_rel[1] = 0, v_rel[0] = 0`.
- After return-capsule separation, immediately execute an **orbiter avoidance burn** raising Earth perigee to `>= 800 km` to prevent destructive atmospheric entry before transferring to SEL1/SEL2.

---

## Recipe 6: Low-Thrust SEP Spiral (SMART-1 Pattern)

Source: `intl_lunar_missions.py:run_smart1_mission`.

1. **Fast 3-body continuous 7D spiral**: Enable Earth + Moon + Sun point-mass (`use_srp=use_drag=False`), integrate `[r, v, m]` with `RK45` (`rtol=1e-6`, `atol=1e-6`).
2. **Two-phase thrust schedule**:
   - First ~75 d: continuous tangential thrust (`v / |v|`) to lift perigee clear of radiation belts.
   - Outer spiral: **Oberth perigee-centered thrusting** (thrust only when `r < 95,000 km`) to pump apogee efficiently without wasting xenon near apogee.
3. **Resonance handoff**: Terminate spiral via radial event (`r = 260,000 km`), switch to full HPOP, scan ahead `3.5..29 d` for Moon-apogee phase alignment, then solve a VNB lunar capture transfer and spiral-down.

---

## Recipe 7: Powered Descent & Controlled Lunar Impact

Source: `intl_lunar_missions.py:_execute_powered_descent_landing`, `us_lunar_missions.py:_propagate_to_lunar_surface_impact`.

1. **Target latitude crossing**: Compute selenographic latitude in body-fixed frame (`moon_rotation_matrix(jd) @ (r - r_moon)`). Wait ~20 min past current state to avoid immediate `t = 0` event trigger.
2. **7D lunar-retrograde gravity turn**:
   - Thrust opposite selenocentric velocity `v_l = v - v_moon`.
   - Below `alt < 8 km`, smoothly blend in a radial upward component (`0.78 * (-v_l_hat) + 0.22 * r_hat`, re-normalized) to soften vertical touchdown.
   - Guard terminal event `surface_ev`: `|r - r_moon| - R_MOON = 0`, `direction=-1.0`.
   - If the fixed-duration burn terminates at `alt > 0.5 km`, append a short free-fall segment (`_propagate_to_lunar_surface_impact`) to hit `alt = 0`.
3. **Controlled impact**: Use `surface_ev` (`alt = 0`) after deorbit burn, logging final selenographic `(lat, lon, alt, speed, UTC)`.

---

## Recipe 8: Multi-Spacecraft Separation, Rejoin & Staging

Source: `propagator.py:SpacecraftBranch`, `apollo_missions.py`, `us_lunar_missions.py` (GRAIL), `intl_lunar_missions.py` (Kaguya, Chandrayaan-3).

- Keep the primary stack trajectory in `<MISSION>_full.csv` and each separated branch in `<MISSION>__<branch_id>.csv`.
- Every `SpacecraftBranch` records `parent_branch_id`, `split_utc`, `split_jd`, optional `rejoin_jd`, `sc_config`, `termination_reason`, `segments`, and `maneuvers`.
- **Mass conservation check**: At every split epoch, verify `m_parent_after + m_child_initial <= m_parent_before` (exact equality when no jettison occurs; explicit stage-jettison record otherwise).
- For rendezvous/docking (Apollo LM/CSM, CE-5/CE-6 ascender/orbiter), document the mass jump in the maneuver/phase name (e.g., `docking`, `rendezvous`, `sample_transfer`) so trajectory auditors distinguish legitimate mass transfers from bugs.

---

## Recipe 9: Interplanetary Multi-GA Transfers & SOI Patching

Source: `interplanetary.py`, `mercury_classic_missions.py`, `bepicolombo_mission.py`, `cassini_mission.py`, `galileo_mission.py`, `juice_mission.py`, `europa_clipper_mission.py`.

1. **Heliocentric ICRF cruise**: Integrate multi-month/multi-year legs in Sun-centered ICRF (`DE440s` planetary perturbations + solar SRP + 1PN Sun correction) using Lambert/patched-conic warm starts to seed launch $v_\infty$ and inter-encounter DSMs.
2. **B-plane / flyby targeting**: Target signed closest-approach distance and inclination (`r_min`, `inc_eq` or B-plane `(B·T, B·R)`) via finite-burn TCMs placed ~10–30 days before encounter.
3. **Planetocentric SOI switch**: When crossing inside `r < 1..3 * R_SOI` of a target planet (e.g., Venus `616,000 km`, Mars `577,000 km`, Mercury `112,000 km`), switch center body to the target planet for high-precision periapsis capture (VOI/MOI), aerobraking, or orbiter science revolutions, then transform back cleanly for unified CSV/OEM export.

---

## Recipe 10: Direct Planetary Atmospheric Entry & Multiprobe Release

Source: `venus_wave3_missions.py` (Venera 7), `venus_wave4_missions.py` (Pioneer Venus 2).

- **Avoid atmospheric drag in backward propagation**: Never backpropagate from `< 300 km` altitude inside a dense planetary atmosphere (e.g., Venus VIRA / Mars drag)—exponential density growth makes backward `DOP853` unstable.
- **Steep-hyperbola entry interface aim (`_backprop_entry_interface_aim`)**:
  1. Construct an analytical steep impact hyperbola (`r_p_virt ≈ 4,500 km` for Venus) intersecting the entry interface (`alt = 135 km` for Venus) with target inertial `v_ei` and flight-path angle (`FPA ≈ -35°..-38°`).
  2. Backpropagate **drag-free** from the `135 km` entry interface to the pre-entry SOI boundary to obtain the exact arrival asymptote.
  3. Shoot Earth-departure + cruise TCM(s) to hit that SOI state, then integrate forward through the entry interface.
- **Multiprobe sequential release (Pioneer Venus 2)**: Drop probe masses cleanly at documented release epochs (`Large Probe`, `3× Small Probes`), then fire a centered finite bus retardation burn to establish the historical entry time lag before the bus itself enters at `135 km`.

---

## Recipe 11: Lander/Balloon Separation + 4-Pass Damped Bus Deflection

Source: `venus_wave3_missions.py` (Venera 9, Vega 1), `venus_wave4_missions.py` (Venera 13, Vega 2).

1. **Pre-separation safe-altitude entry targeting**: Target the combined bus + descent module to a safe pre-deflection altitude (`R_body + 400.0 km`, safely above VIRA drag) at separation + 2 days so the cruise solver stays smooth and drag-free.
2. **Instantaneous mass drop at separation epoch**: Deduct descent module mass (`1,500–1,600 kg`) cleanly at `jd_sep` (`E - 2 d`) before starting the bus deflection burn.
3. **4-pass damped `v_inf_ref` deflection iteration**: Because the finite deflection burn (`KTDU-425A`, `18.89 kN`) shifts the post-burn incoming asymptote `v_inf` relative to the planet, iterate 4 passes:
   ```python
   v_inf_ref = 0.5 * v_inf_ref + 0.5 * (seg_defl.v_kms[-1] - v_planet_sep)
   ```
   re-solving the deflection burn direction/duration until the resulting flyby/GA periapsis (e.g., `36,000 km` relay flyby for Venera 13, `30,500 km` Venus GA for Vega 2, or `1,500 km` VOI periapsis for Venera 9) locks within tolerance.

---

## Recipe 12: High-Speed Comet / Small-Body Flybys & Photonic / Passive Probes

Source: `venus_wave2_missions.py` (IKAROS), `venus_wave3_missions.py` (Vega 1), `venus_wave4_missions.py` (Vega 2, SHIN'EN), `small_body_missions.py`.

- **High-speed comet encounters (`60–80 km/s`, e.g., 1P/Halley)**:
  - Load local JPL Horizons target ephemeris tables (`hpop/data/flight_ephem/giotto/horizons_1p_halley_1h.txt`) interpolated via cubic spline.
  - Enforce **`dense_step_s = 15.0` s** across `jd_ca ± 0.15 d` so the closest approach (`8,030–8,889 km`) and relative speed (`76.8–79.2 km/s`) are captured without coarse-step overshoot.
- **Photonic solar-sail cruise (IKAROS)**: Model continuous propellantless radiation-pressure thrust (`a_sail = f(r_sun, sail_area, reflectivity, cone_angle)`) with constant mass (`mdot = 0`), accumulating verified photonic $\Delta v$ (`~103.9 m/s`) while tracking deployed-sail phase transitions (`stowed_cruise` -> `sail_deployment` -> `solar_sail_cruise`).
- **Passive 0-burn ballistic probes (SHIN'EN / UNITEC-1)**: Propagate with zero maneuvers (`dv = 0`, `m_final == m_initial = dry_mass`) under full N-body + SRP perturbations; audit with `--dry-mass (dry_mass - 0.1)` (or rely on `audit_trajectory.py`'s `-0.5 kg` tolerance).
