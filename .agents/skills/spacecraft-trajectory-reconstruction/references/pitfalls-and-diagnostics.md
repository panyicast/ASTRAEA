# Pitfalls & Diagnostics Catalog (15 Real Lessons from ASTRAEA)

Every entry below comes directly from bugs, solver failures, or numerical instabilities encountered while building and verifying ASTRAEA's 34 lunar mission reconstructions.

---

### 1. Gravity-Well Collision & Step-Size Collapse During Shooting
- **Symptom**: `solve_ivp` hangs for minutes, raises `Required step size is less than spacing between numbers`, or slows shooting by 100×.
- **Root Cause**: A trial finite-difference perturbation dives through the center of the Moon or Earth, where `1/r^3` explodes.
- **Exact Fix**: Always pass `make_impact_events(ephem, jd0)` (`moon_impact` at `500 km` radius, `earth_impact` at `R_EARTH + 40 km`) to every shooting propagation, and wrap residual calls in `try/except RuntimeError: return np.full(n, 1e4)`.
- **Guard**: Verify `sol.t_events` didn't trip the guard before accepting a converged solution.

### 2. Semi-Major Axis `a` Singularity Across Hyperbolic-to-Elliptic LOI
- **Symptom**: `least_squares` diverges, flips sign, or stalls when solving a lunar orbit insertion (LOI) finite burn duration.
- **Root Cause**: Semi-major axis `a` goes from `-∞` (hyperbolic arrival) to `+∞` (parabolic) and wraps to `+a` (elliptic).
- **Exact Fix**: Residualize on reciprocal semi-major axis `1/a = 2/r - v^2/GM` (smooth and monotonic across `e = 1`).
- **Guard**: If an outer solver insists on `a`, return a smooth energy penalty `1e5 + 1e5 * (eps_f - eps_tgt)` whenever `a <= 0 or e >= 1.0`.

### 3. Discontinuous Earth Entry Interface (EI) FPA Cliff
- **Symptom**: Return-burn / free-return solvers targeting `FPA` at `alt = 121.92 km` oscillate violently or fail to reduce residual.
- **Root Cause**: Whenever a perturbation nudges vacuum perigee above `121.92 km`, the `EI_ALT_KM` terminal event never triggers, creating a discontinuous cliff in the Jacobian.
- **Exact Fix**: Target smooth **vacuum Earth perigee** `hp_e` first (e.g., `~47 km` yields `FPA ≈ -6.10°` at `121.92 km` EI). Once converged, check actual EI `fpa_chk` and apply a 1-step outer linear update: `hp_e_target += (target_fpa - fpa_chk) * 24.0`, then run final `DOP853` to the EI event.
- **Guard**: Clamp `hp_e_target` to `[10.0, 95.0]` km.

### 4. Circular Synodic Velocity Bias on Eccentric Moon Orbit
- **Symptom**: Halo/Lissajous initial conditions solved in the rotating frame drift off immediately in full DE440s ephemeris.
- **Root Cause**: Ignoring the instantaneous radial distance rate `d_dot = dot(r_m, v_m) / d` when converting between inertial and pulsating synodic velocities.
- **Exact Fix**: Include `(d_dot / d) * r_syn` in both forward (`v_puls = v_syn - (d_dot / d) * r_syn`) and inverse conversions (`targeting.py:solve_l2_halo_orbit`).
- **Guard**: Assert `r_syn_x` stays bounded around the target libration ratio (`L1 ≈ 0.849`, `L2 ≈ 1.168`).

### 5. Earth-Moon L1/L2 Lissajous / WSB Divergence Without Sun Tide
- **Symptom**: Fast warm-start solver (`_make_fast_propagator`) fails to find a bounded L1/L2 Lissajous/Halo half-revolution over 6–7 days, or returns wild $\Delta v$.
- **Root Cause**: `_make_fast_propagator` disables Sun gravity (`use_sun_and_planets=False`). At L1/L2 and WSB apogee, Sun tidal acceleration is a first-order dynamical force, not a tiny perturbation.
- **Exact Fix**: Construct a 4-body fast propagator (`Earth + Moon + Sun`, `use_sun_and_planets=True`, harmonics off) for any L1/L2, NRHO, SEL1/2, or WSB/BLT warm-start (`intl_lunar_missions.py:_shoot_lissajous_half_rev`, `ce5_full_mission.py:_make_4body_fast_prop`).
- **Guard**: Never reuse a Sun-free fast propagator on arcs with `r_earth > 300,000 km` lasting > 5 days.

### 6. 4-Body WSB Jacobian Chaos Without No-Moon Homotopy
- **Symptom**: Shooting directly from a 1.3–1.5M km WSB apogee to lunar perilune over ~40–60 days diverges regardless of `diff_step`.
- **Root Cause**: Close gravitational bending near the Moon produces extreme sensitivity on long ballistic return legs.
- **Exact Fix**: Use the 4-stage gravity homotopy from Recipe 4:
  1. Scan departure epoch ±15 d in **no-Moon** (`Earth+Sun`) propagator, filtering `out_min_moon > 80,000 km`.
  2. Shoot Cartesian Moon hit in no-Moon propagator.
  3. Continue into 4-body (`Earth+Moon+Sun`) Cartesian hit.
  4. Refine to `(hp, inc, jd_p)` perilune elements, then polish with a full 8×8 HPOP TCM at `LOI - 4 d`.

### 7. Wrong Orbital Plane / Huge Δv from Single Nodal Branch
- **Symptom**: Direct lunar transfer converges with unexpectedly high plane-change $\Delta v$ or fails to reach the target lunar inclination.
- **Root Cause**: For a given Earth launch inclination `inc_e` and Moon declination `dec_m`, `sin(u) = sin(dec_m) / sin(inc_e)` has **two** valid solutions: `u1 = asin(sin_u)` (ascending) and `u2 = pi - u1` (descending). Checking only one picks the wrong node.
- **Exact Fix**: Generate and score **both** `u1` and `u2` branches in `_build_transfer_candidates`, including small `dargp` offsets (`-4°, +2°`), before starting `least_squares`.

### 8. Immediate False Event Trigger at `t = 0`
- **Symptom**: Apsis (`perilune`/`perigee`), latitude-crossing, or `y_syn = 0` event terminates immediately with `t_end ≈ 0.0 s`.
- **Root Cause**: The spacecraft starts numerically on (or within floating-point tolerance of) the zero-crossing surface, or passes it during the very first step.
- **Exact Fix**: Either **pre-propagate `min_wait_s` without events** before attaching the terminal event (`_propagate_to_lunar_apsis`, `_propagate_to_earth_apsis`), or guard the event callback with `if t_s < min_t_s: return -1e5` (keeping the sign consistent with `direction`).
- **Guard**: Verify event crossing time `t_ev >= min_wait_s` and check `len(seg.t_events[0]) > 0` before trusting the event state.

### 9. Non-Monotonic / Overlapping Timestamps at Centered Finite Burns
- **Symptom**: Trajectory plots show backward zig-zags, WebUI scrubber glitches, or CSV monotonicity audit fails right before a major burn.
- **Root Cause**: A centered finite burn starts at `jd_p - 0.5 * t_burn`, overlapping the end of the preceding coast segment that ran all the way to `jd_p`.
- **Exact Fix**: Always call `trim_segment_before_epoch(prev_segment, jd_ign, r_ign, v_ign, mass_kg)` on the prior coast segment and skip index `0` when concatenating consecutive event legs (`seg_find.jd_tdb[1:]`).
- **Guard**: Run `audit_trajectory.py` to catch any `dt <= 0` row.

### 10. Low-Thrust (22–44 N) Finite-Burn LOI Crashing or Saturating `max_burn_s`
- **Symptom**: Small-thruster lunar orbiters (e.g., Lunar Prospector 44 N, GRAIL 22 N) dive below the lunar surface during LOI or clip at the default burn-duration cap.
- **Root Cause**: Long burns (30–60 min) accumulate substantial gravity loss and lower perilune mid-burn; default `max_burn_s` (~5500 s) may also be too short.
- **Exact Fix**: Target a higher pre-LOI arrival perilune (`175–200 km` vs final 55–100 km science altitude), increase `max_burn_s` (e.g., `6500 s`), and perform an apolune **perilune trim** before multi-burn PRM lowering.

### 11. DOP853 Step Collapse on Discontinuous Atmosphere or Shadow
- **Symptom**: Low-perigee Earth-grazing arcs or eclipse-crossing transfers run orders of magnitude slower or fail 5-day reversibility checks.
- **Root Cause**: Piecewise-constant atmospheric scale height jumps (`C^0` only) or step-function binary eclipse (`0` or `1`) violate smoothness assumptions of 8th-order Runge-Kutta.
- **Exact Fix**: Use `C^1` `PchipInterpolator` on `log(rho)` with smooth `tanh` clamping below `100 km`, and dual Earth+Moon conical umbra/penumbra disk-overlap shadow factors (`forces.py`).
- **Guard**: Verify `verify_hpop.py` passes both sunlit (`< 1e-4 km`) and eclipse-crossing (`< 5e-2 km`) 5-day reversibility checks.

### 12. Lunar-Tide Earth Perigee Collapse on High-Apogee Phasing Orbits
- **Symptom**: Rescue or high-apogee phasing orbits (e.g., DRO-A/B) spontaneously re-enter Earth's atmosphere after 1–2 revolutions.
- **Root Cause**: Solar/lunar third-body torques shift eccentricity at high apogee, pulling Earth perigee below ~120 km.
- **Exact Fix**: Schedule a small perigee-raising burn at apogee (e.g., raising `hp_earth` from ~525 km to `>= 2,000 km`) to buffer against lunar-tide perigee collapse.

### 13. Multi-Orbit LLO Sampling Aliasing & 100,000 km WebUI RK4 Spikes
- **Symptom**: 3D WebUI displays massive radial spikes (`~100,000 km`) in low lunar orbit (LLO) or nonsensical trajectories during lunar surface stay.
- **Root Cause**: Coarse export steps spanning more than one third of the local orbital period (`dt > 0.35 * T_local`) cause the WebUI's free-fall RK4 smoother to diverge; running RK4 on stationary surface/landing phases also sends the lander falling through the Moon.
- **Exact Fix**:
  - In `hpop`, keep LLO `dense_step_s` well below `0.1 * T_local` (typically `120–300 s` for a 2-hour LLO).
  - In `webui/build_data.py` and `smooth_trajectories.py`, skip RK4 on `surface`/`sampling`/`stay`/`landed`/`descent`/`ascent` phases, and fall back to osculating lunar-plane arc interpolation whenever `r_m_min < 12000 km` and `dt > 0.35 * T_local`.
- **Guard**: `audit_trajectory.py` flags any non-surface interval with `dt_s > 0.35 * T_local`.

### 14. Burn-to-Coast Phase Color Bleed & Lost Maneuver Boundaries
- **Symptom**: Short finite burns (e.g., Artemis II TLI) visually stretch straight orange/red burn lines across thousands of kilometers of coasting, or downsampling erases brief burns.
- **Root Cause**: Downsamplers drop the first/last point of a phase segment, or dense smoother inserts intermediate coast points tagged with the preceding burn's phase.
- **Exact Fix**: Always force-keep every phase boundary (`phase[i-1] != phase[i]` or `phase[i+1] != phase[i]`) inside `_adaptive_downsample`, and assign intermediate smoothed points between a burn end and coast start to the **coast** phase.

### 15. Mass Budget, Staging Jettison & Branch-Mass Drift
- **Symptom**: Spacecraft finishes a mission with negative propellant margin (`mass < dry_mass`), or child branch + parent branch masses exceed pre-separation mass.
- **Root Cause**: Forgetting to deduct stage dry mass/jettisons, passing stale `mass_kg` into a post-burn segment instead of `seg_burn.final_mass`, or double-counting fuel during finite-burn shooting.
- **Exact Fix**: Thread `m_cur = seg.final_mass` strictly sequentially through every segment; explicitly record stage separations and branch splits; assert `m_final >= sc.dry_mass_kg` (with a clear tolerance for engineering-estimated initial wet masses).
- **Guard**: Run `audit_trajectory.py --dry-mass <kg>` on every mission CSV.
