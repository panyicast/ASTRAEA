---
name: spacecraft-trajectory-reconstruction
description: >-
  End-to-end engineering playbook for high-precision dynamical reconstruction of
  historical or planned spacecraft trajectories (cislunar, libration-point,
  low-energy WSB/BLT, low-thrust SEP, multi-branch separation, and interplanetary
  transfers) using N-body HPOP physics, 7D variable-mass finite burns, and
  multi-stage differential correctors. Use when adding a new spacecraft mission
  reconstruction, designing or debugging orbit targeting/shooting solvers,
  troubleshooting DOP853/ephemeris/finite-burn/sampling failures, or validating
  exported trajectories and 3D WebUI data.
---

# Spacecraft Trajectory Reconstruction Skill

Battle-tested engineering playbook distilled from **ASTRAEA (星轨志)**'s **164 reconstructed multi-domain missions** (Lunar, Mars, Venus, Mercury, Outer Planets/Interstellar, Small Bodies including 7D SEP & solar sails, and Solar/Deep-Space Observatories), designed to make future cislunar and interplanetary reconstructions faster, cleaner, and numerically rock-solid.

## Core Ironclad Invariants

1. **Internal units**: Strictly `km`, `s`, `kg`. Convert to `m/s`, `N`, or `days` only at reporting/UI boundaries.
2. **Time & frames**: Integrate in `JD TDB` in inertial `EME2000/ICRF` (or heliocentric ICRF for interplanetary cruise). Export logs/events in `UTC ISO-8601` with `Z`. Transform losslessly to `LCI`, pulsating `Synodic`, and `VNB` for analysis/visualization.
3. **Zero-fabrication provenance**: Launch/wet/dry/stage masses, engine thrust, $I_{sp}$, and key historical epochs must cite authoritative sources (NASA SP/NTRS, JPL DESCANSO, peer-reviewed papers, agency bulletins). Secondary perturbation defaults ($C_R$, $C_D$, effective area) must be flagged explicitly as engineering estimates.
4. **Full-lifecycle propagation**: Never truncate right after transfer/LOI when authoritative records cover extended operations (phasing, science orbits, separations, landings, return/reentry, L1/L2/DRO/asteroid extensions, or controlled impact). Propagate to the last documented milestone; never invent undocumented maneuvers.
5. **7D variable-mass finite burns**: Prefer integrating `[r, v, m]` with real thrust/$I_{sp}$ and explicit attitude laws (`PROGRADE_VNB`, `RETROGRADE_LCI`, `PROGRADE_LCI`, `VNB_VEC`, `INERTIAL_VEC`), recording ignition/cutoff UTC, duration, propellant used, $\Delta v$, and gravity loss.
6. **Single source of truth for visualization**: Frontend/WebUI tracks must come from HPOP outputs with adaptive curvature-preserving sampling—never two-body Kepler approximations.

## 6-Phase End-to-End Reconstruction Workflow

### Phase 1: Authoritative Data Gathering & Spec Lock
- Register primary papers/reports (DOI, NTRS ID, official report ID) in the project literature index (e.g., `papers/`).
- Lock a typed spacecraft spec (`SpacecraftConfig`: wet/dry/stage masses, thrust, $I_{sp}$, reference area, $C_R$, $C_D$, engine name) and historical timeline (launch, TLI, TCMs, LOI/HOI, separations, landings, TEI, EI/impact).
- Note staging jettisons and multi-spacecraft split masses so mass conservation holds across every branch.

### Phase 2: Force Model & Warm-Start Hierarchy Setup
Read [force-model-and-numerics.md](./references/force-model-and-numerics.md) when configuring or tuning the propagator:
- Use JPL `DE440s` (or full `DE440` for early 1958–1960s / outer-planet missions) with a $C^2$ cubic-spline sliding-window cache.
- Use non-singular Pines normalized spherical harmonics (pole-safe Cartesian recursion, `threading.local()` thread-safe workspaces) with $C^1$ Hermite smooth degree fade (`10–12 r_ref` for $n>2$, `26–30 r_ref` for $n=2$) during cislunar cruise.
- Ensure all perturbations inside DOP853 are smooth ($C^1$ `PchipInterpolator` on `log(rho)` with `tanh` clamping below 100 km and WGS-84 / IAU 2015 oblate-ellipsoid altitude for Earth & Mars; dual Earth+Moon conical umbra/penumbra shadow).
- Keep a lightweight fast propagator (`_make_fast_propagator`, `RK45` + `save_dense=False`) for shooting iterations, and promote final arcs to full HPOP (`DOP853`, `rtol=1e-10..1e-11`, `save_dense=True`).

### Phase 3: Select Solver Recipe by Mission Archetype
Read [targeting-and-solvers.md](./references/targeting-and-solvers.md) for the exact differential corrector matching your mission regime:

| Mission Archetype | Core Solver Strategy | Reference Recipe |
| --- | --- | --- |
| Direct lunar arrival | Dual nodal branch (`u1`, `pi - u1`) -> 3D Moon-center hit -> `(hp, inc, tof/argp)` polish -> optional TCM at `0.35 * TOF` | Recipe 1 |
| Multi-burn apsis capture / lowering (LOI, PRM, EBN) | Optimize `1/a` (or specific energy $\varepsilon$), not `a`; for 22–44 N thrusters elevate perilune to 175–200 km before LOI + apolune trim | Recipe 2 |
| Free-return & Earth Entry Interface (EI) | Target smooth vacuum perigee `hp_e` (avoids EI-event cliff), then 1-step outer FPA sensitivity update | Recipe 3 |
| Weak Stability Boundary / BLT | 4-stage gravity homotopy: no-Moon departure scan -> no-Moon shoot -> 4-body continuation -> perilune elements -> full-HPOP TCM at `LOI - 4 d` | Recipe 4 |
| EML1/L2 Halo, Lissajous, 9:2 NRHO, DRO | Pulsating synodic frame + **mandatory Sun tidal gravity**; half-period `y_syn = 0` crossing or quarter-period multiple shooting | Recipe 5 |
| Sun-Earth L1/L2 extended mission | Backward manifold / 4-body shooting + post-separation avoidance burn (`hp_earth >= 800 km`) | Recipe 5 |
| Low-thrust SEP spiral | 3-body RK45 7D continuous thrust -> Oberth perigee-centered thrusting -> full-HPOP lunar resonance capture | Recipe 6 |
| Powered descent, controlled impact & multi-branch | Wait-guarded event crossing -> 7D lunar-retrograde gravity turn with low-alt radial blend -> `surface_ev`; `SpacecraftBranch` mass/epoch split | Recipes 7 & 8 |
| Interplanetary multi-GA & SOI patching (Mercury/Venus/Outer) | Heliocentric ICRF cruise (`interplanetary.py`) + B-plane/TCM differential correction + planetocentric SOI switch for capture/aerobraking | Recipe 9 |
| Direct planetary atmospheric entry & multiprobe release | Steep impact hyperbola (`_backprop_entry_interface_aim`, `r_p_virt ~ 4500 km`, starting at `135 km`, drag-free backprop) + sequential probe mass drops + bus retardation burn | Recipe 10 |
| Lander/balloon separation + bus deflection / relay flyby | Pre-deflection safe-altitude target (`R_body + 400 km`, avoiding VIRA/Mars drag backprop) + **4-pass damped `v_inf_ref` iteration** for post-separation deflection burn | Recipe 11 |
| High-speed comet/small-body flyby & photonic/passive probes | Local Horizons target ephemeris + `dense_step_s = 15.0 s` over `jd_ca ± 0.15 d` (`60–80 km/s` encounters); continuous photonic SRP acceleration (IKAROS) or 0-burn ballistic (SHIN'EN) | Recipe 12 |

### Phase 4: Full-Lifecycle Propagation & 7D Finite-Burn Splicing
- Center major apsis burns around the nominal node by propagating `-0.5 * t_burn` backward, integrating 7D forward for `t_burn`, and trimming the preceding coast segment via `trim_segment_before_epoch` (which guards `jd_cutoff <= seg.jd_tdb[0]`) so timestamps stay strictly monotonic.
- Always guard `solve_ivp` shooting evaluations with `make_impact_events` and catch `RuntimeError` inside residual callbacks (returning `np.full(n, 1e4)`).
- **Never** use discontinuous step-gated event callbacks (`if t_s < min_t_s: return ±1e5`)—SciPy's root-finder can false-trigger at `min_t_s`. Always guard apsis/latitude/plane-crossing events via **two-phase wait-arc propagation** (`min_wait_s` without events, then attach terminal event) or **smooth non-terminal events** (`terminal=False`) with post-filtering.
- Track separated modules/subsatellites with independent `SpacecraftBranch` records (`<MISSION>__<branch>.csv`) conserving `m_parent_after + m_child = m_parent_before`.
- `export_ccsds_oem` automatically splits trajectories into separate `META_START..META_STOP` blocks across impulsive velocity jumps, finite-thrust burns, and time gaps (CCSDS 502.0-B-2).

### Phase 5: Automated Physics & Trajectory QC
Read [validation-and-export.md](./references/validation-and-export.md) for pass thresholds and export contracts.
1. If any core dynamics file (`ephemeris.py`, `gravity.py`, `forces.py`, `propagator.py`, `targeting.py`) was edited, run:
   ```bash
   uv run python scripts/verify_hpop.py
   ```
   (from `hpop/`).
2. Audit every exported CSV with [audit_trajectory.py](./scripts/audit_trajectory.py):
   ```bash
   uv run python ../.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py outputs/trajectories/<MISSION>_full.csv --dry-mass <DRY_KG>
   ```
3. Verify the mission's historical vs. reconstructed benchmark table (epochs, perilune/apolune, inclination, $\Delta v$, propellant margin > 0 kg, EI FPA / landing lat-lon, `converged == True`).

### Phase 6: Standardized Export, 4-File WebUI Gate & Tracking
- Export `.csv`, `CCSDS OEM v2.0` (`.oem`), verification `.png`, `validation.json`, and `summary.json` / `summary.md` (bilingual CN/EN fields).
- **4-File WebUI Gate**:
  1. Download official spacecraft photo to `webui/assets/spacecraft/<ID>.jpg` (via Wikimedia Commons API with explicit `User-Agent`).
  2. Register all 4 blocks in `webui/build_data.py` (`SPACECRAFT_IMAGES`, `PHASE_STYLE_RULES` for every unique CSV `phase`, `*_MISSION_META`, `*_ids`).
  3. Add procedural 3D model + factory dispatch in `webui/spacecraft.js` and English description in `webui/i18n_data_en.js`.
  4. Run incremental rebuild (e.g., `webui/build_data.py --only-inner <IDS>`), verify chained single-file `node --check webui/app.js && node --check webui/astro.js && node --check webui/spacecraft.js && node --check webui/i18n_data_en.js`, and assert zero fallback phase labels (`name_cn != phase`).
- Synchronize `MISSIONS_TODO.md` in the same change (check off `[x]`, add mission ID, refresh top summary counts).

## Top High-Frequency Pitfalls (Quick Reference)

For all 24 detailed entries and code guards, read [pitfalls-and-diagnostics.md](./references/pitfalls-and-diagnostics.md).

| Symptom | Root Cause | Immediate Fix |
| --- | --- | --- |
| Solver hangs or crashes in shooting loop | Uncaught surface impact / tiny RK step | Attach `make_impact_events`; catch `RuntimeError` and return penalty vector `1e4` |
| Event false-triggers at `t_min` boundary | Discontinuous `if t_s < t_min: return ±1e5` gate | Use two-phase wait-arc propagation or smooth `terminal=False` event with post-filtering |
| `least_squares` diverges across LOI/VOI | Semi-major axis `a` blows up at `e = 1` | Residualize on `1/a` or specific energy $\varepsilon$ instead of `a` |
| EI return solver oscillates wildly | Discontinuous cliff when `hp > 121.92 km` | Target smooth vacuum perigee `hp_e`, then 1-step outer FPA update |
| Halo/Lissajous drifts away in < 1 rev | Missing `(d_dot/d) * r_syn` or Sun tide | Use pulsating synodic velocity AND enable `use_sun_and_planets=True` |
| WSB/BLT Jacobian fails to converge | Moon gravity chaos on 100-day arc | Run 4-stage homotopy starting from no-Moon (`Earth+Sun`) scan |
| Backprop inside Venus/Mars atmosphere explodes | VIRA/Mars drag destabilizes backward `DOP853` (`h < 300 km`) | Target `R_body + 400 km` pre-deflection, or drag-free steep-hyperbola `_backprop_entry_interface_aim` |
| Post-separation bus deflection misses flyby distance | Single-pass `v_inf` estimate shifts under finite burn | Run 4-pass damped `v_inf_ref` iteration (`0.5 * old + 0.5 * (v_defl_end - v_planet_sep)`) |
| High-speed comet flyby (`77–79 km/s`) misses CA | Coarse cruise step skips narrow closest approach | Force `dense_step_s = 15.0` across `jd_ca ± 0.15 d` |
| Timestamp jump/overlap at finite burn | Coast segment overlaps centered burn start | Call `trim_segment_before_epoch(prev_seg, jd_ign, r_ign, v_ign, mass_kg)` |
| 22–44 N LOI impacts Moon or hits `max_burn_s` | Long burn gravity loss pulls perilune down | Aim higher pre-LOI perilune (175–200 km), raise `max_burn_s`, trim at apolune |
| WebUI shows raw `snake_case` phase names | New CSV `phase` missing from `PHASE_STYLE_RULES` | Extract unique `phase` from CSVs and register bilingual labels before `build_data.py` |
| WebUI shows 100,000 km spikes in LLO | Multi-orbit gap (`dt > 0.35 * T_local`) fed to RK4 | Increase LLO sampling density (`audit_trajectory.py` flags this); guard RK4 |

## Reference Map

- [force-model-and-numerics.md](./references/force-model-and-numerics.md) — Ephemeris caching, Pines gravity, smooth SRP/drag, DOP853/RK45 tiering, 7D finite burns, interplanetary scaling.
- [targeting-and-solvers.md](./references/targeting-and-solvers.md) — 12 battle-tested shooting & continuation recipes covering cislunar, inner/outer planetary, entry, deflection, comet, and sail archetypes.
- [pitfalls-and-diagnostics.md](./references/pitfalls-and-diagnostics.md) — Full 24-item catalog of real bugs and numerical traps mined from ASTRAEA.
- [validation-and-export.md](./references/validation-and-export.md) — Verification thresholds, benchmark tolerances, lunar & interplanetary CSV/OEM/JSON/WebUI contracts, and TODO sync.
- [audit_trajectory.py](./scripts/audit_trajectory.py) — Standalone CLI trajectory CSV auditor (NaN/Inf, monotonicity, mass, Earth/Moon/Venus/Mars/Mercury/Jupiter/Saturn/Uranus/Neptune/Sun sub-surface, LLO aliasing, jump checks).
