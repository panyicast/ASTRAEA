# Validation, Export Contracts & Tracking Checklist

## 1. Core HPOP Physics & Numerical Verification Suite

Whenever you touch core dynamics (`ephemeris.py`, `gravity.py`, `forces.py`, `propagator.py`, `targeting.py`), run from `hpop/`:

```bash
uv run python scripts/verify_hpop.py
```

Required passing thresholds:

| Check | Threshold | What It Catches |
| --- | --- | --- |
| DE440s sanity | `356k <= d_Moon <= 407k km`, `147M <= d_Sun <= 153M km` | Corrupted SPK, wrong units, bad TDB offset |
| Pines gradient (Earth 8×8 & Moon 8×8: general, N pole, S pole) | `rel_err < 1e-8` & all finite | Sign flips, normalization bug, polar singularity |
| 2-body conservation (10 d, `rtol=1e-12`) | `|dE/E| < 1e-11`, `|dh/h| < 1e-11` | Integrator/RHS wiring bugs |
| Full-HPOP 5-day sunlit reversibility | `pos_err < 1e-4 km`, `vel_err < 1e-7 km/s` | Time-dependent rotation/ephemeris asymmetry |
| Full-HPOP 5-day eclipse-crossing reversibility | `pos_err < 5e-2 km` | Discontinuous shadow/SRP derivative glitches |
| Shadow & drag sanity | `nu_umbra == 0`, `nu_lit == 1`, `0 < nu_pen < 1`, `rho(1200) == 0` | Geometry sign errors, atmosphere cutoff leak |

## 2. Mission-Level QC & Historical Benchmark Tolerances

Run [audit_trajectory.py](../scripts/audit_trajectory.py) on every exported primary and branch CSV:

```bash
uv run python ../.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py \
  outputs/trajectories/<MISSION>_full.csv --dry-mass <DRY_KG>
```

Check mission summary metrics (`historical` vs. `reconstructed`):

- `converged == True` for every shooting solver stage.
- **Timing**: Major maneuver epochs within official reporting window (typically `< 15 min` for direct Apollo/Chang'e, `< 1–6 h` for multi-month WSB/SEP).
- **Perilune / Apolune altitude**: Typically `< 5–20 km` error on target science/capture orbits; `< 100 m` for precision EI vacuum perigee.
- **Inclination**: Typically `< 0.5°–1.0°` (unless historical data only gives approximate bands).
- **$\Delta v$ & Propellant**: Compare total $\Delta v$ and burn-by-burn breakdown; verify remaining `mass_kg >= dry_mass_kg` with zero unexplained jumps.
- **EI / Landing**: Check EI flight-path angle (`|ΔFPA| < 0.1°`) or landing/impact selenographic latitude/longitude against official site coordinates.

## 3. Standardized Artifact Export Contract

### 3.1 Trajectory CSV Columns
Every primary (`<MISSION>_full.csv`) and branch (`<MISSION>__<branch_id>.csv`) CSV uses these exact 21 columns:

```text
epoch_utc,jd_tdb,phase,mass_kg,
x_eme2000_km,y_eme2000_km,z_eme2000_km,
vx_eme2000_kms,vy_eme2000_kms,vz_eme2000_kms,
x_lci_km,y_lci_km,z_lci_km,
vx_lci_kms,vy_lci_kms,vz_lci_kms,
x_synodic_km,y_synodic_km,z_synodic_km,
r_earth_km,r_moon_km
```

### 3.2 Companion Outputs
- **`CCSDS OEM v2.0` (`.oem`)**: Standard ephemeris exchange file for external validation / STK / GMAT interop.
- **Verification plot (`.png`)**: Overview in EME2000 + Synodic + LCI + altitude/mass profiles.
- **Summary report (`summary.json` & `summary.md`)**: Bilingual (CN/EN) metadata, spacecraft parameters with provenance labels (measured vs. engineering estimate), sorted `maneuvers` list (`maneuver_to_dict`), and historical-vs-HPOP `benchmarks` table.

## 4. 3D WebUI Integration (`webui/`)

1. Register phase metadata (bilingual `name_cn`/`name_en` and color) and optional authoritative spacecraft image metadata in `webui/build_data.py`.
2. Run from `hpop/`:
   ```bash
   uv run python ../webui/build_data.py
   ```
   (Confirm `_adaptive_downsample` preserves all phase boundaries and keeps point budgets smooth for 60 fps.)
3. If any coarse arcs show chord artifacts, verify `webui/smooth_trajectories.py` runs cleanly without spiking LLO or moving surface phases.
4. Visually verify in browser: EME2000 / LCI / Earth-Moon Synodic / Sun-Earth Synodic switching, timeline scrubbing across maneuver burns, branch selector (if multi-spacecraft), telemetry panel (`tabular-nums`), and literature citations.

## 5. Repository Sync & Hygiene

- Update `MISSIONS_TODO.md` **in the same change**: check off `[x]`, append mission ID in backticks (e.g., ``(`MISSION_ID`)``), and refresh the top summary table totals and date.
- Never commit copyrighted PDFs, `.venv/`, `__pycache__/`, or large binary SPK kernels (`de440s.bsp`).
- Never hardcode machine-local absolute paths (always use `pathlib.Path(__file__).resolve()`).
