# Validation, Export Contracts & Tracking Checklist

## 1. Core HPOP Physics & Numerical Verification Suite

Whenever you touch core dynamics (`ephemeris.py`, `gravity.py`, `forces.py`, `propagator.py`, `targeting.py`), run from `hpop/`:

```bash
uv run python scripts/verify_hpop.py
```

Required passing thresholds:

| Check | Threshold | What It Catches |
| --- | --- | --- |
| Historical time frames & leap seconds | 1959/1969/1972/1977 round-trip & rotation matrices | Broken leap-second table, TDB/UTC drift |
| DE440s sanity | `356k <= d_Moon <= 407k km`, `147M <= d_Sun <= 153M km` | Corrupted SPK, wrong units, bad TDB offset |
| Pines gradient (Earth/Moon/Mars 8×8, Venus/Mercury 6×6: general, N/S poles) | `rel_err < 1e-8` & all finite | Sign flips, normalization bug, polar singularity |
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
- **Lunar / Cislunar CSV** (`<MISSION>_full.csv` & `<MISSION>__<branch_id>.csv`): 21 columns (`epoch_utc, jd_tdb, phase, mass_kg`, EME2000 `r/v`, LCI `r/v`, Synodic `r`, `r_earth_km, r_moon_km`).
- **Interplanetary / Inner-Planet / Outer-Planet / Small-Body CSV**: Retains the core required columns (`epoch_utc, jd_tdb, phase, mass_kg`, EME2000 `r/v`, `r_earth_km, r_moon_km`) plus heliocentric ICRF state and target-body radial distances (e.g., `r_sun_km`, `r_venus_km`, `r_mars_km`, `r_mercury_km`, `r_jupiter_km`, `r_saturn_km`, `r_uranus_km`, `r_neptune_km`, `r_target_km`). `audit_trajectory.py` automatically detects and checks sub-surface penetration on any present planetary/solar distance column (`Earth`, `Moon`, `Venus`, `Mars`, `Mercury`, `Jupiter`, `Saturn`, `Uranus`, `Neptune`, `Sun`).

### 3.2 Companion Outputs
- **`CCSDS OEM v2.0` (`.oem`)**: Standard ephemeris exchange file for external validation / STK / GMAT interop, automatically split into separate `META_START..META_STOP` blocks across impulsive velocity jumps, finite-thrust burns, and epoch gaps (CCSDS 502.0-B-2).
- **Verification plot (`.png`)**: Overview in EME2000 + Synodic + LCI + altitude/mass profiles.
- **Summary report (`summary.json` & `summary.md`)**: Bilingual (CN/EN) metadata, spacecraft parameters with provenance labels (measured vs. engineering estimate), sorted `maneuvers` list (`maneuver_to_dict`), and historical-vs-HPOP `benchmarks` table.

## 4. 3D WebUI Integration (4-File Checklist & Gate)

1. **Authoritative Photo**: Download official/public-domain spacecraft imagery into `webui/assets/spacecraft/<MISSION_ID>.jpg` via the Wikimedia Commons API (`action=query&prop=imageinfo&iiprop=url&iiurlwidth=1200`) with an explicit `User-Agent` header.
2. **`webui/build_data.py` (4 Registries)**:
   - `SPACECRAFT_IMAGES`: file, CN/EN tags & captions, credit, source URL.
   - `PHASE_STYLE_RULES`: extract all unique `phase` values from the new CSV(s) first and register bilingual `(phase, name_cn, name_en, color)` entries for every new phase.
   - `*_MISSION_META`: bilingual metadata, spacecraft specs, and clickable references.
   - `*_ids`: append mission IDs in chronological order.
3. **`webui/spacecraft.js` & `webui/i18n_data_en.js`**: Add procedural 3D model + `createSpacecraftAssembly` dispatch in `spacecraft.js` (note: domain-generic fallbacks exist for deep-space probes, space telescopes, CubeSats, and planetary orbiters, but every new mission should register a dedicated model), and English mission description in `i18n_data_en.js`.
4. **Incremental Build & Gate Verification** (from repo root; always chain `node --check` per file):
   ```bash
   .\hpop\.venv\Scripts\python.exe webui\build_data.py --only-inner <MISSION_IDS...>
   node --check webui\app.js && node --check webui\astro.js && node --check webui\spacecraft.js && node --check webui\i18n_data_en.js
   ```
   Confirm `webui/data/catalog.json` mission count matches `MISSIONS_TODO.md` and every new `webui/data/missions/<ID>.json` has **zero** fallback phase labels (`p['name_cn'] != p['phase']`).

## 5. Repository Sync & Hygiene

- Update `MISSIONS_TODO.md` **in the same change**: check off `[x]`, append mission ID in backticks (e.g., ``(`MISSION_ID`)``), and refresh the top summary table totals and date.
- Never commit copyrighted PDFs (or dead `.pdf` links in `papers/README.md`), `.venv/`, `__pycache__/`, `*.log`, `videos/`, `*.mp4`, `*.wav`, or large binary SPK kernels (`de440s.bsp`).
- Keep `pypdf` under `[project.optional-dependencies] papers` in `hpop/pyproject.toml` (not a core runtime dependency).
- Never hardcode machine-local absolute paths or Windows-only commands (always use `pathlib.Path(__file__).resolve()` and `shutil.which`).
