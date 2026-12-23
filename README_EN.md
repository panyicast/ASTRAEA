# ASTRAEA · 星槎纪年

<p align="center">
  <b><a href="README_EN.md">English</a></b> &nbsp;|&nbsp; <a href="README.md">简体中文</a>
</p>

**Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas**  
*High-Precision Full-Lifecycle Orbital Dynamics Reconstruction & 3D Interactive Atlas for Humanity's Extraterrestrial Missions*

> **Live 3D WebUI (Bilingual CN / EN)**: [https://panyicast.github.io/ASTRAEA/](https://panyicast.github.io/ASTRAEA/)

**ASTRAEA** is a unified high-precision orbital dynamics reconstruction platform and interactive 3D mission-control visualization system covering humanity's extraterrestrial spaceflight history (Lunar, Mars & Interplanetary, Lagrange-point, and deep-space missions).

Every mission in ASTRAEA is grounded in **authoritative engineering parameters**, **full-lifecycle 7D variable-mass finite-burn numerical integration**, **quantitative validation against real flight ephemerides (JPL Horizons / NAIF / official flight reports)**, and a **zero-Kepler-shortcut 3D WebUI** where every displayed trajectory point and telemetry readout comes directly from HPOP numerical integration.

---

## Key Features

- **Full-Lifecycle High-Precision Dynamics**: Goes far beyond transfer arcs—reconstructing launch/injection, mid-course corrections (TCM/DSM), orbit insertion (LOI/MOI), multi-spacecraft / lander separations, long-duration science & relay orbits (Halo / DRO / NRHO / ELFO / SSO), zero-propellant aerobraking spirals, sample return, extended flybys (Sun-Earth L2 / asteroid), and end-of-mission impacts or EDL landings.
- **7D Variable-Mass Finite-Burn Engine**: Integrates true engine thrust and specific impulse ($I_{sp}$) from NASA SP/NTRS, JPL DESCANSO, ESA/JAXA/ISRO/CNSA reports, and peer-reviewed papers, recording ignition/cutoff UTC, burn duration, propellant consumption, total $\Delta v$, and gravity loss.
- **Quantitative Flight-Ephemeris Validation**: Cross-checks reconstructed trajectories in identical frames and time scales (`JD TDB`) against JPL Horizons, NAIF/PDS, and official flight reports, reporting 3D position/velocity RMSE, orbital element residuals, and maneuver accuracy.
- **Bilingual 3D Mission-Control WebUI (`中文 / EN`)**: Built directly on HPOP outputs with instant Chinese/English switching, seamless reference-frame switching (`EME2000` / `LCI` / `Earth-Moon Synodic` / `Sun-Earth Synodic` / `Helio ICRF` / `Mars MCI`), 1:1 true scale vs. visual scale, multi-branch spacecraft tracking, burn highlights, live telemetry HUD, and clickable literature citations.
- **Standardized Aerospace Outputs**: Exports 21-column engineering trajectory CSVs, **CCSDS OEM v2.0** (`.oem`) ephemerides, 4-panel verification figures (`.png`), and structured JSON/Markdown audit summaries.

---

## Mission Coverage (252 / 252 · 100% Complete Atlas)

> See [`MISSIONS_TODO.md`](MISSIONS_TODO.md) for the complete historical catalog (1958–2026+).

| Domain | Countries / Agencies | Completed | Highlighted Missions |
| --- | --- | :---: | --- |
| **1. Lunar Exploration (100%)** | China / USA / USSR-Russia / Japan / ESA / India / Israel / Korea / UAE | **110** | Chang'e-1–6, Queqiao 1/2, DRO-A/B, Apollo 8–17, LRO/LCROSS, GRAIL, LADEE, CAPSTONE, Artemis I/II, Luna 1–25, Zond 3–8, Hiten, SMART-1, Kaguya, Chandrayaan-1/2/3, Danuri, SLIM, Ranger/Surveyor/Lunar Orbiter/Pioneer |
| **2. Mars Exploration (100%)** | China / USA / USSR-Russia / UAE / ESA / India / Japan | **44** | Tianwen-1 & Zhurong, MAVEN, Hope, Mars Express, MOM, MRO, Mars Odyssey, ExoMars TGO, Perseverance, Curiosity, InSight, Viking 1/2, MGS, ESCAPADE, Nozomi, MMX, Mars 1–7, Mariner 4/6/7/9 |
| **3. Venus Exploration (100%)** | USSR / USA / ESA / Japan | **28** | Magellan, Venus Express, Akatsuki, Mariner 2/5, Pioneer Venus 1/2, IKAROS, Soviet Venera 1–16 & Vega 1/2 |
| **4. Mercury Exploration (100%)** | USA / ESA-JAXA | **3** | Mariner 10, MESSENGER, BepiColombo |
| **5. Outer Planets & Interstellar (100%)** | USA / ESA | **10** | Pioneer 10/11, Voyager 1/2, Galileo, Cassini, Juno, New Horizons, JUICE, Europa Clipper |
| **6. Small Bodies (100%)** | China / USA / ESA / Japan | **22** | Tianwen-2, Rosetta, Dawn, Hayabusa 1/2, OSIRIS-REx, DART, Lucy, Psyche, Hera, Stardust, Deep Impact (incl. 7 SEP missions) |
| **7. Solar & Deep-Space Observatories (100%)** | USA / ESA / Russia-Germany / India | **35** | JWST, Euclid, Gaia, Roman, Parker Solar Probe, Solar Orbiter, SOHO, STEREO-A/B, Kepler, Spitzer, TESS, Aditya-L1, IMAP |
| **Total** | — | **252** | All 252 missions live in 3D WebUI (`webui/data/missions/`) |

<p align="center">
  <img src="hpop/outputs/figures/00_all_10_missions_overview.png" alt="Chinese Lunar Exploration 10 Missions Overview" width="49%" />
  <img src="hpop/outputs/figures/TIANWEN_1_overview.png" alt="Tianwen-1 Mars Full-Lifecycle Reconstruction Overview" width="49%" />
</p>

---

## High-Precision Dynamics Engine (`hpop/`)

| Component | Implementation |
| --- | --- |
| **Units, Frames & Time** | Internal `km` / `s` / `kg`; EME2000/ICRF, Heliocentric & target-centered ICRF; `JD TDB` integration with IERS 1972–2026+ leap seconds & USNO 1957–1972 $\Delta T$ table synced across `time_frames.py` and `webui/astro.js` |
| **Precision Ephemeris** | JPL `DE440s` (`jplephem` + thread-safe atomic-snapshot $C^2$ cubic spline cache, SPK-bound clamped) for Earth, Moon, Sun, and major planets |
| **Gravity Fields** | Singularity-free Pines normalized Cartesian spherical harmonics (`threading.local()` workspace & $C^1$ Hermite fade): Earth EGM96 $8\times 8$, Moon LP165P/GRAIL $8\times 8$, Mars GMM-3 $8\times 8$, Venus MGNP180U $6\times 6$, Mercury HgM008 $6\times 6$ |
| **Perturbations** | Multi-body third-body gravity + dual-cone umbra/penumbra SRP + smooth $C^1$ oblate-ellipsoid atmospheric drag (WGS-84 / IAU 2015) + 1PN relativistic correction + Mars aerobraking spiral model |
| **Integrator & Exports** | SciPy `DOP853` (`rtol = 1e-10 ~ 1e-11`), smooth continuous event callbacks, 7D variable-mass finite-burn propagator (with dry-mass exhaustion guard), differential-correction targeters & multi-block `CCSDS OEM v2.0` exports |

---

## Quick Start

### 1. Launch the 3D Interactive WebUI (Out of the Box)

- **Live Online (GitHub Pages)**: [https://panyicast.github.io/ASTRAEA/](https://panyicast.github.io/ASTRAEA/) (English link: `?lang=en`)

Pre-built lightweight trajectory packages for all 252 missions are already included in `webui/data/missions/`. To run locally:

- **Windows**: Double-click [`start_webui.bat`](start_webui.bat)
- **CLI** (Python 3.12+):

```bash
python webui/serve.py
```

Select a year in Prologue or start the Chronicle. Use the arrow keys to browse and B to search. The Atlas offers reference frames and camera controls. Select a maneuver in the Dossier to inspect it in 3D. Deep links accept `?view=chronicle&mission=APOLLO_11`, `?view=3d` and `?view=dossier`.

The opening and Apollo 11 chapter use AI illustrations. The Dossier retains mission image credits. The Atlas plays HPOP trajectory exports.

### 2. Set Up the Python HPOP Environment

The Python dynamics backend lives in `hpop/` and uses [`uv`](https://docs.astral.sh/uv/) (Python `>= 3.12`):

```bash
cd hpop

# 1. Install dependencies
uv sync

# 2. Download & initialize JPL DE440s ephemeris and Earth/Moon/Mars gravity fields
uv run python scripts/setup_data.py

# 3. Run HPOP physics & numerical accuracy verification suite
uv run python scripts/verify_hpop.py

# 4. Run offline core checks & regression unit tests
uv run python scripts/verify_core_offline.py
uv run python -m unittest discover -s tests -v

# 5. Check WebUI catalog, registry & MISSIONS_TODO.md consistency
uv run python ../webui/check_consistency.py
```

### 3. Reconstruct Missions, Validate & Audit

```bash
cd hpop

# Run mission reconstruction batches
uv run python scripts/run_all_missions.py        # 10 Chinese Lunar missions
uv run python scripts/run_apollo_missions.py     # 9 Apollo crewed missions
uv run python scripts/run_us_lunar_missions.py   # US robotic lunar & Artemis missions
uv run python scripts/run_intl_lunar_missions.py # International lunar missions
uv run python scripts/run_mars_missions.py       # 9 Mars missions (parallel workers)

# Quantitative JPL Horizons validation for Mars missions
uv run python scripts/validate_mars_missions.py

# Automated trajectory CSV audit (monotonicity / NaN / mass / impact / aliasing)
uv run python ../.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py \
  outputs/trajectories/<MISSION>_full.csv --dry-mass <DRY_KG>

# Rebuild 3D WebUI data packages
cd ..
uv run --directory hpop python webui/build_data.py
```

---

## Repository Structure

```text
.
├── README.md                         # Project overview & guide (Chinese)
├── README_EN.md                      # Project overview & guide (English)
├── AGENTS.md                         # Dynamics laws, 3D WebUI spec & collaboration guidelines
├── MISSIONS_TODO.md                  # Master catalog & progress tracker (1958–2026+)
├── start_webui.bat                   # One-click Windows launcher for 3D WebUI
├── hpop/                             # Core Python HPOP dynamics & reconstruction package
│   ├── src/lunar_hpop/               # Force models, DOP853 propagator, targeters & mission runners
│   ├── scripts/                      # Data setup, physics verification, batch runners & Horizons validators
│   ├── tests/                        # Regression unit test suite (unittest)
│   ├── data/                         # Ephemeris, gravity fields & flight ephemeris caches (git-ignored)
│   └── outputs/                      # Trajectory CSVs, CCSDS OEM v2.0, figures & summary reports
├── webui/                            # Bilingual Three.js 3D WebUI, i18n, consistency checker & local server
├── papers/                           # Authoritative literature & parameter indexes (no copyrighted PDFs)
└── .agents/skills/                   # Trajectory reconstruction skill, solver recipes & audit scripts
```

---

## Data Provenance & Open-Source Compliance

- **Engineering Provenance**: All spacecraft masses, propulsion specs, epochs, and orbital elements are sourced from NASA SP/NTRS, JPL DESCANSO, agency flight reports, and peer-reviewed publications indexed under [`papers/`](papers/). Any unavailable secondary perturbation parameters ($C_R$, $C_D$, area) are explicitly flagged as typical engineering estimates in code and exported metadata.
- **Copyright & Large-File Hygiene**: No copyrighted PDFs, large binary ephemerides (`de440s.bsp`), or raw tracking archives are committed to Git; all base ephemerides and gravity models can be reproduced automatically via `hpop/scripts/setup_data.py`.

---

## Contributing

Contributions covering new extraterrestrial mission reconstructions, flight-ephemeris benchmarks, and 3D WebUI enhancements are welcome. Please read [`AGENTS.md`](AGENTS.md) before submitting PRs, verify that `verify_hpop.py` and `audit_trajectory.py` pass, and keep [`MISSIONS_TODO.md`](MISSIONS_TODO.md) synchronized.
