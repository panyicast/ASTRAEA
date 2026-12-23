# ASTRAEA Review Contract (Project-Specific Invariants)

Consult the sections relevant to the files touched in the diff. Any violation of a **Hard Redline** below is a `blocking` finding.

---

## 1. Python >=3.12, Dependencies & Cross-Platform CI Hard Redlines

- **Runtime & tooling** (`hpop/pyproject.toml`): `requires-python = ">=3.12"`, core dependencies `numpy>=1.26`, `scipy>=1.13`, `jplephem>=2.21`, `matplotlib>=3.8`; optional `[papers]` (`pypdf>=4.0`), `[dev]` (`pytest>=8.0`, `ruff>=0.6`); `ruff` config `line-length = 120`, `target-version = "py312"`.
- **Cross-platform portability (`ubuntu-latest` CI)**:
  - NEVER hardcode local machine absolute paths (`D:\...`, `C:\Users\...`), Windows-only executables (`curl.exe`), or `.venv/Lib/site-packages`. Always resolve paths via `pathlib.Path(__file__).resolve()` and executables via `shutil.which` / `sys.executable`.
- **Offline CI compatibility** (`.github/workflows/ci.yml`):
  - `hpop/tests/` (`python -m unittest discover -s hpop/tests -v`) and `hpop/scripts/verify_core_offline.py` MUST run offline on `ubuntu-latest` with only `numpy`, `scipy`, `jplephem` installed and **without** `de440s.bsp`.
  - Keep `hpop/data/gravity/` compact spherical-harmonic JSON tables intact so offline Pines gravity tests pass.

---

## 2. Orbital Dynamics, Time Frames & HPOP Numerical Invariants

- **Units & single source of physical constants**:
  - Internal computation units are strictly `km`, `s`, `kg` (convert to `m/s`, `N`, `days` only at report/UI boundaries).
  - Planetary radii, flattening, and gravitational parameters (`GM_*`, `R_*`, `F_EARTH`, `F_MARS`, etc.) MUST be imported from `lunar_hpop.constants`. Never redefine constants in scripts, mission modules, or validators.
- **Coordinate frames & time scales**:
  - Default integration frame is inertial `EME2000/ICRF` (geocentric, or heliocentric/target-centric ICRF for interplanetary missions); conversions to `LCI`, `Synodic`, and `VNB` must be lossless.
  - Ephemeris/integration uses `JD TDB`; historical logs, JSON events, and exported files use `UTC ISO-8601` (`Z` suffix).
  - `JD TDB` ↔ `UTC` MUST use the built-in **IERS 1972–2026+ leap-second table** and **USNO 1957–1972 $\Delta T$ nodes**. NEVER hardcode `37.0` s or format `JD TDB` directly as UTC.
  - **Backend/frontend time-frame parity**: `hpop/src/lunar_hpop/time_frames.py` and `webui/astro.js` MUST stay synchronized whenever leap-second or $\Delta T$ tables change.
- **HPOP force model & thread safety**:
  - Pines normalized spherical harmonics (`gravity.py`) MUST keep pole-safe Cartesian recursion, `threading.local()` thread-safe workspaces, and $C^1$ cubic Hermite smooth truncation fade (`10–12 r_ref` / `26–30 r_ref`)—never $C^0$ jumps.
  - Earth and Mars atmospheric drag MUST compute altitude above the WGS-84 / IAU 2015 oblate ellipsoid (not spherical radius) and maintain $C^1$ smooth density interpolation.
  - `DE440Ephemeris` sliding-window spline caches MUST preserve atomic snapshot swaps under concurrency and clamp preload windows to SPK bounds (`_spk_jd_min`/`_spk_jd_max`).
- **Numerical integration, events & burns**:
  - Final production trajectories use `DOP853` (`rtol=1e-10..1e-11`).
  - **No discontinuous step-gated `solve_ivp` events**: NEVER write `if t_s < min_t_s: return ±1e5` inside event callbacks. Use two-phase wait-arc propagation or smooth `terminal=False` events with post-filtering.
  - **7D variable-mass finite burns**: Major maneuvers use real thrust & $I_{sp}$, recording ignition/cutoff UTC, duration, propellant used, $\Delta v$, and `gravity_loss_ms`.
  - **Mass & trajectory conservation**: Final mass strictly `> dry_mass_kg` (and `dry_mass_kg` must be forwarded through centered burn helpers); timestamps strictly monotonic; zero `NaN`/`Inf`; zero body-penetration collisions; multi-branch separations conserve `m_parent_after + m_child = m_parent_before` (verified by `audit_trajectory.py`).
  - **CCSDS OEM v2.0 export**: `export_ccsds_oem` MUST split separate `META_START..META_STOP` blocks across impulsive velocity jumps, finite-thrust burns, and time gaps (CCSDS 502.0-B-2).

---

## 3. Engineering Provenance, Full-Lifecycle & Flight-Data Verification

- **Zero-fabrication provenance**:
  - Wet/dry/stage masses, thrust, $I_{sp}$, launch/maneuver epochs, and target orbital elements MUST come from authoritative sources (NASA SP/NTRS, JPL DESCANSO, peer-reviewed papers in `papers/`, agency bulletins) and retain verifiable citations (DOI / NTRS ID / report ID) in mission metadata.
  - Missing secondary perturbation parameters ($C_R$, $C_D$, effective area) may use typical aerospace values ONLY when explicitly labeled as engineering estimates in code comments and exported JSON metadata.
- **Full-lifecycle propagation**:
  - NEVER artificially truncate a mission right after transfer or initial orbit insertion when authoritative records cover subsequent phases (science orbit, separations, landing, sample return, extended L1/L2/DRO/asteroid cruise, aerobraking, or controlled impact).
  - Never fabricate undocumented maneuvers; document extrapolation boundaries transparently for long quasi-periodic coasts.
- **Real flight ephemeris audit & quantitative comparison**:
  - Every mission must be checked across public archives (JPL Horizons, NAIF/PDS, ESA PSA, JAXA DARTS, ISRO PRADAN, CNSA/GRAS, NTRS/paper state tables).
  - When real flight trajectory data (full or partial) is available, archive reproducibly under `hpop/data/flight_ephem/` (untracked if large) and compute same-frame, same-epoch quantitative errors (position/velocity RMSE & max, orbital-element deltas, event-time & $\Delta v$ deltas) into `summary.json`, `summary.md`, validation `.png`, and WebUI `benchmarks`.
  - When confirmed unavailable, NEVER silently omit the search: record the searched sources and "no public trajectory data" conclusion explicitly in `summary.json` / `summary.md`, and compare against official report/paper milestones.

---

## 4. 3D WebUI, Declarative Registry, Bilingual i18n & Performance

- **Single source of truth (zero frontend Kepler faking)**:
  - Every rendered orbit point, body state, maneuver arc, and telemetry value MUST derive from HPOP exports. NEVER approximate trajectories in JS using two-body Keplerian formulas.
  - `webui/smooth_trajectories.py` MUST convert UTC via `lunar_hpop.time_frames.jd_tdb_to_utc_iso` and default to lunar mission JSONs only (preventing unintended edits to deep-space/interplanetary JSONs).
- **Mission onboarding & declarative registry parity**:
  - Archival image saved locally at `webui/assets/spacecraft/<MISSION_ID>.jpg` (official/public-domain via Wikimedia Commons API with compliant `User-Agent`, no hotlinking).
  - Declarative JSON registries in `webui/registry/spacecraft_images.json` and `webui/registry/phase_styles.json` updated (no duplicate keys, 4-element phase rules, every CSV `phase` covered with CN+EN labels so zero raw `snake_case` fallbacks occur).
  - `webui/build_data.py` mission metadata & domain ID list updated; `webui/data/catalog.json` and `webui/data/missions/<ID>.json` rebuilt so `hpop/outputs/` and `webui/data/` stay consistent (`tof_days`, `total_dv_ms`, `converged`, numeric maneuver `jd`, equal-length trajectory arrays, monotonic `jd`).
  - `webui/spacecraft.js` registers a dedicated procedural 3D model in `createSpacecraftAssembly`.
  - `webui/i18n_data_en.js` supplies English mission descriptions (`MISSION_DESC_EN`) and string translations (`translateDataStringToEn`) with **zero CJK (`[\u4e00-\u9fff]`) leaks** across all English dossier fields (checked by `.github/workflows/ci.yml`).
- **JS syntax & runtime safety**:
  - All 6 frontend modules (`app.js`, `astro.js`, `spacecraft.js`, `starfield.js`, `i18n.js`, `i18n_data_en.js`) MUST pass individual `node --check`.
  - `catalog.json` `textures` keys MUST match every `./assets/textures/<file>` referenced in `webui/app.js` and exist on disk when declared `true`.
- **Frontend performance discipline**:
  - Do not call `updateViewDependentScales()` redundantly within the same playback frame in `webui/app.js`.
  - Pause the `requestAnimationFrame` 3D render loop when switching to the `dossier` view.
  - `.dispose()` fallback planetary textures after real textures finish loading.

---

## 5. Local Server Security, Offline Vendor & GitHub Pages Deployment

- **`webui/serve.py` security invariants**:
  - Default bind host remains `127.0.0.1` (loopback).
  - `NoCacheHTTPRequestHandler` MUST enforce `_is_resolved_path_forbidden()` on `send_head`, `do_GET`, and `do_HEAD`:
    - Block dotfiles, `:`, trailing `.` or space, script suffixes (`.py`, `.pyc`, `.pyo`, `.sh`, `.bat`, `.ps1`), and path traversal outside `webui/` via `resolved.is_relative_to(root)`.
  - `list_directory()` MUST return `403` (directory listing disabled).
  - `end_headers()` MUST emit `X-Content-Type-Options: nosniff` and `no-cache` headers for code/data files (`.html`, `.js`, `.mjs`, `.css`, `.json`).
- **Offline vendor & zero runtime external CDN**:
  - Local Three.js modules (`webui/vendor/three/three.module.js`, `OrbitControls.js`) MUST remain present and referenced locally.
  - Runtime HTML (`webui/index.html`, `webui/promo_ce5.html`) and JS MUST contain zero external CDN URLs (`cdn.jsdelivr.net`, `unpkg.com`, `cdnjs.cloudflare.com`, `fonts.googleapis.com`).
- **GitHub Pages static whitelist** (`.github/workflows/deploy-pages.yml`):
  - Any new top-level runtime JS file, CSS file, HTML page, or asset directory under `webui/` MUST be added to the `for item in ...` whitelist in `deploy-pages.yml`, and `deploy-pages.yml` MUST NOT copy build/server `.py` scripts or dotfiles into `_site/`.

---

## 6. Repository Governance, `MISSIONS_TODO.md` & Open-Source Hygiene

- **`MISSIONS_TODO.md` single source of progress**:
  - Every newly completed mission or platform milestone MUST update `MISSIONS_TODO.md` in the same change: check `[x]`, include exact `` `MISSION_ID` ``, and update domain rows + `合计` totals so `webui/check_consistency.py` arithmetic & catalog parity pass.
- **Open-source copyright & large-file hygiene** (`.gitignore` + `AGENTS.md` §7):
  - NEVER commit copyrighted academic `.pdf`/`.PDF` files, `*.bsp` ephemeris binaries, large `hpop/data/flight_ephem/` raw archives, `.venv/`, `__pycache__/`, `*.log`, `videos/`, `*.mp4`, `*.wav`, or `_site/`.
  - `papers/README.md` MUST NOT contain broken 404 links pointing to gitignored `.pdf` files; retain Markdown indices, DOIs/official URLs, and reproducible download scripts only.

---

## 7. Explicit Anti-False-Positive Rules (Do NOT Flag These)

Do **not** suggest or flag any of the following in ASTRAEA:
- Using Python 3.12 features (`X | Y` unions, `list[str]`, `match/case`, `str.removeprefix`, `Path.is_relative_to`, `dataclass(slots=True)`).
- Keeping the WebUI as zero-bundler Vanilla ES modules with vendored `webui/vendor/three/` (do not suggest adding React/Vue/TypeScript/Vite/CDN links).
- Build-time download mirror URLs inside `webui/build_data.py` (`TEXTURE_SOURCES`)—these only run locally to fetch textures into `webui/assets/textures/`, not in browser runtime HTML/JS.
- Tracking compact spherical-harmonic JSON tables under `hpop/data/gravity/` (~12 KB total; explicitly un-ignored via `!hpop/data/gravity/` for offline CI).
- Auditing 0-burn passive/ballistic probes (e.g., Luna 1, Ranger, SHIN'EN) with `audit_trajectory.py --dry-mass <dry_mass - 0.1>` when propellant mass is `0 kg`.
- Engineering-estimated secondary perturbation parameters ($C_R$, $C_D$, effective area) **when explicitly annotated as estimates** in code and metadata.
- Retaining domain fallback 3D spacecraft models in `webui/spacecraft.js` (intentional safety net; only flag if a *newly added* mission forgot its dedicated model registration).
