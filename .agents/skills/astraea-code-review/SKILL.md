---
name: astraea-code-review
description: >-
  Conduct high-signal, zero-false-positive code reviews for the ASTRAEA (星轨志)
  repository. Combines a test-first + mental-mutation + five-dimension +
  anti-rubber-stamping review methodology with ASTRAEA's Python >=3.12 HPOP
  orbital-mechanics invariants, time-frame sync, flight-data provenance,
  offline 3D WebUI & bilingual i18n contract, GitHub Pages whitelist, and
  MISSIONS_TODO.md parity. Use whenever the user asks to review a diff, commit,
  PR, mission wave, module, pre-delivery change, or full-repository audit in
  ASTRAEA.
---

# ASTRAEA Code Review Skill

High-signal engineering review tailored to **ASTRAEA (星轨志)** (*Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas* — Python `>=3.12` HPOP orbital dynamics backend + Vanilla ES-module Three.js 3D WebUI + static GitHub Pages deployment).

## Core Principles

1. **Evidence before opinion**: Run the applicable verification gates first; never give an evidence-free "LGTM".
2. **Test-first & mutation mindset**: Inspect tests and validation gates before trusting the implementation; verify tests would actually catch a regression.
3. **Regression vs. pre-existing**: Clearly separate defects **introduced by this change** from **pre-existing debt**.
4. **Zero false positives against ASTRAEA baseline**: Respect Python `>=3.12`, zero-bundler offline Three.js WebUI, and all explicit exemptions in [ASTRAEA Review Contract](./references/astraea_contract.md).
5. **Token discipline**: Inspect diffs and targeted line ranges (`<= 150` lines per `read_file`) instead of dumping whole files; run single clean commands without unnecessary shell chaining.

---

## Review Modes

Select the mode based on the user's request:
- **Diff / Module Review (Default)**: Follow Steps 1–5 below for uncommitted changes, a commit range, a PR, a mission wave, or specific files.
- **Full-Repo Sharded Audit Mode** (when asked to audit the entire repository / 全仓审查): Do **not** read the whole codebase sequentially in a single context window. Follow the **Full-Repo Sharded Audit Procedure** at the end of this skill (run repo-wide gates first → fan out parallel `research` subagents across subsystem shards → spot-verify every `blocking` finding → deduplicate into one prioritized report).

---

## Review Procedure

### Step 1: Collect Scope & Map Subsystems

Identify the exact review target (uncommitted diff, staged diff, commit range, or user-specified files):
- Run `git status --short` and `git diff --stat` (or `git diff <base>..HEAD --stat`) to map changed files to ASTRAEA subsystems:
  - `hpop/src/lunar_hpop/` — core physics (`constants.py`, `time_frames.py`, `elements.py`, `ephemeris.py`, `gravity.py`, `forces.py`, `propagator.py`, `targeting.py`, `interplanetary.py`) and mission modules
  - `hpop/scripts/` & `hpop/tests/` — batch runners, verification scripts, and unit/regression tests
  - `hpop/outputs/` — trajectories (`.csv`), CCSDS OEM v2.0 (`.oem`), summaries (`summary.json`/`summary.md`), validation JSON, and plots
  - `webui/` — 6 JS modules (`app.js`, `astro.js`, `spacecraft.js`, `starfield.js`, `i18n.js`, `i18n_data_en.js`), `build_data.py`, `check_consistency.py`, `serve.py`, `smooth_trajectories.py`, `registry/`, `assets/`, `data/`, `vendor/`
  - `papers/`, `MISSIONS_TODO.md`, `.github/workflows/`, `.agents/skills/`
- Read only the relevant diff hunks and immediate surrounding context.
- Read [ASTRAEA Review Contract](./references/astraea_contract.md) for every subsystem touched by the change. For new mission solvers or targeting logic, cross-check `.agents/skills/spacecraft-trajectory-reconstruction/SKILL.md` as needed.

### Step 2: Run Applicable Automated Gates

Run only the checks relevant to the touched files (use single clean commands; on Windows from repo root, invoke `.\hpop\.venv\Scripts\python.exe`):

- **Touched any `.py` file**:
  ```powershell
  .\hpop\.venv\Scripts\python.exe -m compileall -q hpop\src hpop\scripts hpop\tests webui\build_data.py webui\check_consistency.py webui\serve.py webui\smooth_trajectories.py .agents\skills\spacecraft-trajectory-reconstruction\scripts\audit_trajectory.py
  ```
  - If `ruff` is installed (optional `[dev]` extra; `line-length = 120`, `target-version = "py312"`), run it on changed `.py` files.
- **Touched `hpop/src/`, `hpop/tests/`, or `webui/serve.py`**:
  - Offline unit & regression suite (matches `.github/workflows/ci.yml`, works without `pytest` or `de440s.bsp`):
    ```powershell
    $env:PYTHONPATH="hpop\src"; .\hpop\.venv\Scripts\python.exe -m unittest discover -s hpop\tests -v
    ```
  - Offline core physics & time-frame check (CI-safe, no `de440s.bsp` required):
    ```powershell
    .\hpop\.venv\Scripts\python.exe hpop\scripts\verify_core_offline.py
    ```
- **Touched core dynamics (`ephemeris.py`, `gravity.py`, `forces.py`, `propagator.py`, `targeting.py`, `interplanetary.py`, `time_frames.py`, `constants.py`)**:
  - Full DE440s physics & numerical accuracy suite:
    ```powershell
    .\hpop\.venv\Scripts\python.exe hpop\scripts\verify_hpop.py
    ```
- **Added or regenerated mission trajectory CSVs (`hpop/outputs/trajectories/*.csv`)**:
  ```powershell
  .\hpop\.venv\Scripts\python.exe .agents\skills\spacecraft-trajectory-reconstruction\scripts\audit_trajectory.py hpop\outputs\trajectories\<MISSION>_full.csv --dry-mass <DRY_KG>
  ```
  *(Pass `dry_mass - 0.1` for 0-burn pure ballistic probes.)*
- **Touched any `webui/*.js` file**:
  - Check **each** of the 6 frontend ES modules **individually** (`node --check` only parses the first file argument if multiple paths are passed):
    - `node --check webui/app.js`
    - `node --check webui/astro.js`
    - `node --check webui/spacecraft.js`
    - `node --check webui/starfield.js`
    - `node --check webui/i18n.js`
    - `node --check webui/i18n_data_en.js`
- **Touched `webui/`, `MISSIONS_TODO.md`, or `.github/workflows/deploy-pages.yml`**:
  - Declarative registry, offline vendor/CDN, mission JSON schema, trajectory monotonicity, phase fallback, image existence & `MISSIONS_TODO.md` parity gate:
    ```powershell
    .\hpop\.venv\Scripts\python.exe webui\check_consistency.py
    ```
- **Touched `webui/data/missions/*.json`, `webui/i18n_data_en.js`, `webui/registry/phase_styles.json`, or `webui/build_data.py`**:
  - Verify zero CJK (`[\u4e00-\u9fff]`) leaks in English dossier fields (`MISSION_DESC_EN` and `translateDataStringToEn`) matching the `Verify Mission JSON Schema & English Dossier Parity` step in `.github/workflows/ci.yml`.

If a gate cannot be executed (e.g., `de440s.bsp` absent, `ruff` not installed, read-only review), explicitly report **Not run (<reason>)**—never imply it passed.

### Step 3: Test-First & Mental Mutation Audit

Inspect test coverage for the changed behavior before deep-diving into style:
1. **Behavior vs. tautology**: Do tests assert physical/numerical invariants, boundary cases, and error paths, or merely echo mocked internals?
2. **Mental Mutation Check**: For each critical guard or calculation touched (e.g., `dry_mass_kg` exhaustion & forwarding in finite burns, `DE440Ephemeris` atomic snapshot & SPK bound clamping, leap-second / $\Delta T$ epoch transitions, `solve_ivp` wait-arc event handling, `webui/serve.py` `_is_resolved_path_forbidden()` path/suffix blocking, `check_consistency.py` parity checks), ask: *"If I inverted this condition or deleted this guard, would an existing or new test fail?"*
3. Flag missing regression tests as `important` (or `blocking` if guarding a physics-corruption, security, CI, or Pages-deployment redline).

### Step 4: Five-Dimension Audit (Against ASTRAEA Contract)

Audit every changed file across these five dimensions, cross-checking [references/astraea_contract.md](./references/astraea_contract.md):

1. **Orbital Physics & Numerical Invariants**
   - Internal `km / s / kg` units; planetary radii, flattening, and gravitational constants imported strictly from `lunar_hpop.constants`.
   - `JD TDB` ↔ `UTC` uses IERS 1972–2026+ leap seconds + USNO 1957–1972 $\Delta T$ (never hardcoded `37.0`), synchronized between `hpop/src/lunar_hpop/time_frames.py` and `webui/astro.js`.
   - Pines spherical harmonics `threading.local()` thread safety, $C^1$ Hermite truncation fade, WGS-84 / IAU 2015 oblate-ellipsoid drag altitude, thread-safe ephemeris cache, no discontinuous step-gated `solve_ivp` events, 7D mass strictly `> dry_mass`, and CCSDS OEM v2.0 `META_START..META_STOP` block splitting.
2. **Engineering Provenance, Full-Lifecycle & Flight-Data Verification**
   - Zero fabricated spacecraft parameters; explicit annotation of engineering estimates ($C_R$, $C_D$, area); verifiable DOI/NTRS/agency references.
   - Full-lifecycle propagation to the last documented milestone (no artificial truncation after transfer/LOI; no invented undocumented burns).
   - Real flight ephemeris search (JPL Horizons / NAIF / PDS / ESA PSA / JAXA DARTS / ISRO PRADAN / CNSA) either quantitatively compared on a common frame/epoch or explicitly logged as "no public trajectory data" with searched sources in `summary.json` / `summary.md`.
3. **3D WebUI, Bilingual i18n & Deployment Contract**
   - Single source of truth from HPOP outputs (zero frontend two-body Kepler approximation); `smooth_trajectories.py` uses `jd_tdb_to_utc_iso` and defaults to lunar JSONs only.
   - Mission onboarding completeness: `webui/assets/spacecraft/<ID>.jpg`, `webui/registry/spacecraft_images.json` & `phase_styles.json` (zero raw `snake_case` fallback), `webui/build_data.py` metadata/IDs, `webui/spacecraft.js` 3D assembly, `webui/i18n_data_en.js` English dossier & zero CJK leaks.
   - Offline `webui/vendor/three/` intact, zero external CDN links in runtime HTML/JS, `.github/workflows/deploy-pages.yml` whitelist synced, `hpop/outputs/` ↔ `webui/data/` fresh.
4. **Security, Cross-Platform Portability & Repo Governance**
   - `webui/serve.py`: binds `127.0.0.1` by default, blocks directory listing, dotfiles, path traversal (`is_relative_to`), and script suffixes (`.py/.sh/.bat/.ps1`), sends `X-Content-Type-Options: nosniff`.
   - Cross-platform `ubuntu-latest` CI portability: zero hardcoded Windows paths (`D:\...`, `.venv/Lib/site-packages`) or Windows-only binaries (`curl.exe`).
   - `MISSIONS_TODO.md` updated in the same change (checkboxes, IDs, header summary counts); zero committed `.pdf`, `*.bsp`, large `flight_ephem/` binaries, media files, or 404 `.pdf` links in `papers/README.md`.
5. **Performance, Readability & Maintainability**
   - Frontend performance: RAF paused in `dossier` view, fallback textures `.dispose()`d on real texture load, no duplicate `updateViewDependentScales()` in the playback loop.
   - Code clarity & scope: adheres to `ruff` (`line-length = 120`, `py312`), stays scoped to the task, clear failure modes, no swallowed exceptions silently corrupting orbits or benchmarks.

### Step 5: Deliver Structured Review Report

Use the exact severity levels and report structure below. Every finding must include **`file:line`**, **concrete risk/impact**, and a **minimal fix direction**.

- **`blocking`**: Violates an ASTRAEA hard redline (physics/time-frame/unit corruption, `audit_trajectory.py` / `verify_hpop.py` / `check_consistency.py` / CI failure, security vulnerability, CJK leak in EN dossier, external CDN, copyrighted PDF/large binary commit, or confirmed bug).
- **`important`**: Missing regression test for risky logic, edge-case or numerical stability hazard, missing flight-data search record, WebUI performance regression, or notable maintainability risk.
- **`nit`**: Small clarity, formatting, or documentation polish; non-blocking.

#### Output Format

```markdown
## Review Verdict: [APPROVE | APPROVE WITH NITS | REQUEST CHANGES]

### 1. Scope & Verification Evidence
- **Scope**: <files / commits / missions reviewed>
- **Gates**:
  - `compileall`: <PASS / FAIL / N/A>
  - `unittest` (`hpop/tests`): <PASS (X ran) / FAIL / Not run (reason) / N/A>
  - `verify_core_offline.py` / `verify_hpop.py`: <PASS / FAIL / Not run (reason) / N/A>
  - `audit_trajectory.py`: <PASS (<missions>) / FAIL / N/A>
  - `node --check` (6 JS modules): <PASS / FAIL / N/A>
  - `webui/check_consistency.py`: <PASS / FAIL / N/A>
  - English dossier CJK-leak check: <PASS / FAIL / Not run / N/A>
  - `ruff`: <PASS / FAIL / Not run (not installed) / N/A>

### 2. Findings (Introduced by This Change)
#### Blocking
- `[file:line]` **<Title>** — <Concrete defect & quantified/reproducible impact>. **Fix**: <Minimal fix>.
*(Write "None." if none.)*

#### Important
- ...

#### Nit
- ...

### 3. Test & Mutation Check Summary
- <Which critical invariants/branches are verified vs. which mutations would currently slip through.>

### 4. Pre-existing Issues Noted (Non-blocking)
- <Only if directly encountered nearby; otherwise omit.>

### 5. Delivery Reminders
- <Only include applicable items: e.g., run `webui/build_data.py` to refresh `webui/data/`; run `webui/check_consistency.py`; sync `MISSIONS_TODO.md` checkboxes and summary totals; confirm `.github/workflows/deploy-pages.yml` whitelist covers any new `webui/` asset/module; hard-refresh `webui/serve.py` and confirm 0 console / 0 failed requests.>
```

---

## Full-Repo Sharded Audit Procedure

Use this mode when the user requests a complete codebase audit ("全仓审查" / "audit the whole repo"). It preserves depth while preventing context-window dilution.

### Phase A: Repo-Wide Automated Gates (Main Agent)

Run all repo-wide gates from Step 2 before spawning subagents so every shard starts with verified baseline facts:
1. `compileall` across `hpop/src`, `hpop/scripts`, `hpop/tests`, `webui/*.py`, and `audit_trajectory.py`
2. `unittest discover -s hpop/tests -v` (`PYTHONPATH=hpop/src`)
3. `hpop/scripts/verify_core_offline.py` (and `hpop/scripts/verify_hpop.py` if `hpop/data/de440s.bsp` exists)
4. Individual `node --check` on all 6 `webui/*.js` modules
5. `webui/check_consistency.py`
6. English dossier zero-CJK-leak check (matching `.github/workflows/ci.yml`)
7. Optional `ruff` check (if installed) and `audit_trajectory.py` spot-check on representative or recently modified mission CSVs

### Phase B: Parallel Subsystem Shards (`research` Subagents)

Launch parallel read-only `research` subagents (3 shards for a **Core Audit** [Shards 1–3]; 5 shards for a **Full Audit** [Shards 1–5]). Give every subagent:
- Exact shard file ownership (no overlapping files)
- Instruction to read [references/astraea_contract.md](./references/astraea_contract.md) first and honor its **Anti-False-Positive Rules**
- Instruction to search with targeted `rg` patterns and read in `<= 150`-line slices
- Instruction to return only verified findings with `file:line`, severity (`blocking`/`important`/`nit`), concrete impact, minimal fix, and a brief mutation/test-gap note

| Shard | Scope | Primary Audit Focus |
| :--- | :--- | :--- |
| **1. Core HPOP Engine & Tests** | `hpop/src/lunar_hpop/{constants,time_frames,elements,ephemeris,gravity,forces,propagator,targeting,interplanetary,plotting}.py`, `hpop/tests/`, `hpop/scripts/{verify_core_offline,verify_hpop,setup_data}.py` | Units & constants, `time_frames` leap-second/$\Delta T$ math, Pines thread safety & $C^1$ fade, oblate-ellipsoid drag, ephemeris atomic cache & SPK clamping, `solve_ivp` event callbacks, 7D dry-mass guard, OEM v2.0 splitting, unit/mutation gaps |
| **2. 3D WebUI Frontend** | `webui/{app,astro,spacecraft,starfield,i18n,i18n_data_en}.js`, `webui/index.html`, `webui/promo_ce5.html`, `webui/styles.css` | `astro.js` ↔ `time_frames.py` parity, zero Kepler faking, zero external CDN, i18n/CJK leaks, 3D model registration & fallbacks, RAF pause in `dossier`, texture `.dispose()`, loop perf, XSS/DOM safety |
| **3. Build, Server, Registry & CI** | `webui/{build_data,check_consistency,serve,smooth_trajectories}.py`, `webui/registry/`, `.github/workflows/`, `.gitignore`, `MISSIONS_TODO.md`, `papers/README.md` | `serve.py` path/suffix/loopback security, `smooth_trajectories.py` UTC & lunar-only guard, `deploy-pages.yml` whitelist, `ubuntu-latest` portability (no Windows paths/tools), copyright/binary hygiene, `papers/README.md` dead `.pdf` links |
| **4. Lunar & Inner-Planet Missions** | `hpop/src/lunar_hpop/{missions,apollo_missions,artemis_missions,capstone_mission,ce5_full_mission,chandrayaan1_mission,danuri_mission,intl_lunar_missions,lro_lcross_missions,us_lunar_missions,mars_missions,magellan_mission,mercury_classic_missions,bepicolombo_mission,venus_*missions}.py` | Hardcoded physical constants vs `lunar_hpop.constants`, step-gated `solve_ivp` events, hardcoded `37.0` s TDB offset, dry-mass forwarding, provenance citations, flight-data benchmark honesty, Windows-only paths |
| **5. Outer-Planet, Small-Body & Scripts** | `hpop/src/lunar_hpop/{pioneer,voyager,galileo,cassini,juno,juice,europa_clipper,new_horizons}_mission*.py`, `small_body_*.py`, `hpop/scripts/{run_*,validate_*,fetch_*}.py` | Same domain redlines as Shard 4 plus SEP 7D mass conservation, multi-GA/SOI patching guards, cross-platform script portability, swallowed exceptions |

### Phase C: Verification, Deduplication & Consolidated Report (Main Agent)

1. **Direct spot-verification**: Before reporting any `blocking` finding (or surprising `important` finding) from a subagent, open the exact `file:line` with `read_file` to confirm it is real and not a misread or anti-false-positive item.
2. **Deduplicate & prioritize**: Merge overlapping findings across shards; classify every finding as **Blocking / Important / Nit** grouped by subsystem (for a full-repo baseline audit, replace "Introduced by This Change" with "Repository Audit Findings by Subsystem").
3. **Explicit coverage accounting**: Clearly state which shards were audited in full vs. pattern-scanned/sampled, and summarize every gate result from Phase A. If the consolidated report is long, present it as a structured Markdown artifact and summarize only the top action items in chat.
