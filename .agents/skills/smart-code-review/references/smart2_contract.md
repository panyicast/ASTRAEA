# SMART 2.0 Review Contract (Project-Specific Invariants)

Consult the sections relevant to the files touched in the diff. Any violation of a **Hard Redline** below is a `blocking` finding.

---

## 1. Python 3.8.10 & Dependency Hard Redlines

- Every new `.py` file starts with `from __future__ import annotations`.
- All dataclasses use `from smart.compat import dataclass` (NEVER `from dataclasses import dataclass`, because Py3.8 lacks `slots=True`).
- NEVER use `zip(..., strict=True)` (use `smart.compat.zip_strict`).
- NEVER use Python 3.10+ `match/case` or runtime union syntax `isinstance(x, A | B)` (annotations with `from __future__ import annotations` are fine; runtime evaluation is not).
- **Zero prohibited dependencies**: no Qt / PySide, no third-party LLM SDK (`openai`, `anthropic`, etc.), no `PyYAML`. Core stack stays `numpy==1.24.4`, `scipy==1.10.1`, `spiceypy==6.0.0`, `tomli==2.0.1` + stdlib.
- JSON API outputs pass through `sanitize_json()` so NumPy scalars/arrays and `NaN`/`Inf` never break serialization.
- Tests accessing local `127.0.0.1` HTTP servers use `urllib.request.build_opener(urllib.request.ProxyHandler({}))` to bypass Windows system proxies.

## 2. Frontend Win7 ES2020 & Zero White-Screen Redlines

- Because `webui/static/js/main.js` statically imports every module, **one `SyntaxError` in any JS module white-screens the entire app**.
- Always verify with `.\.venv\Scripts\python.exe scripts/check_frontend_js.py` (`0 error(s)`).
- Inspect HTML string concatenation closely—especially ternaries like `(cond ? " disabled" : "")` followed by `>...`—for mismatched single/double quotes; prefer extracting local variables (`const dis = ...;`).
- **Forbidden ES2022+ APIs** (break Win7 Chrome 109 / Edge 109 / Firefox 115 ESR): `.toSorted(`, `.toReversed(`, `.toSpliced(`, `.with(`, `Object.hasOwn(`, top-level `await` in non-supported paths.
- **Zero external CDN**: no `unpkg`, `jsdelivr`, `googleapis`, `cdnjs`, or remote font/script links.
- **XSS safety**: all LLM/user markdown rendered via `webui/static/js/components/md_safe.js` (`escHtml()` first); never inject raw LLM text into `innerHTML`.
- **Layout safety**: Copilot drawer stays Overlay (`width: 420px; max-width: 92vw`), optional dock only at `>= 1600px`, never cramping Module 1 (3D Earth) or Module 5 (14 charts).

## 3. Architecture, Concurrency & Sandbox Isolation

- **Bridge vs. AI decoupling**:
  - AI SSE runs strictly via `_run_ai_sse` + `AiJobRegistry`; NEVER call `bridge.cancel()`.
  - `/api/ai/cancel` must bypass `_post_semaphore` and enforce `_check_same_origin()`.
  - L0 AI tools call service functions in-process; NEVER call `UnifiedEngineBridge.execute()`.
  - L1 sandbox runs via `SandboxEngineRunner` short-lived subprocess (`engine/smart_cli.py --request-file`) and verifies all output paths via `assert_sandbox_output_paths()` (`Path.resolve().relative_to()` inside `projects/<name>/runs/ai_whatif/<run_id>/`).
- `webui/server.py` `create_server()` must keep its 3-tuple return `(server, project_state, bridge)` (`ai_jobs` attached as `server.ai_jobs`).
- **Workspace zero-pollution**:
  - `record_run(..., sandbox=True)` or `module in ("ai", "ai_whatif")` MUST skip reading/writing `smart_project.json` (`latest_runs`, `updated_utc`) and `refresh_project_hashes()`.
  - Business modules (1/2/3/4/6) calling `record_run()` should pass `config_snapshot` for M4.2 Run Diff.
  - AI sessions live in `projects/<name>/ai_sessions/`, never in `runs/ai/`.
  - Note bidirectional sync `SHARED_TRACKING_CONFIG_KEYS` when editing `launch_window.json` / `tracking_arc.json`.
- **CAS & Agent Guardrails**:
  - L1/L2 proposals bind 5-tuple `(proposal_id, project_name, target_file, base_file_sha, expires_at_utc)` and re-verify active project + file SHA-256 before execution.
  - Any `propose_*` tool hit in `copilot_agent.py` MUST immediately trigger `PROPOSAL_PAUSE` (emit SSE `event: proposal` and stop the auto-loop).
  - `calc_orbital_tool` must pass `validate_orbital_tool_params()` strict whitelist (no silent defaults in `hohmann`/`sun_moon`).

## 4. Security, Secrets & Intranet Lock

- `smart.global.toml` must NEVER store secrets or keys matching `_FORBIDDEN_TOML_KEY_TOKENS` (e.g., use `max_output_chars`, NEVER `max_output_tokens`).
- API keys live only in `%LOCALAPPDATA%\SMART2\secrets.json` or env vars, never in repo or project dirs.
- `/api/ai/settings` and `/api/settings` must deep-merge per section and keep `base_url` ↔ `deepseek_base_url` synchronized.
- When `intranet_only=True`: resolve DNS via `socket.getaddrinfo()`, verify all resolved IPs are loopback/RFC1918 private, and block cross-host 3xx redirects.
- When `anonymize_names=True`: redact outbound LLM payloads only, restore SSE via sliding tail window, keep local reports unredacted, keep alias map in memory only.
- All POST endpoints enforce `_check_same_origin()` / `Content-Type: application/json`; all file path params enforce workspace whitelist containment.
- STK KB SQLite (`data/kb/stk11_help.sqlite3`) opens read-only (`mode=ro&immutable=1`) and NEVER exposes `meta.source_root` to `/api/ai/status` or LLM.

## 5. STK 11.6 & Orbital Physics Domain Invariants

- AI STK diagnostics default to read-only TCP Connect (`127.0.0.1:5001`) via `StkSocketExecutor` with parameterized read-only template whitelist (avoid multithreaded COM STA crashes).
- Probe `127.0.0.1:5001` with `<= 0.6s` timeout before issuing Connect requests so dead ports do not stall UI for 10+ seconds on Windows.
- All STK 11.6 Connect commands and object names must pass strict 7-bit ASCII validation (no CJK / full-width chars).
- **Epoch priority**: `flight_program.selected_t0_utc` > `tracking_arc_results.json` > `maneuver_strategy.t0_epoch`. Launch-window shifts causing `maneuver_t0 != selected_t0` are valid—do not flag as an epoch conflict.
- **14 metrics scan**: iterate strictly over `data_visualization.PARAMETER_OPTIONS` (do NOT include `orbit_height_km`).
- **Tracking coverage audit**: select a single baseline orbit first; arc type field is `kind` (`"ground"` / `"relay"` / `"shadow"` / `"burn"`).
- **Flight program conflicts**: check both deployment events and attitude-slew transition intervals against Earth shadow overlap.
- **SPICE thread safety**: all CSPICE calls must hold `SPICE_LOCK`.

---

## 6. Explicit Anti-False-Positive Rules (Do NOT Flag These)

Do **not** suggest or flag any of the following in SMART 2.0:
- Upgrading Python 3.8 compatibility patterns (`from __future__ import annotations`, `smart.compat.dataclass`, `zip_strict`, `Optional[X]`/`Union[X, Y]`) to Python 3.10+ syntax.
- Replacing ES2020 array/object idioms (`slice().sort()`, `Object.prototype.hasOwnProperty.call(...)`) with ES2022+ `.toSorted()`, `.toReversed()`, or `Object.hasOwn()`.
- Adding React/Vue/TypeScript build chains, external CDN assets, PyYAML, Qt, or third-party LLM SDKs.
- Flagging `maneuver_t0 != selected_t0` as an epoch conflict when caused by launch-window shifting.
- Flagging `record_run(..., sandbox=True)` skipping `smart_project.json` updates (this is intentional zero-pollution design).
