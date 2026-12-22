---
name: smart-code-review
description: >-
  Conduct high-signal, zero-false-positive code reviews for the SMART 2.0 repository.
  Combines a test-first + five-dimension + anti-rubber-stamping review methodology
  with SMART 2.0's Python 3.8.10, Win7 ES2020, security, sandbox isolation, and
  orbital-mechanics invariants. Use whenever the user asks to review a diff, commit,
  PR, module, or pre-delivery change in SMART 2.0.
---

# SMART 2.0 Code Review Skill

High-signal engineering review tailored to **SMART 2.0** (Python 3.8.10 x64 + Vanilla ES2020 Win7-compatible SPA + orbital mechanics & AI Copilot).

## Core Principles

1. **Evidence before opinion**: Run the applicable verification gates first; never give an evidence-free "LGTM".
2. **Test-first & mutation mindset**: Inspect tests before trusting the implementation; verify tests would actually catch a regression.
3. **Regression vs. pre-existing**: Clearly separate issues **introduced by this change** from **pre-existing debt**.
4. **Zero false positives against project baseline**: Never suggest Python 3.9+/3.10+ syntax, ES2022+ APIs, external CDNs, or third-party dependencies prohibited by `AGENTS.md`.
5. **Token discipline**: Inspect diffs and targeted line ranges (`<= 150` lines per read) instead of dumping whole files; run single clean commands without unnecessary shell chaining.

---

## Review Procedure

### Step 1: Collect Scope & Changed Surface

Identify the exact review target (uncommitted diff, staged diff, commit range, or user-specified files):
- Run `git status --short` and `git diff --stat` (or `git diff <base>..HEAD --stat`) to map changed files to SMART 2.0 subsystems (`src/smart/`, `engine/`, `webui/api/`, `webui/static/js/`, `tests/`).
- Read only the relevant diff hunks and immediate surrounding context.
- Read [SMART 2.0 Review Contract](./references/smart2_contract.md) for the specific subsystems touched by the change.

### Step 2: Run Applicable Automated Gates

Run only the checks relevant to the touched files (single clean commands):

- **Touched any `webui/static/js/**/*.js`**:
  ```powershell
  .\.venv\Scripts\python.exe scripts/check_frontend_js.py
  ```
  *(Never substitute `node --check a.js b.js` or `node --input-type=module --check` via stdin—both false-pass.)*
- **Touched any `.py` file**:
  ```powershell
  .\.venv\Scripts\python.exe -m compileall -q src engine webui tests
  ```
- **Targeted or full pytest**:
  - AI Copilot changes: `.\.venv\Scripts\python.exe -m pytest tests/test_m4_ai_copilot.py -v`
  - Module-specific changes: run the matching `tests/test_*.py`
  - Cross-module, `server.py`, `bridge.py`, `project_workspace.py`, or `global_config.py` changes: `.\.venv\Scripts\python.exe -m pytest tests -v`
  - *(Note: Tests hitting `127.0.0.1` must use `urllib.request.build_opener(urllib.request.ProxyHandler({}))` so local HTTP proxies do not return `HTTP 400`.)*

If a gate cannot be executed (e.g., review is read-only or environment-restricted), state **Not run** explicitly in the report—never imply it passed.

### Step 3: Test-First & Mental Mutation Audit

Inspect test coverage for the changed behavior before deep-diving into style:
1. **Behavior vs. tautology**: Do tests assert observable outputs, error paths, and invariants, or merely mirror mocked internals?
2. **Mental Mutation Check**: For each critical guard or calculation changed (e.g., CAS SHA check, `sandbox=True` skip, `intranet_only` IP check, epoch priority, parameter whitelist, HTML escaping), ask: *"If I inverted this condition or deleted this guard, would an existing or new test fail?"*
3. Flag missing regression tests as `important` (or `blocking` if guarding a security/corruption/white-screen redline).

### Step 4: Five-Dimension Audit (Against SMART 2.0 Contract)

Audit every changed file across these five dimensions, cross-checking [references/smart2_contract.md](./references/smart2_contract.md):

1. **Correctness & Domain Invariants**
   - Python 3.8.10 compatibility (`from __future__ import annotations`, `smart.compat.dataclass`, `zip_strict`, no `match/case`, no runtime `X | Y`).
   - Win7 ES2020 frontend compatibility & quote-pairing safety in HTML string concatenation (zero white-screen risk).
   - Physics/data invariants (epoch priority, 14 `PARAMETER_OPTIONS`, tracking arc `kind`, flight program shadow overlap, `SPICE_LOCK`, `sanitize_json`).
2. **Architecture & Isolation Boundaries**
   - `UnifiedEngineBridge` vs. `AiJobRegistry` SSE vs. `SandboxEngineRunner` decoupling.
   - `create_server()` 3-tuple return signature preserved.
   - `record_run(..., sandbox=True)` / `ai` / `ai_whatif` zero-pollution of `smart_project.json`.
   - CAS 5-tuple validation & `PROPOSAL_PAUSE` enforcement.
   - Dependency redline (zero Qt/PySide, zero 3rd-party LLM SDK, zero `PyYAML`, zero external CDN).
3. **Security, Privacy & Intranet Compliance**
   - `smart.global.toml` forbidden key tokens (`token`, secret keys); keys stay in `secrets.json`/env.
   - `intranet_only=True` DNS/IP validation + no cross-host 3xx redirect.
   - `anonymize_names=True` outbound redaction & sliding-window restoration.
   - `_check_same_origin()` CSRF on POST, workspace path containment (`Path.resolve().relative_to`), `md_safe.js` XSS protection, `meta.source_root` non-leakage, STK 7-bit ASCII.
4. **Performance & Responsiveness**
   - `<= 0.6s` TCP probe before STK `127.0.0.1:5001` calls.
   - `/api/ai/cancel` bypasses `_post_semaphore`.
   - No blocking I/O or long compute while holding global locks; Copilot drawer stays overlay unless `>= 1600px`.
5. **Readability & Maintainability**
   - Diff stays scoped to the task; clear failure modes; no swallowed exceptions hiding silent defaults (e.g., `calc_orbital_tool` parameter validation).

### Step 5: Deliver Structured Review Report

Use the exact severity levels and report structure below. Every finding must include **`file:line`**, **concrete risk/impact**, and a **minimal fix direction**.

- **`blocking`**: Violates a SMART 2.0 hard baseline (Py3.8 / Win7 ES2020 / security / data corruption / architectural redline), breaks tests, or introduces a confirmed bug.
- **`important`**: Missing regression test for risky logic, edge-case bug, performance hazard, or notable maintainability risk.
- **`nit`**: Small clarity or style improvement; non-blocking.

#### Output Format

```markdown
## Review Verdict: [APPROVE | APPROVE WITH NITS | REQUEST CHANGES]

### 1. Scope & Verification Evidence
- **Scope**: <files / commits reviewed>
- **Gates**:
  - `scripts/check_frontend_js.py`: <PASS (0 errors) / FAIL / N/A>
  - `compileall`: <PASS / FAIL / N/A>
  - `pytest`: <PASS (X passed) / FAIL / Not run>

### 2. Findings (Introduced by This Change)
#### Blocking
- `[file:line]` **<Title>** — <Concrete defect & quantified/reproducible impact>. **Fix**: <Minimal fix>.
*(Write "None." if none.)*

#### Important
- ...

#### Nit
- ...

### 3. Test & Mutation Check Summary
- <Which critical branches are verified vs. which mutations would currently slip through.>

### 4. Pre-existing Issues Noted (Non-blocking)
- <Only if directly encountered nearby; otherwise omit.>

### 5. Delivery Reminders
- <Only include applicable items: e.g., restart `run_webui.bat` (Python backend changed); hard-refresh browser and confirm 0 console / 0 failed requests (UI/API changed); update `todolist.md` (milestone changed).>
```
