# Contributing to ASTRAEA (星轨志)

Thank you for your interest in contributing to **ASTRAEA (Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas)**!  
感谢你关注并参与 **ASTRAEA（星轨志）** 开源项目！

---

## Core Engineering Principles / 核心工程准则

1. **Zero Fabrication (零编造原则)**  
   All spacecraft masses, engine thrust/Isp, launch/maneuver epochs, and target orbital elements must come from authoritative sources (NASA SP/NTRS, JPL Horizons/NAIF, ESA PSA, JAXA DARTS, ISRO PRADAN, CNSA/peer-reviewed papers). Any estimated secondary perturbation parameter (`Cr`, `Cd`, `area_m2`) must be explicitly labeled as an engineering estimate.
2. **True HPOP Outputs Only (严禁前端假算)**  
   Every trajectory point, maneuver arc, and telemetry curve shown in `webui/` must be generated from the Python HPOP numerical integrator (`hpop/`). Do not approximate trajectories with browser-side Keplerian formulas.
3. **Full-Lifecycle Reconstruction (全生命周期重构)**  
   Reconstruct missions through all documented phases (transfer, capture, science/operational orbit, multi-spacecraft branches, sample return, extended mission, or controlled impact) rather than stopping at capture.
4. **Bilingual Parity (中英双语一致)**  
   Keep UI labels (`webui/i18n.js`) and mission metadata (`webui/i18n_data_en.js` or `*_en` fields) synchronized in both Simplified Chinese and English.
5. **No Large Binaries or Copyrighted PDFs in Git (大文件与版权合规)**  
   Do not commit `.bsp` ephemerides, raw SPICE kernels, or copyrighted PDF papers. Keep only indices, reproducible download scripts, and lightweight WebUI JSON packages.

---

## Local Development Setup / 本地开发环境

```bash
# 1. Install HPOP Python dependencies (Python >= 3.12, managed by uv)
cd hpop
uv sync

# 2. Download JPL DE440s ephemeris & gravity models
uv run python scripts/setup_data.py

# 3. Run HPOP physics & numerical accuracy verification suite
uv run python scripts/verify_hpop.py

# 4. Rebuild WebUI data packages & preview locally
cd ..
python webui/build_data.py
python webui/serve.py
```

---

## Adding a New Mission / 新增航天任务流程

1. Check [`MISSIONS_TODO.md`](MISSIONS_TODO.md) and open a **Request New Mission** issue (or comment on an existing one) to avoid duplicate work.
2. Gather authoritative parameters and check public flight ephemeris archives (JPL Horizons, NAIF/PDS, ESA PSA, JAXA DARTS, etc.).
3. Implement the mission in `hpop/src/lunar_hpop/` and export `.csv`, `.oem`, `.png`, and `summary.json` / `summary.md`.
4. Audit each trajectory CSV:
   ```bash
   cd hpop
   uv run python ../.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py outputs/trajectories/<MISSION>_full.csv --dry-mass <DRY_KG>
   ```
5. Register the mission in `webui/build_data.py`, rebuild `webui/data/`, add English metadata/description in `webui/i18n_data_en.js` if needed, and update `MISSIONS_TODO.md`.
6. Verify WebUI JS syntax and zero Chinese leaks in English mode before opening a Pull Request:
   ```bash
   node --check webui/app.js && node --check webui/i18n.js && node --check webui/i18n_data_en.js && node --check webui/astro.js && node --check webui/spacecraft.js
   ```

---

## Pull Request Checklist / PR 提交检查

- [ ] Authoritative references (DOI / NTRS / JPL Horizons ID / official report) are included.
- [ ] `hpop/scripts/verify_hpop.py` passes (when modifying core dynamics).
- [ ] WebUI displays cleanly in both `中文` and `EN` modes with no console errors.
- [ ] `MISSIONS_TODO.md` progress counters are updated if a new mission was added.
- [ ] No large binary files (`.bsp`, `.pdf`, `.venv/`) are staged.
