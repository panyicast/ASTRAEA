"""Automated consistency & contract gate for ASTRAEA WebUI, registry, and MISSIONS_TODO.md.

Checks:
1. webui/registry/ declarative JSON files (spacecraft_images.json, phase_styles.json) validity & asset parity
2. catalog.json mission_count & 1:1 parity with webui/data/missions/*.json
3. Required mission JSON schema fields & non-empty trajectories
4. Zero raw snake_case phase fallback in phase labels (name_cn / name_en)
5. Every referenced spacecraft archival image file exists on disk
6. MISSIONS_TODO.md summary table arithmetic & [x] mission ID parity with catalog.json
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
WEBUI = ROOT / "webui"
REGISTRY_DIR = WEBUI / "registry"
CATALOG_PATH = WEBUI / "data" / "catalog.json"
MISSIONS_DIR = WEBUI / "data" / "missions"
SPACECRAFT_DIR = WEBUI / "assets" / "spacecraft"
TEXTURES_DIR = WEBUI / "assets" / "textures"
TODO_PATH = ROOT / "MISSIONS_TODO.md"

REQUIRED_MISSION_FIELDS = (
    "mission_id",
    "name_cn",
    "name_en",
    "spacecraft",
    "phases",
    "trajectory",
    "benchmarks",
)


def check_registry() -> list[str]:
    errors: list[str] = []
    img_reg_path = REGISTRY_DIR / "spacecraft_images.json"
    phase_reg_path = REGISTRY_DIR / "phase_styles.json"

    if not img_reg_path.exists():
        errors.append(f"Missing declarative registry: {img_reg_path}")
    else:
        img_reg = json.loads(img_reg_path.read_text(encoding="utf-8"))
        if not isinstance(img_reg, dict) or len(img_reg) == 0:
            errors.append("spacecraft_images.json must be a non-empty JSON object")
        else:
            missing_assets = [
                f"{mid}:{meta.get('file')}"
                for mid, meta in img_reg.items()
                if meta.get("file") and not (SPACECRAFT_DIR / meta["file"]).exists()
            ]
            if missing_assets:
                errors.append(f"Registry spacecraft_images missing files ({len(missing_assets)}): {missing_assets[:10]}")
            print(f"[CHECK] Registry spacecraft_images={len(img_reg)} entries (missing_assets={len(missing_assets)})")

    if not phase_reg_path.exists():
        errors.append(f"Missing declarative registry: {phase_reg_path}")
    else:
        phase_reg = json.loads(phase_reg_path.read_text(encoding="utf-8"))
        if not isinstance(phase_reg, list) or len(phase_reg) == 0:
            errors.append("phase_styles.json must be a non-empty JSON array")
        else:
            bad_rows = [i for i, row in enumerate(phase_reg) if not (isinstance(row, list) and len(row) == 4)]
            if bad_rows:
                errors.append(f"phase_styles.json malformed rows: {bad_rows[:10]}")
            seen_keys: set[str] = set()
            dup_keys: list[str] = []
            for row in phase_reg:
                if isinstance(row, list) and len(row) == 4:
                    kl = str(row[0]).lower()
                    if kl in seen_keys:
                        dup_keys.append(kl)
                    seen_keys.add(kl)
            if dup_keys:
                errors.append(f"phase_styles.json duplicate keys ({len(dup_keys)}): {dup_keys[:10]}")
            print(f"[CHECK] Registry phase_styles={len(phase_reg)} rules (duplicates={len(dup_keys)})")

    return errors


def check_webui_catalog_and_missions() -> tuple[list[str], set[str]]:
    errors: list[str] = []
    if not CATALOG_PATH.exists():
        return [f"Missing catalog file: {CATALOG_PATH}"], set()

    catalog = json.loads(CATALOG_PATH.read_text(encoding="utf-8"))
    textures = catalog.get("textures", {})
    if not isinstance(textures, dict):
        errors.append("catalog.json textures field must be a JSON object")
    else:
        app_js_text = (WEBUI / "app.js").read_text(encoding="utf-8")
        referenced_textures = sorted(set(re.findall(r"\./assets/textures/([A-Za-z0-9_.-]+)", app_js_text)))
        missing_tex_keys = [t for t in referenced_textures if t not in textures]
        false_tex_keys = [t for t, ok in textures.items() if ok and not (TEXTURES_DIR / t).exists()]
        if missing_tex_keys:
            errors.append(f"catalog.json textures missing app.js-referenced keys: {missing_tex_keys}")
        if false_tex_keys:
            errors.append(f"catalog.json textures declared true but missing on disk: {false_tex_keys}")
        print(
            f"[CHECK] WebUI textures={len(textures)} catalog keys, "
            f"referenced={len(referenced_textures)}, missing_keys={len(missing_tex_keys)}"
        )

    missions = catalog.get("missions", [])
    declared_count = catalog.get("mission_count")
    if declared_count != len(missions):
        errors.append(f"catalog.json mission_count={declared_count} != len(missions)={len(missions)}")

    catalog_ids = [m["mission_id"] for m in missions]
    catalog_set = set(catalog_ids)
    if len(catalog_ids) != len(catalog_set):
        errors.append("Duplicate mission_id entries detected in catalog.json")

    disk_ids = sorted(p.stem for p in MISSIONS_DIR.glob("*.json"))
    missing_on_disk = sorted(catalog_set - set(disk_ids))
    extra_on_disk = sorted(set(disk_ids) - catalog_set)
    if missing_on_disk:
        errors.append(f"Missions in catalog.json missing JSON files: {missing_on_disk[:10]}")
    if extra_on_disk:
        errors.append(f"Orphan mission JSON files not in catalog.json: {extra_on_disk[:10]}")

    raw_phase_fallbacks: list[str] = []
    missing_images: list[str] = []
    schema_missing: list[str] = []
    missing_maneuver_jds: list[str] = []
    traj_integrity_issues: list[str] = []

    for mid in catalog_ids:
        mp = MISSIONS_DIR / f"{mid}.json"
        if not mp.exists():
            continue
        data = json.loads(mp.read_text(encoding="utf-8"))
        for field in REQUIRED_MISSION_FIELDS:
            if field not in data or data[field] is None:
                schema_missing.append(f"{mid}.{field}")

        traj = data.get("trajectory")
        if isinstance(traj, dict):
            n_pts = len(
                traj.get("jd")
                or traj.get("utc")
                or traj.get("t_s")
                or traj.get("jd_tdb")
                or traj.get("points")
                or []
            )
            if n_pts > 0:
                for tk, tv in traj.items():
                    if isinstance(tv, list) and len(tv) != n_pts:
                        traj_integrity_issues.append(f"{mid}.trajectory.{tk}(len={len(tv)}!={n_pts})")
                jd_arr = traj.get("jd")
                if isinstance(jd_arr, list) and len(jd_arr) > 1:
                    for idx_j in range(len(jd_arr) - 1):
                        if jd_arr[idx_j + 1] < jd_arr[idx_j]:
                            traj_integrity_issues.append(f"{mid}.trajectory.jd(non-monotonic@{idx_j})")
                            break
        elif isinstance(traj, list):
            n_pts = len(traj)
        else:
            n_pts = 0
        if n_pts == 0:
            schema_missing.append(f"{mid}.trajectory(empty)")

        for b_idx, mv in enumerate(data.get("maneuvers", []) or []):
            jd_val = mv.get("jd") if isinstance(mv, dict) else None
            if not isinstance(jd_val, (int, float)):
                missing_maneuver_jds.append(f"{mid}:maneuver[{b_idx}]")

        for ph in data.get("phases", []):
            pid = str(ph.get("phase") or ph.get("id") or "")
            cn = str(ph.get("name_cn", ""))
            en = str(ph.get("name_en", ""))
            if "_" in pid and (cn == pid or en == pid):
                raw_phase_fallbacks.append(f"{mid}:{pid}")

        img = data.get("spacecraft_image")
        if isinstance(img, dict):
            raw_img = img.get("url") or img.get("path")
            if isinstance(raw_img, str) and raw_img.strip():
                rel = raw_img.strip().removeprefix("./").removeprefix("/")
                if not (WEBUI / rel).exists():
                    missing_images.append(f"{mid}:{raw_img}")

    if schema_missing:
        errors.append(f"Schema violations ({len(schema_missing)}): {schema_missing[:10]}")
    if raw_phase_fallbacks:
        errors.append(f"Raw snake_case phase fallbacks ({len(raw_phase_fallbacks)}): {raw_phase_fallbacks[:10]}")
    if missing_images:
        errors.append(f"Missing spacecraft image files ({len(missing_images)}): {missing_images[:10]}")
    if missing_maneuver_jds:
        errors.append(f"Maneuvers missing numeric jd ({len(missing_maneuver_jds)}): {missing_maneuver_jds[:10]}")
    if traj_integrity_issues:
        errors.append(f"Trajectory integrity violations ({len(traj_integrity_issues)}): {traj_integrity_issues[:10]}")

    print(
        f"[CHECK] WebUI catalog={len(catalog_ids)}, disk_json={len(disk_ids)}, "
        f"raw_phase_fallbacks={len(raw_phase_fallbacks)}, missing_images={len(missing_images)}, "
        f"missing_mv_jd={len(missing_maneuver_jds)}, traj_issues={len(traj_integrity_issues)}"
    )
    return errors, catalog_set


def check_missions_todo(catalog_ids: set[str]) -> list[str]:
    errors: list[str] = []
    if not TODO_PATH.exists():
        return [f"Missing {TODO_PATH}"]

    lines = TODO_PATH.read_text(encoding="utf-8").splitlines()
    domain_sum_done = 0
    domain_sum_todo = 0
    declared_total: tuple[int, int] | None = None
    row_re = re.compile(r"^\|\s*([^|]+?)\s*\|\s*[^|]+?\s*\|\s*\*?\*?(\d+)\*?\*?\s*\|\s*\*?\*?(\d+)\*?\*?\s*\|")
    for line in lines:
        m = row_re.match(line)
        if not m:
            continue
        label = m.group(1).strip().strip("*")
        done_n, todo_n = int(m.group(2)), int(m.group(3))
        if label == "合计":
            declared_total = (done_n, todo_n)
        elif "、" in label:
            domain_sum_done += done_n
            domain_sum_todo += todo_n

    if declared_total is None:
        errors.append("MISSIONS_TODO.md missing 合计 summary row")
    elif (domain_sum_done, domain_sum_todo) != declared_total:
        errors.append(
            f"MISSIONS_TODO.md summary table sum ({domain_sum_done}/{domain_sum_todo}) != 合计 {declared_total}"
        )

    # Verify every catalog mission ID is checked off in MISSIONS_TODO.md and summary matches catalog count
    checked_ids: set[str] = set()
    id_re = re.compile(r"`([A-Z0-9][A-Z0-9_a-z]+)`")
    for line in lines:
        if line.lstrip().startswith("- [x] "):
            for tok in id_re.findall(line):
                if tok in catalog_ids:
                    checked_ids.add(tok)

    if domain_sum_done != len(catalog_ids):
        errors.append(
            f"MISSIONS_TODO.md done count ({domain_sum_done}) != catalog.json count ({len(catalog_ids)})"
        )
    missing_in_todo = sorted(catalog_ids - checked_ids)
    if missing_in_todo:
        errors.append(
            f"Catalog missions missing [x] entry in MISSIONS_TODO.md ({len(missing_in_todo)}): {missing_in_todo[:10]}"
        )

    print(
        f"[CHECK] MISSIONS_TODO.md summary={domain_sum_done} done / {domain_sum_todo} pending "
        f"(total {domain_sum_done + domain_sum_todo}; {len(checked_ids)}/{len(catalog_ids)} catalog IDs linked)"
    )
    return errors


def check_webui_offline_vendor() -> list[str]:
    errors: list[str] = []
    required_vendor = [
        WEBUI / "vendor" / "three" / "three.module.js",
        WEBUI / "vendor" / "three" / "addons" / "controls" / "OrbitControls.js",
    ]
    missing_vendor = [str(p.relative_to(ROOT)) for p in required_vendor if not p.is_file()]
    if missing_vendor:
        errors.append(f"Missing local Three.js vendor files: {missing_vendor}")

    cdn_markers = ("cdn.jsdelivr.net", "unpkg.com", "cdnjs.cloudflare.com", "fonts.googleapis.com")
    runtime_files = (
        "index.html",
        "promo_ce5.html",
        "app.js",
        "exhibition.js",
        "exhibition.css",
        "astro.js",
        "spacecraft.js",
        "starfield.js",
        "i18n.js",
        "i18n_data_en.js",
    )
    for fname in runtime_files:
        fp = WEBUI / fname
        if fp.is_file():
            text = fp.read_text(encoding="utf-8")
            hits = [m for m in cdn_markers if m in text]
            if hits:
                errors.append(f"External CDN reference(s) found in webui/{fname}: {hits}")

    deploy_yml = ROOT / ".github" / "workflows" / "deploy-pages.yml"
    if deploy_yml.is_file():
        deploy_text = deploy_yml.read_text(encoding="utf-8")
        m_wl = re.search(r"for item in ([^;]+);", deploy_text)
        if not m_wl:
            errors.append(".github/workflows/deploy-pages.yml missing 'for item in ...;' whitelist")
        else:
            wl_items = set(m_wl.group(1).split())
            required_wl = {
                "index.html", "styles.css", "exhibition.css", "app.js", "exhibition.js", "registry", "astro.js", "spacecraft.js",
                "starfield.js", "i18n.js", "i18n_data_en.js", "assets", "data", "vendor",
            }
            missing_wl = sorted(required_wl - wl_items)
            if missing_wl:
                errors.append(f".github/workflows/deploy-pages.yml whitelist missing: {missing_wl}")
            py_in_wl = sorted(x for x in wl_items if x.endswith(".py"))
            if py_in_wl:
                errors.append(f".github/workflows/deploy-pages.yml whitelist must not include .py files: {py_in_wl}")

    print(f"[CHECK] WebUI offline vendor={len(required_vendor) - len(missing_vendor)}/{len(required_vendor)} files, errors={len(errors)}")
    return errors


def main() -> int:
    reg_errors = check_registry()
    vendor_errors = check_webui_offline_vendor()
    webui_errors, catalog_ids = check_webui_catalog_and_missions()
    todo_errors = check_missions_todo(catalog_ids)
    errors = reg_errors + vendor_errors + webui_errors + todo_errors
    if errors:
        for err in errors:
            print(f"[FAIL] {err}", file=sys.stderr)
        return 1
    print("[PASS] All WebUI, registry & MISSIONS_TODO.md consistency checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
