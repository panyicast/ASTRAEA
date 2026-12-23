"""Build or check the deterministic index of independently scoped trajectory variants."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path, PurePosixPath

WEBUI = Path(__file__).resolve().parent
ROOT = WEBUI.parent
VARIANTS = WEBUI / "data" / "model_variants"
OUT = VARIANTS / "index.json"


def build_index() -> dict:
    catalog = json.loads((WEBUI / "data/catalog.json").read_text(encoding="utf-8"))
    valid_ids = {m["mission_id"] for m in catalog["missions"]}
    ids = []
    n_variants = 0
    for p in sorted(VARIANTS.glob("*.json")):
        if p == OUT:
            continue
        q = json.loads(p.read_text(encoding="utf-8-sig"))
        if p.stem not in valid_ids or q.get("schema_version") != 1 or q.get("mission_id") != p.stem:
            raise ValueError(f"Bad model variant manifest identity: {p.name}")
        entries = q.get("variants")
        if not isinstance(entries, list) or not entries:
            raise ValueError(f"Empty variant list: {p.name}")
        seen = set()
        for v in entries:
            vid = v.get("id")
            if not isinstance(vid, str) or not vid or vid in seen:
                raise ValueError(f"Missing/duplicate variant ID: {p.name}")
            seen.add(vid)
            for k in ("title_zh", "title_en", "start_utc", "end_utc", "method_zh", "method_en", "criteria_zh", "criteria_en", "limits_zh", "limits_en"):
                if not v.get(k):
                    raise ValueError(f"Missing scope/evidence field {k}: {p.name}:{vid}")
            url = v.get("trajectory_url", "").removeprefix("./")
            rel = PurePosixPath(url)
            if not re.fullmatch(r"data/model_variants/[A-Za-z0-9_/-]+(?:[.][A-Za-z0-9_-]+)*[.]csv", url) or ".." in rel.parts:
                raise ValueError(f"Unsafe trajectory download path: {url}")
            f = (WEBUI / rel).resolve()
            if not f.is_relative_to(VARIANTS.resolve()) or not f.is_file():
                raise ValueError(f"Missing trajectory download: {url}")
            report = v.get("summary_path")
            if report:
                path = (ROOT / report).resolve()
                if not path.is_relative_to(ROOT.resolve()) or not path.is_file():
                    raise ValueError(f"Missing/unsafe repository summary: {report}")
            n_variants += 1
        ids.append(p.stem)
    return {"schema_version": 1, "mission_ids": ids, "mission_count": len(ids), "variant_count": n_variants}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    result = build_index()
    expected = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.check:
        if not OUT.exists() or OUT.read_text(encoding="utf-8") != expected:
            raise SystemExit("Variant index out of date; rerun webui/build_model_variants_index.py")
    else:
        OUT.write_text(expected, encoding="utf-8", newline="\n")
    print(f"[PASS] {result['mission_count']} missions, {result['variant_count']} independent reconstruction variants")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
