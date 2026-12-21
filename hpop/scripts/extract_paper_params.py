"""Extract real launch, transfer, TCM, LOI, and operational orbit parameters from downloaded PDFs."""

from __future__ import annotations

import json
import pathlib
import re

from pypdf import PdfReader

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
PAPERS_ROOT = REPO_ROOT / "papers"
OUT_JSON = REPO_ROOT / "hpop" / "outputs" / "paper_extracted_params.json"

TARGETS = [
    ("01_嫦娥一号", ["Overview of Earth-Moon Transfer", "Real time monitoring the orbit insertion", "受控撞月"]),
    ("02_嫦娥二号", ["变轨控制", "非对称降轨", "飞越4179"]),
    ("03_嫦娥三号", ["Introduction to Chang'e-3", "Orbital Design and Control Strategy"]),
    ("04_嫦娥五号T1", ["Scheme design of the CHANG", "Real-time orbit determination", "Earth-Moon L2"]),
    ("05_鹊桥号与龙江一二号", ["Trajectory design and flight results for Chang", "Technical characteristics", "Longjiang-2"]),
    ("06_嫦娥四号", ["Descent trajectory reconstruction", "landing point localization"]),
    ("07_嫦娥五号", ["Orbit Design Elements of Chang", "Lunar trans-Earth trajectory", "Powered Descent"]),
    ("08_DRO-A_B_L", ["Multi-orbit lunar GNSS", "Phasing analysis on DRO", "Fuel-Optimal Transfers"]),
    ("09_鹊桥二号与天都一二号", ["Improved Multi-Impulse Insertion", "Lunar orbits for telecommunication", "Attitude and Orbit Control"]),
    ("10_嫦娥六号", ["Mission Orbit Design for the First-Ever", "Technical design and implementation of Chang"]),
]

KEYWORDS = re.compile(
    r"(launch|epoch|perigee|apogee|perilune|apolune|inclination|eccentricity|semi-major|"
    r"transfer|phasing|TCM|LOI|HOI|Halo|DRO|ELFO|frozen|retrograde|delta-?v|Δv|"
    r"发射|近地点|远地点|近月点|远月点|倾角|偏心率|半长轴|转移|调相|中途修正|近月制动|冻结|逆行|环月)",
    re.IGNORECASE,
)


def extract_relevant_snippets(pdf_path: pathlib.Path, max_pages: int = 12, max_snippets: int = 28) -> list[str]:
    snippets: list[str] = []
    try:
        reader = PdfReader(str(pdf_path))
        for page_idx, page in enumerate(reader.pages[:max_pages]):
            txt = page.extract_text() or ""
            for line in txt.splitlines():
                clean = re.sub(r"\s+", " ", line).strip()
                if len(clean) < 18:
                    continue
                if KEYWORDS.search(clean) and re.search(r"\d", clean):
                    snippets.append(f"[p.{page_idx + 1}] {clean[:220]}")
                    if len(snippets) >= max_snippets:
                        return snippets
    except Exception as exc:
        snippets.append(f"[ERROR] {exc}")
    return snippets


def main() -> None:
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    result = {}
    for folder, patterns in TARGETS:
        mdir = PAPERS_ROOT / folder
        pdfs = sorted(mdir.glob("*.pdf"))
        chosen = []
        for p in pdfs:
            if any(pat.lower() in p.name.lower() for pat in patterns):
                chosen.append(p)
        if not chosen:
            chosen = pdfs[:2]
        mission_entries = []
        for p in chosen:
            mission_entries.append({
                "file": p.name,
                "snippets": extract_relevant_snippets(p),
            })
        result[folder] = mission_entries
        print(f"{folder}: extracted from {len(chosen)} PDFs")

    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
