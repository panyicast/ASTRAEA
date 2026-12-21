"""Fetch JPL Horizons CSV-format reference ephemerides for Small-Body Wave 5."""

from __future__ import annotations

import pathlib
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
EPHEM_DIR = ROOT / "data" / "flight_ephem" / "sb_wave5"
UA = "Mozilla/5.0 (compatible; ASTRAEA-OrbitAtlas/1.0; +https://github.com/astraea-atlas)"


def fetch_horizons(cmd: str, start: str, stop: str, step: str, center: str, out_name: str) -> None:
    params = {
        "format": "text",
        "COMMAND": f"'{cmd}'",
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "VECTORS",
        "CENTER": f"'{center}'",
        "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": f"'{step}'",
        "REF_PLANE": "FRAME",
        "REF_SYSTEM": "ICRF",
        "OUT_UNITS": "KM-S",
        "VEC_TABLE": "2",
        "VEC_LABELS": "NO",
        "CSV_FORMAT": "YES",
    }
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    data = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", errors="replace")
    EPHEM_DIR.mkdir(parents=True, exist_ok=True)
    out = EPHEM_DIR / out_name
    out.write_text(data, encoding="utf-8")
    print(f"[HORIZONS] {out_name}: {len(data)} bytes, SOE={'$$SOE' in data}", flush=True)


def main() -> None:
    fetch_horizons("90000319", "1985-06-01", "1985-10-15", "1d", "500@10", "horizons_21p_1985.txt")
    fetch_horizons("-204", "2002-08-16", "2003-08-30", "2d", "500@10", "horizons_contour_a.txt")
    fetch_horizons("-182", "2022-11-17", "2023-06-29", "2d", "500@10", "horizons_nea_scout.txt")
    fetch_horizons("-10001001", "2025-02-28", "2026-03-01", "2d", "500@10", "horizons_odin.txt")


if __name__ == "__main__":
    main()
