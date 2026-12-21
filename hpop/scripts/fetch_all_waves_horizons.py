"""Batch-fetch JPL Horizons CSV vector ephemerides for Mars Wave 1, Solar/L1-L2 Wave 1,
Solar/Helio Wave 2, and Lunar Modern Wave 1.

Saves cached text files under hpop/data/flight_ephem/<batch>/<MISSION_ID>.txt.
"""

from __future__ import annotations

import pathlib
import sys
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
EPHEM_ROOT = ROOT / "data" / "flight_ephem"
UA = "Mozilla/5.0 (compatible; ASTRAEA-OrbitAtlas/1.0; +https://github.com/astraea-atlas)"

# (batch, mission_id, command_id, start_utc, stop_utc, step, center)
TARGETS: list[tuple[str, str, str, str, str, str, str]] = [
    # --- Mars Wave 1 (Horizons-covered modern & classic US/Japan) ---
    ("mars_wave1", "MER_A_SPIRIT", "-254", "2003-06-11", "2004-01-03", "2d", "500@10"),
    ("mars_wave1", "MER_B_OPPORTUNITY", "-253", "2003-07-09", "2004-01-24", "2d", "500@10"),
    ("mars_wave1", "PHOENIX", "-84", "2007-08-05", "2008-05-24", "3d", "500@10"),
    ("mars_wave1", "MSL_CURIOSITY", "-76", "2011-11-27", "2012-08-05", "3d", "500@10"),
    ("mars_wave1", "INSIGHT", "-189", "2018-05-06", "2018-11-25", "2d", "500@10"),
    ("mars_wave1", "MARCO_A_WALLE", "-65", "2018-05-06", "2018-12-20", "2d", "500@10"),
    ("mars_wave1", "MARCO_B_EVA", "-66", "2018-05-06", "2018-12-20", "2d", "500@10"),
    ("mars_wave1", "ESCAPADE_BLUE", "-9", "2025-11-14", "2027-09-06", "4d", "500@10"),
    ("mars_wave1", "ESCAPADE_GOLD", "-10", "2025-11-14", "2027-09-08", "4d", "500@10"),
    ("mars_wave1", "NOZOMI_PLANET_B", "-178", "1999-02-09", "2003-12-13", "7d", "500@10"),
    ("mars_wave1", "MMX", "-239", "2026-10-20", "2027-01-15", "1d", "500@10"),
    ("mars_wave1", "MARS_PATHFINDER", "-530", "1997-02-05", "1997-07-03", "2d", "500@10"),

    # --- Solar/L1-L2 Wave 1 (Modern Horizons full-coverage) ---
    ("solar_l1_l2_wave1", "KEPLER", "-227", "2009-03-08", "2018-11-14", "10d", "500@10"),
    ("solar_l1_l2_wave1", "HERSCHEL", "-486", "2009-05-15", "2013-06-16", "5d", "500@399"),
    ("solar_l1_l2_wave1", "PLANCK", "-489", "2009-05-15", "2013-10-22", "5d", "500@399"),
    ("solar_l1_l2_wave1", "GAIA", "-139479", "2013-12-20", "2025-03-26", "10d", "500@399"),
    ("solar_l1_l2_wave1", "DSCOVR", "-78", "2015-02-12", "2026-12-20", "10d", "500@399"),
    ("solar_l1_l2_wave1", "LISA_PATHFINDER", "-141043", "2015-12-15", "2017-06-29", "3d", "500@399"),
    ("solar_l1_l2_wave1", "TESS", "-95", "2018-04-19", "2026-12-20", "10d", "500@399"),
    ("solar_l1_l2_wave1", "PARKER_SOLAR_PROBE", "-96", "2018-08-13", "2026-12-20", "5d", "500@10"),
    ("solar_l1_l2_wave1", "SOLAR_ORBITER", "-144", "2020-02-11", "2026-12-20", "5d", "500@10"),
    ("solar_l1_l2_wave1", "JWST", "-170", "2021-12-26", "2026-12-20", "5d", "500@399"),
    ("solar_l1_l2_wave1", "BIOSENTINEL", "-70007", "2022-11-17", "2026-12-20", "5d", "500@10"),
    ("solar_l1_l2_wave1", "EUCLID", "-680", "2023-07-02", "2026-12-20", "4d", "500@399"),
    ("solar_l1_l2_wave1", "ADITYA_L1", "-156", "2023-09-03", "2026-12-20", "4d", "500@399"),
    ("solar_l1_l2_wave1", "IMAP", "-43", "2025-09-25", "2026-12-20", "2d", "500@399"),
    ("solar_l1_l2_wave1", "SWFO_L1", "-231", "2025-09-25", "2026-12-20", "2d", "500@399"),
    ("solar_l1_l2_wave1", "CARRUTHERS", "-171", "2025-09-25", "2026-12-20", "2d", "500@399"),

    # --- Solar/Helio Wave 2 (Classic heliospheric / L1-L2) ---
    ("solar_helio_wave2", "ULYSSES", "-55", "1990-10-07", "2009-06-29", "14d", "500@10"),
    ("solar_helio_wave2", "WIND", "-8", "1994-11-02", "2026-12-20", "20d", "500@399"),
    ("solar_helio_wave2", "SOHO", "-21", "1995-12-03", "2026-12-20", "20d", "500@399"),
    ("solar_helio_wave2", "ACE", "-92", "2006-07-03", "2026-12-20", "15d", "500@399"),
    ("solar_helio_wave2", "GENESIS", "-47", "2001-08-12", "2004-09-07", "4d", "500@399"),
    ("solar_helio_wave2", "WMAP", "-165", "2001-07-01", "2009-04-06", "10d", "500@399"),
    ("solar_helio_wave2", "SPITZER", "-79", "2003-08-26", "2020-01-29", "15d", "500@10"),
    ("solar_helio_wave2", "STEREO_A", "-234", "2006-10-27", "2026-12-20", "14d", "500@10"),
    ("solar_helio_wave2", "STEREO_B", "-235", "2006-10-27", "2018-10-16", "10d", "500@10"),
    ("solar_helio_wave2", "PIONEER_6", "-6", "1996-01-02", "1999-12-30", "10d", "500@10"),
    ("solar_helio_wave2", "PIONEER_8", "-20", "1997-07-02", "1999-12-30", "10d", "500@10"),

    # --- Lunar Modern Wave 1 (Horizons-covered) ---
    ("lunar_modern_wave1", "LUNAR_FLASHLIGHT", "-164", "2022-12-12", "2023-05-11", "1d", "500@399"),
    ("lunar_modern_wave1", "PEREGRINE_M1", "-244", "2024-01-09", "2024-01-18", "3h", "500@399"),
    ("lunar_modern_wave1", "IM1_ODYSSEUS", "-229", "2024-02-15", "2024-02-22", "2h", "500@399"),
]


def fetch_one(batch: str, mid: str, cmd: str, start: str, stop: str, step: str, center: str) -> bool:
    out_dir = EPHEM_ROOT / batch
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{mid}.txt"
    if out.exists() and out.stat().st_size > 500:
        text = out.read_text(encoding="utf-8", errors="replace")
        if "$$SOE" in text:
            print(f"[SKIP] {batch}/{mid}: cached ({out.stat().st_size} bytes)", flush=True)
            return True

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
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        data = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", errors="replace")
        out.write_text(data, encoding="utf-8")
        ok = "$$SOE" in data
        print(f"[{'OK' if ok else 'NO_SOE'}] {batch}/{mid} ({cmd}): {len(data)} bytes", flush=True)
        return ok
    except Exception as exc:
        print(f"[ERR] {batch}/{mid} ({cmd}): {exc}", flush=True)
        return False


def main() -> None:
    batch_filter = set(sys.argv[1:]) if len(sys.argv) > 1 else None
    ok_n = 0
    total_n = 0
    for item in TARGETS:
        if batch_filter and item[0] not in batch_filter:
            continue
        total_n += 1
        if fetch_one(*item):
            ok_n += 1
    print(f"\nSummary: {ok_n}/{total_n} Horizons ephemerides fetched successfully.", flush=True)


if __name__ == "__main__":
    main()
