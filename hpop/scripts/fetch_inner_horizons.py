"""Download authoritative JPL Horizons reference ephemerides for MESSENGER, Venus Express, and Akatsuki."""

from __future__ import annotations

import pathlib
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
EPHEM = ROOT / "data" / "flight_ephem"
HORIZONS_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"


def fetch_vectors(
    naif_id: str,
    center: str,
    start: str,
    stop: str,
    step: str,
    dst: pathlib.Path,
) -> bool:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 1000:
        txt = dst.read_text(encoding="utf-8", errors="ignore")
        if "$$SOE" in txt and "$$EOE" in txt:
            print(f"[cached] {dst.relative_to(ROOT)} ({dst.stat().st_size} B)")
            return True
    params = {
        "format": "text",
        "COMMAND": f"'{naif_id}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'VECTORS'",
        "CENTER": f"'{center}'",
        "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": f"'{step}'",
        "REF_PLANE": "'FRAME'",
        "REF_SYSTEM": "'ICRF'",
        "VEC_TABLE": "'2'",
        "OUT_UNITS": "'KM-S'",
        "CSV_FORMAT": "'YES'",
    }
    url = HORIZONS_URL + "?" + urllib.parse.urlencode(params)
    for attempt in range(1, 4):
        t0 = time.time()
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "ASTRAEA-HPOP/1.0", "Connection": "close"}
            )
            with urllib.request.urlopen(req, timeout=30) as resp:
                txt = resp.read().decode("utf-8", "replace")
            if "$$SOE" in txt and "$$EOE" in txt:
                dst.write_text(txt, encoding="utf-8")
                n = txt.split("$$SOE")[1].split("$$EOE")[0].strip().count("\n") + 1
                print(f"[OK {time.time() - t0:.1f}s] {dst.relative_to(ROOT)} ({n} rows)")
                return True
            print(f"[WARN {attempt}/3] {dst.name}: no $$SOE; head={txt[:180]!r}")
        except Exception as exc:
            print(f"[ERR {attempt}/3] {dst.name}: {exc}")
            time.sleep(2.0 * attempt)
    return False


def main() -> None:
    jobs = [
        # MESSENGER (-236): full 2004-08-03 -> 2015-04-30
        ("-236", "@10", "2004-08-03 08:00", "2011-03-18 00:00", "3 d", EPHEM / "messenger" / "horizons_helio_cruise_3d.txt"),
        ("-236", "@199", "2011-03-17 12:00", "2011-03-22 00:00", "15 m", EPHEM / "messenger" / "horizons_merc_moi_15m.txt"),
        ("-236", "@199", "2011-03-18 02:00", "2015-04-30 18:00", "2 d", EPHEM / "messenger" / "horizons_merc_orbit_2d.txt"),
        ("-236", "@199", "2012-04-15 00:00", "2012-04-22 00:00", "30 m", EPHEM / "messenger" / "horizons_merc_ocm_30m.txt"),
        ("-236", "@199", "2015-04-28 00:00", "2015-04-30 19:25", "10 m", EPHEM / "messenger" / "horizons_merc_impact_10m.txt"),
        # Venus Express (-248): 2006-05 -> 2014-12 extended & aerobraking
        ("-248", "@299", "2006-05-15 00:00", "2014-12-30 00:00", "5 d", EPHEM / "venus_express" / "horizons_vex_ext_5d.txt"),
        ("-248", "@299", "2014-06-15 00:00", "2014-07-15 00:00", "1 h", EPHEM / "venus_express" / "horizons_vex_aerobrake_1h.txt"),
        # Akatsuki (-5): 2010-12 -> 2024-04 rescue + VOI-R1 + science
        ("-5", "@10", "2010-12-07 00:00", "2015-12-06 00:00", "5 d", EPHEM / "akatsuki" / "horizons_aka_rescue_5d.txt"),
        ("-5", "@299", "2015-12-06 00:00", "2015-12-10 00:00", "30 m", EPHEM / "akatsuki" / "horizons_aka_voir1_30m.txt"),
        ("-5", "@299", "2015-12-07 00:00", "2024-04-26 00:00", "5 d", EPHEM / "akatsuki" / "horizons_aka_science_5d.txt"),
    ]
    ok = 0
    for naif_id, center, start, stop, step, dst in jobs:
        if fetch_vectors(naif_id, center, start, stop, step, dst):
            ok += 1
    print(f"Done: {ok}/{len(jobs)} files fetched.")


if __name__ == "__main__":
    main()
