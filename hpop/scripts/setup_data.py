"""Download JPL DE440s ephemeris and Earth/Moon spherical harmonic gravity models."""

from __future__ import annotations

import json
import os
import pathlib
import re
import urllib.request

from jplephem.spk import SPK

ROOT = pathlib.Path(__file__).resolve().parents[1]
EPHEM_PATH = ROOT / "data" / "ephemeris" / "de440s.bsp"
EARTH_GRAV_PATH = ROOT / "data" / "gravity" / "earth_gravity.json"
MOON_GRAV_PATH = ROOT / "data" / "gravity" / "moon_gravity.json"
MARS_GRAV_PATH = ROOT / "data" / "gravity" / "mars_gravity.json"
PDS_MARS_GMM3_URL = "https://pds-geosciences.wustl.edu/mro/mro-m-rss-5-sdp-v1/mrors_1xxx/data/shadr/gmm3_120_sha.tab"

DE440S_URLS = [
    "https://huggingface.co/datasets/phanerozoic/JPL-DE440-DE441/resolve/main/de440s.bsp",
    "https://github.com/anupshinde/goeph/raw/main/data/de440s.bsp",
    "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp",
    "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp",
]
ICGEM_EGM96_URL = "https://icgem.gfz-potsdam.de/getmodel/gfc/960949d6106200317c91167554851181c367c6f6062bc24f4e5246f91811314b/EGM96.gfc"
ICGEM_GLGM3_URL = "https://icgem.gfz-potsdam.de/getmodel/gfc/690929a2335c3e1460224739a8e274f82495eb8f1d731b0499807c15229be705/GLGM-3.gfc"

# Verified normalized EGM96 Earth Stokes coefficients up to 8x8 (fallback if ICGEM unreachable)
BUILTIN_EARTH_EGM96_8X8: dict[str, list[list[float]]] = {
    "source": "EGM96 (built-in verified 8x8 normalized)",
    "gm_km3_s2": 398600.4415,
    "r_ref_km": 6378.1363,
    "max_degree": 8,
    "C": {
        "2,0": -4.84165371736e-04,
        "2,1": -1.86987635955e-10,
        "2,2": 2.43914352398e-06,
        "3,0": 9.57254173792e-07,
        "3,1": 2.02998882184e-06,
        "3,2": 9.04627768605e-07,
        "3,3": 7.21072657057e-07,
        "4,0": 5.39873863789e-07,
        "4,1": -5.36321616971e-07,
        "4,2": 3.50694105785e-07,
        "4,3": 9.90771803829e-07,
        "4,4": -1.88560802735e-07,
        "5,0": 6.85323475630e-08,
        "5,1": -6.21012128528e-08,
        "5,2": 6.52438297612e-07,
        "5,3": -4.51955406071e-07,
        "5,4": -2.95301647654e-07,
        "5,5": 1.74971983203e-07,
        "6,0": -1.49957994714e-07,
        "6,1": -7.60879384947e-08,
        "6,2": 4.81732442832e-08,
        "6,3": 5.71731294341e-08,
        "6,4": -8.62142660109e-08,
        "6,5": -2.67133325490e-07,
        "6,6": 9.67616121092e-09,
        "7,0": 9.09789378772e-08,
        "7,1": 2.80123585133e-07,
        "7,2": 3.30370838922e-07,
        "7,3": 2.50288367783e-07,
        "7,4": -2.75013345175e-07,
        "7,5": 1.65319426546e-09,
        "7,6": -3.58790456910e-07,
        "7,7": 1.27524089304e-09,
        "8,0": 4.91823117386e-08,
        "8,1": 2.29947699968e-08,
        "8,2": 8.01552407105e-08,
        "8,3": -1.94452820919e-08,
        "8,4": -2.44375743829e-07,
        "8,5": -2.57072765115e-08,
        "8,6": -6.58805509184e-08,
        "8,7": 6.72245705490e-08,
        "8,8": -1.24034373131e-07,
    },
    "S": {
        "2,0": 0.0,
        "2,1": 1.19528012031e-09,
        "2,2": -1.40016683654e-06,
        "3,0": 0.0,
        "3,1": 2.48513158716e-07,
        "3,2": -6.19025944205e-07,
        "3,3": 1.41435626958e-06,
        "4,0": 0.0,
        "4,1": -4.73440265853e-07,
        "4,2": 6.62679909767e-07,
        "4,3": -2.00956723567e-07,
        "4,4": 3.08853169333e-07,
        "5,0": 0.0,
        "5,1": -9.44226127525e-08,
        "5,2": -3.23349612668e-07,
        "5,3": -2.14955408306e-07,
        "5,4": 4.96658876769e-08,
        "5,5": -6.69384278219e-07,
        "6,0": 0.0,
        "6,1": 2.62890545501e-08,
        "6,2": -3.73728201347e-07,
        "6,3": 9.02694517163e-09,
        "6,4": -4.71408154267e-07,
        "6,5": -5.36488432483e-07,
        "6,6": -2.37192006935e-07,
        "7,0": 0.0,
        "7,1": 9.52041143200e-08,
        "7,2": 9.31445102567e-08,
        "7,3": -2.16955346635e-07,
        "7,4": -1.24041559661e-07,
        "7,5": 1.79725387292e-08,
        "7,6": 1.51773784621e-07,
        "7,7": 2.41634148204e-08,
        "8,0": 0.0,
        "8,1": 5.87059417003e-08,
        "8,2": 6.52629699974e-08,
        "8,3": -8.62266641827e-08,
        "8,4": 6.97942862939e-08,
        "8,5": 8.91834599465e-08,
        "8,6": 3.08926029250e-07,
        "8,7": 7.48470804847e-08,
        "8,8": 1.20545659472e-07,
    },
}

# Verified normalized LP165P / GRAIL Moon Stokes coefficients up to 8x8 (fallback)
BUILTIN_MOON_LP165P_8X8: dict[str, object] = {
    "source": "LP165P/GRAIL (built-in verified 8x8 normalized)",
    "gm_km3_s2": 4902.800118,
    "r_ref_km": 1738.0,
    "max_degree": 8,
    "C": {
        "2,0": -9.08808346e-05,
        "2,1": -1.860e-09,
        "2,2": 3.4673798e-05,
        "3,0": -3.19738e-06,
        "3,1": 2.63376e-05,
        "3,2": 1.41684e-05,
        "3,3": 1.22755e-05,
        "4,0": 3.2266e-06,
        "4,1": -5.6890e-06,
        "4,2": -7.0680e-06,
        "4,3": -1.3396e-06,
        "4,4": -6.0265e-06,
        "5,0": -2.230e-07,
        "5,1": -1.044e-06,
        "5,2": 4.212e-06,
        "5,3": 4.749e-07,
        "5,4": 2.910e-06,
        "5,5": 3.063e-06,
        "6,0": 3.749e-06,
        "6,1": 1.547e-06,
        "6,2": -4.642e-06,
        "6,3": -3.149e-06,
        "6,4": 4.197e-07,
        "6,5": -1.787e-06,
        "6,6": -4.633e-06,
        "7,0": 5.514e-06,
        "7,1": 7.669e-06,
        "7,2": -1.116e-06,
        "7,3": 4.303e-07,
        "7,4": 9.371e-07,
        "7,5": -1.163e-06,
        "7,6": -1.104e-06,
        "7,7": 1.471e-06,
        "8,0": 2.137e-06,
        "8,1": -8.257e-07,
        "8,2": 2.576e-06,
        "8,3": -2.416e-06,
        "8,4": 2.660e-06,
        "8,5": -1.743e-06,
        "8,6": 2.186e-06,
        "8,7": -1.012e-06,
        "8,8": 1.653e-06,
    },
    "S": {
        "2,0": 0.0,
        "2,1": 3.43e-09,
        "2,2": 1.71e-09,
        "3,0": 0.0,
        "3,1": 5.451e-06,
        "3,2": 4.889e-06,
        "3,3": -1.771e-06,
        "4,0": 0.0,
        "4,1": 1.648e-06,
        "4,2": -6.784e-06,
        "4,3": -1.347e-05,
        "4,4": 3.937e-06,
        "5,0": 0.0,
        "5,1": -3.860e-06,
        "5,2": 1.242e-06,
        "5,3": 8.698e-06,
        "5,4": 5.714e-07,
        "5,5": -3.144e-06,
        "6,0": 0.0,
        "6,1": -2.757e-06,
        "6,2": -1.872e-06,
        "6,3": -3.409e-06,
        "6,4": -4.160e-06,
        "6,5": -8.404e-06,
        "6,6": 5.762e-06,
        "7,0": 0.0,
        "7,1": 1.777e-06,
        "7,2": 4.197e-06,
        "7,3": 2.752e-06,
        "7,4": 1.298e-06,
        "7,5": -1.662e-06,
        "7,6": 2.724e-06,
        "7,7": 1.199e-06,
        "8,0": 0.0,
        "8,1": 2.138e-06,
        "8,2": 1.878e-06,
        "8,3": 1.608e-06,
        "8,4": -2.142e-06,
        "8,5": 2.094e-06,
        "8,6": 7.826e-07,
        "8,7": 1.766e-06,
        "8,8": -1.031e-06,
    },
}

# Verified normalized Mars GMM-3 / MRO120D Stokes coefficients up to 8x8 (Genova et al., Icarus 2016)
BUILTIN_MARS_GMM3_8X8: dict[str, object] = {
    "source": "GMM-3/MRO120D (built-in verified 8x8 normalized, Genova et al. 2016)",
    "gm_km3_s2": 42828.375816,
    "r_ref_km": 3396.0,
    "max_degree": 8,
    "C": {
        "2,0": -8.74505460e-04,
        "2,1": 4.21000000e-10,
        "2,2": -8.46359040e-05,
        "3,0": -1.18970800e-05,
        "3,1": 3.80586000e-06,
        "3,2": -1.59479000e-05,
        "3,3": 3.50554000e-05,
        "4,0": 5.12880000e-06,
        "4,1": 4.20540000e-06,
        "4,2": -9.49500000e-07,
        "4,3": 6.45350000e-06,
        "4,4": 3.05810000e-06,
        "5,0": -1.72790000e-06,
        "5,1": 4.74900000e-07,
        "5,2": -4.25910000e-06,
        "5,3": 3.43370000e-06,
        "5,4": -4.60250000e-06,
        "5,5": -4.44720000e-06,
        "6,0": 1.35180000e-06,
        "6,1": 1.72590000e-06,
        "6,2": 9.10300000e-07,
        "6,3": 8.60900000e-07,
        "6,4": 1.07360000e-06,
        "6,5": 1.80580000e-06,
        "6,6": 2.60120000e-06,
        "7,0": 1.15860000e-06,
        "7,1": 1.36350000e-06,
        "7,2": 1.56370000e-06,
        "7,3": 4.44200000e-07,
        "7,4": 1.01890000e-06,
        "7,5": -9.71900000e-07,
        "7,6": -1.27680000e-06,
        "7,7": 1.24350000e-06,
        "8,0": -3.02700000e-07,
        "8,1": 5.21100000e-07,
        "8,2": 8.07500000e-07,
        "8,3": -6.99300000e-07,
        "8,4": 6.48900000e-07,
        "8,5": -5.54700000e-07,
        "8,6": -5.29100000e-07,
        "8,7": 5.01900000e-07,
        "8,8": 2.13200000e-07,
    },
    "S": {
        "2,0": 0.0,
        "2,1": -3.14000000e-10,
        "2,2": 4.89346260e-05,
        "3,0": 0.0,
        "3,1": 2.51773000e-05,
        "3,2": 8.36270000e-06,
        "3,3": 2.55712000e-05,
        "4,0": 0.0,
        "4,1": 3.74950000e-06,
        "4,2": -8.97620000e-06,
        "4,3": -1.96600000e-07,
        "4,4": -1.28695000e-05,
        "5,0": 0.0,
        "5,1": 2.28800000e-07,
        "5,2": -1.19040000e-06,
        "5,3": 3.04000000e-07,
        "5,4": -3.45730000e-06,
        "5,5": 3.81650000e-06,
        "6,0": 0.0,
        "6,1": -1.56460000e-06,
        "6,2": 1.15830000e-06,
        "6,3": 6.72700000e-07,
        "6,4": 2.27750000e-06,
        "6,5": 1.56510000e-06,
        "6,6": 6.45300000e-07,
        "7,0": 0.0,
        "7,1": 4.21200000e-07,
        "7,2": -5.31600000e-07,
        "7,3": -1.20160000e-06,
        "7,4": 2.71200000e-07,
        "7,5": 1.37600000e-06,
        "7,6": -7.30200000e-07,
        "7,7": -3.26100000e-07,
        "8,0": 0.0,
        "8,1": 4.30200000e-07,
        "8,2": -4.41600000e-07,
        "8,3": 3.09500000e-07,
        "8,4": -1.16360000e-06,
        "8,5": -3.17500000e-07,
        "8,6": -1.14200000e-06,
        "8,7": 6.08600000e-07,
        "8,8": 6.32200000e-07,
    },
}


def download_file(url: str, dest: pathlib.Path, timeout: int = 120) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest.with_name(f"{dest.name}.part")
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "lunar-hpop/0.1 (scientific orbit modeling)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp_path, "wb") as f:
            while chunk := resp.read(1024 * 256):
                f.write(chunk)
        os.replace(tmp_path, dest)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink(missing_ok=True)
        raise


def parse_icgem_gfc(text: str, max_deg: int = 20, source_name: str = "ICGEM") -> dict:
    gm_m3 = None
    r_m = None
    c_dict: dict[str, float] = {}
    s_dict: dict[str, float] = {}
    in_header = True
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if in_header:
            if line.startswith("earth_gravity_constant") or line.startswith("gravity_constant"):
                gm_m3 = float(line.split()[1].replace("D", "E"))
            elif line.startswith("radius"):
                r_m = float(line.split()[1].replace("D", "E"))
            elif line.startswith("end_of_head"):
                in_header = False
            continue
        parts = line.split()
        if len(parts) >= 5 and parts[0] in ("gfc", "gfct"):
            n = int(parts[1])
            m = int(parts[2])
            if n <= max_deg and n >= 2:
                key = f"{n},{m}"
                c_dict[key] = float(parts[3].replace("D", "E"))
                s_dict[key] = float(parts[4].replace("D", "E"))
    if gm_m3 is None or r_m is None or "2,0" not in c_dict:
        raise ValueError("Invalid GFC header or missing coefficients")
    return {
        "source": source_name,
        "gm_km3_s2": gm_m3 / 1e9,
        "r_ref_km": r_m / 1e3,
        "max_degree": max_deg,
        "C": c_dict,
        "S": s_dict,
    }


def coeffs_to_matrix_json(raw: dict) -> dict:
    max_deg = int(raw["max_degree"])
    C = [[0.0] * (max_deg + 1) for _ in range(max_deg + 1)]
    S = [[0.0] * (max_deg + 1) for _ in range(max_deg + 1)]
    C[0][0] = 1.0
    for k, v in raw["C"].items():
        n, m = map(int, k.split(","))
        if n <= max_deg and m <= n:
            C[n][m] = float(v)
    for k, v in raw["S"].items():
        n, m = map(int, k.split(","))
        if n <= max_deg and m <= n:
            S[n][m] = float(v)
    return {
        "source": raw["source"],
        "gm_km3_s2": raw["gm_km3_s2"],
        "r_ref_km": raw["r_ref_km"],
        "max_degree": max_deg,
        "C": C,
        "S": S,
    }


def setup_ephemeris() -> None:
    if EPHEM_PATH.exists() and EPHEM_PATH.stat().st_size > 25_000_000:
        print(f"DE440s already present ({EPHEM_PATH.stat().st_size / 1e6:.2f} MB)")
    else:
        last_err = None
        for url in DE440S_URLS:
            try:
                print(f"Downloading DE440s from {url} ...")
                download_file(url, EPHEM_PATH, timeout=300)
                print(f"Downloaded DE440s ({EPHEM_PATH.stat().st_size / 1e6:.2f} MB)")
                break
            except Exception as exc:
                print(f"Failed from {url}: {exc}")
                last_err = exc
        else:
            raise RuntimeError(f"All DE440s download URLs failed: {last_err}")
    kernel = SPK.open(str(EPHEM_PATH))
    pairs = [(seg.center, seg.target) for seg in kernel.segments]
    kernel.close()
    print(f"Verified DE440s SPK segments count={len(pairs)}")


def setup_gravity(path: pathlib.Path, url: str, name: str, fallback: dict, max_deg: int = 20) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        try:
            existing = json.loads(path.read_text(encoding="utf-8"))
            if existing.get("max_degree", 0) >= 8 and len(existing.get("C", [])) >= 9:
                print(f"{name} already present: {existing['source']} ({existing['max_degree']}x{existing['max_degree']})")
                return
        except Exception:
            pass

    try:
        print(f"Fetching {name} up to {max_deg}x{max_deg} from {url} ...")
        req = urllib.request.Request(url, headers={"User-Agent": "lunar-hpop/0.1"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            text = resp.read().decode("utf-8", errors="replace")
        parsed = parse_icgem_gfc(text, max_deg=max_deg, source_name=f"{name} (ICGEM {max_deg}x{max_deg})")
        out = coeffs_to_matrix_json(parsed)
        path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"Saved {name}: {out['source']}")
    except Exception as exc:
        print(f"Remote fetch for {name} failed ({exc}); writing verified built-in 8x8 fallback.")
        out = coeffs_to_matrix_json(fallback)
        path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"Saved {name}: {out['source']}")


def setup_mars_gravity(path: pathlib.Path, fallback: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        try:
            existing = json.loads(path.read_text(encoding="utf-8"))
            if existing.get("max_degree", 0) >= 8 and len(existing.get("C", [])) >= 9:
                print(f"Mars GMM-3 already present: {existing['source']} ({existing['max_degree']}x{existing['max_degree']})")
                return
        except Exception:
            pass
    out = coeffs_to_matrix_json(fallback)
    path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved Mars GMM-3: {out['source']}")


def main() -> None:
    setup_ephemeris()
    setup_gravity(EARTH_GRAV_PATH, ICGEM_EGM96_URL, "Earth EGM96", BUILTIN_EARTH_EGM96_8X8, max_deg=20)
    setup_gravity(MOON_GRAV_PATH, ICGEM_GLGM3_URL, "Moon GLGM-3", BUILTIN_MOON_LP165P_8X8, max_deg=20)
    setup_mars_gravity(MARS_GRAV_PATH, BUILTIN_MARS_GMM3_8X8)


if __name__ == "__main__":
    main()
