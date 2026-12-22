"""Download & register verified Wikimedia Commons archival images for Lunar Wave 4 (23 early US lunar missions)."""

from __future__ import annotations

import json
import pathlib
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
IMG_DIR = ROOT / "webui" / "assets" / "spacecraft"
REG_PATH = ROOT / "webui" / "registry" / "spacecraft_images.json"
UA = "ASTRAEA-OrbitAtlas/1.0 (https://github.com/astraea-atlas; educational archival spacecraft atlas)"

# (mission_id, Wikimedia Commons File title, caption_cn, credit)
TARGETS: list[tuple[str, str, str, str]] = [
    ("PIONEER_4", "File:Pioneer 4 von Braun at control center.jpg", "先驱者 4 号与喷气推进实验室任务控制中心历史档案照", "NASA / JPL (Public Domain)"),
    ("RANGER_3", "File:Ranger 3-4-5 Probe.jpg", "徘徊者 3 号（Block II）探测器档案照", "NASA / JPL (Public Domain)"),
    ("RANGER_4", "File:Ranger 3-4-5 Probe.jpg", "徘徊者 4 号（Block II 同型平台）探测器档案照", "NASA / JPL (Public Domain)"),
    ("RANGER_5", "File:Ranger 3-4-5 Probe.jpg", "徘徊者 5 号（Block II 同型平台）探测器档案照", "NASA / JPL (Public Domain)"),
    ("RANGER_6", "File:Ranger 6 lift off KSC-64PC-0002.jpg", "徘徊者 6 号宇宙神-阿金纳 B 发射升空档案照", "NASA / KSC (Public Domain)"),
    ("RANGER_7", "File:The Ranger Spacecraft GPN-2000-001979.jpg", "徘徊者 7 号（Block III）6 相机成像探测器档案照", "NASA / JPL (Public Domain)"),
    ("RANGER_8", "File:The Ranger Spacecraft GPN-2000-001979.jpg", "徘徊者 8 号（Block III 同型）静海侦察探测器档案照", "NASA / JPL (Public Domain)"),
    ("RANGER_9", "File:Ranger 9 launch.jpg", "徘徊者 9 号发射升空档案照", "NASA / KSC (Public Domain)"),
    ("SURVEYOR_1", "File:Surveyor 1 Fig 3-36a.jpg", "勘测者 1 号风暴洋软着陆器档案图 (NASA SP-184)", "NASA / JPL (Public Domain)"),
    ("SURVEYOR_2", "File:Surveyor 2 launch.jpg", "勘测者 2 号宇宙神-半人马座发射档案照", "NASA / KSC (Public Domain)"),
    ("SURVEYOR_3", "File:Apollo 12 landing site imaged by LRO, 2011.jpg", "勘测者 3 号与阿波罗 12 号着陆区 LRO 实拍档案图", "NASA / GSFC / ASU (Public Domain)"),
    ("SURVEYOR_4", "File:Surveyor 4 launch.jpg", "勘测者 4 号宇宙神-半人马座发射档案照", "NASA / KSC (Public Domain)"),
    ("SURVEYOR_5", "File:Surveyor 5 - lab.jpg", "勘测者 5 号总装测试档案照", "NASA / JPL (Public Domain)"),
    ("SURVEYOR_6", "File:Surveyor 6 on the plains of Sinus Medii (LROC7).jpg", "勘测者 6 号中央湾着陆点 LRO 实拍档案图", "NASA / GSFC / ASU (Public Domain)"),
    ("SURVEYOR_7", "File:Surveyor 7 Fig 3-43.jpg", "勘测者 7 号第谷环形山北缘高地着陆档案图 (NASA SP-184)", "NASA / JPL (Public Domain)"),
    ("LUNAR_ORBITER_1", "File:Lunar orbiter 1 (large).jpg", "月球轨道器 1 号探测器测试档案照", "NASA / Langley (Public Domain)"),
    ("LUNAR_ORBITER_2", "File:Lunar Orbiter.jpg", "月球轨道器 2 号（波音同型平台）探测器档案照", "NASA / Langley (Public Domain)"),
    ("LUNAR_ORBITER_3", "File:Lunar Orbiter.jpg", "月球轨道器 3 号（波音同型平台）探测器档案照", "NASA / Langley (Public Domain)"),
    ("LUNAR_ORBITER_4", "File:Lunar orbiter 1 (large).jpg", "月球轨道器 4 号（近极轨全月测绘同型平台）档案照", "NASA / Langley (Public Domain)"),
    ("LUNAR_ORBITER_5", "File:Lunar Orbiter.jpg", "月球轨道器 5 号（波音同型平台）探测器档案照", "NASA / Langley (Public Domain)"),
    ("EXPLORER_33", "File:Explorer 33.jpg", "探险者 33 号 (IMP-D / AIMP-1) 卫星档案照", "NASA / GSFC (Public Domain)"),
    ("EXPLORER_35", "File:Explorer 35 IMP-E.jpg", "探险者 35 号 (IMP-E / AIMP-2) 环月磁层卫星档案照", "NASA / GSFC (Public Domain)"),
    ("EXPLORER_49", "File:RAE B.jpg", "探险者 49 号 (RAE-B) 环月射电天文卫星档案照", "NASA / GSFC (Public Domain)"),
]


def fetch_commons_url(file_title: str) -> str:
    params = urllib.parse.urlencode({
        "action": "query",
        "titles": file_title,
        "prop": "imageinfo",
        "iiprop": "url",
        "iiurlwidth": "800",
        "format": "json",
    })
    api_url = f"https://commons.wikimedia.org/w/api.php?{params}"
    req = urllib.request.Request(api_url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    pages = data.get("query", {}).get("pages", {})
    for page in pages.values():
        infos = page.get("imageinfo")
        if infos:
            return infos[0].get("thumburl") or infos[0]["url"]
    raise RuntimeError(f"Commons imageinfo not found for {file_title}")


def main() -> None:
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    reg = json.loads(REG_PATH.read_text(encoding="utf-8"))
    url_cache: dict[str, bytes] = {}
    ok = 0
    failed: list[str] = []
    for mid, title, caption, credit in TARGETS:
        out_path = IMG_DIR / f"{mid}.jpg"
        try:
            if title not in url_cache:
                img_url = fetch_commons_url(title)
                req = urllib.request.Request(img_url, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=45) as resp:
                    url_cache[title] = resp.read()
                time.sleep(0.5)
            out_path.write_bytes(url_cache[title])
            reg[mid] = {
                "file": f"{mid}.jpg",
                "tag_cn": "历史档案",
                "caption_cn": caption,
                "caption_en": title.removeprefix("File:").rsplit(".", 1)[0],
                "credit": credit,
                "source_url": f"https://commons.wikimedia.org/wiki/{urllib.parse.quote(title.replace(' ', '_'), safe=':/')}",
            }
            print(f"[OK] {mid} <- {title} ({len(url_cache[title]) // 1024} KiB)", flush=True)
            ok += 1
        except Exception as exc:
            print(f"[FAIL] {mid} <- {title}: {exc}", flush=True)
            failed.append(mid)
    REG_PATH.write_text(json.dumps(reg, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"\nDownloaded & registered {ok}/{len(TARGETS)} Wave 4 archival images (failed={len(failed)}).", flush=True)


if __name__ == "__main__":
    main()
