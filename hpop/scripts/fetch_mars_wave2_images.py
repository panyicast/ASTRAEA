"""Download official/public-domain Wikimedia Commons spacecraft archival photos for Mars Wave 2 (18 missions)."""

from __future__ import annotations

import json
import pathlib
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "webui" / "assets" / "spacecraft"
UA = "ASTRAEA-OrbitAtlas/1.0 (https://github.com/astraea-atlas; educational spacecraft trajectory archive)"

WIKIMEDIA_MAP: dict[str, tuple[str, str, str, str]] = {
    "MARINER_3": ("File:Mariner 3 and 4.jpg", "官方档案照", "NASA/JPL 水手 3/4 号探测器（Mariner 3/4）实拍档案", "NASA/JPL Mariner 3 & 4 spacecraft archival photo"),
    "MARINER_4": ("File:Mariner 3 and 4.jpg", "官方档案照", "NASA/JPL 水手 4 号探测器（人类首次成功飞越火星）", "NASA/JPL Mariner 4 spacecraft (first successful Mars flyby)"),
    "MARINER_6": ("File:Mariner6.jpg", "官方档案照", "NASA/JPL 水手 6 号探测器实拍档案（1969 年火星赤道飞越）", "NASA/JPL Mariner 6 spacecraft archival photo (1969 Mars equatorial flyby)"),
    "MARINER_7": ("File:Mariner 6-7.png", "官方档案图", "NASA/JPL 水手 6/7 号火星探测器构型档案图", "NASA/JPL Mariner 6 & 7 spacecraft configuration archive"),
    "MARINER_9": ("File:Mariner09.jpg", "官方档案照", "NASA/JPL 水手 9 号探测器（人类首颗环绕另一行星的人造卫星）", "NASA/JPL Mariner 9 spacecraft (first orbiter of another planet)"),
    "MARS_OBSERVER": ("File:Mars Observer 2.jpg", "官方渲染图", "NASA/JPL 火星观察者号探测器官方档案图", "NASA/JPL Mars Observer spacecraft official rendering"),
    "MARS_1": ("File:The_Soviet_Union_1964_CPA_3013_stamp_(Space_Exploration._Mars_1_spacecraft).jpg", "历史档案", "苏联 1964 年纪念火星 1 号（2MV-4）探测器历史邮票档案", "Soviet 1964 commemorative stamp archive depicting Mars 1 (2MV-4)"),
    "ZOND_2": ("File:Zond_2.jpg", "历史档案照", "苏联探测器 2 号（Zond 2 / 3MV-4）火星探测器档案照", "Soviet Zond 2 (3MV-4) Mars probe archival photo"),
    "MARS_2": ("File:Soviet_Union-1972-Stamp-0.06._Mars_2.jpg", "历史档案", "苏联 1972 年纪念火星 2 号（M-71）探测器历史邮票档案", "Soviet 1972 commemorative stamp archive depicting Mars 2 (M-71)"),
    "MARS_3": ("File:Mars_3.png", "历史档案图", "苏联火星 3 号（M-71）轨道器与人类首颗火星软着陆器构型", "Soviet Mars 3 (M-71) orbiter and first Mars soft lander"),
    "MARS_4": ("File:Mars_4-5.jpg", "历史档案照", "苏联火星 4/5 号（3MS）重型火星轨道器档案照", "Soviet Mars 4/5 (3MS) Mars orbiter archival photo"),
    "MARS_5": ("File:Mars_4-5.jpg", "历史档案照", "苏联火星 5 号（3MS）环火轨道器档案照", "Soviet Mars 5 (3MS) Mars orbiter archival photo"),
    "MARS_6": ("File:Mars_6.jpg", "历史档案照", "苏联火星 6 号（3MP）飞越母船与着陆器档案照", "Soviet Mars 6 (3MP) bus and lander archival photo"),
    "MARS_7": ("File:Mars_6.jpg", "同系列参考", "苏联 3MP 系列火星 6/7 号同型探测器档案照", "Soviet 3MP series Mars 6/7 sister spacecraft archival photo"),
    "PHOBOS_1": ("File:Phobos_Marte.jpg", "官方渲染图", "苏联 1F 平台福波斯 1 号（Phobos 1）火卫一探测器档案图", "Soviet 1F Phobos 1 spacecraft archival illustration (NASA/NSSDCA)"),
    "PHOBOS_2": ("File:Phobos_Marte.jpg", "官方渲染图", "苏联 1F 平台福波斯 2 号（Phobos 2）环火与火卫一交会探测器", "Soviet 1F Phobos 2 Mars & Phobos rendezvous spacecraft illustration"),
    "MARS_96": ("File:Mars-96_3s.jpg", "官方档案图", "俄罗斯火星 96 号（Mars 96 / M1）轨道器与多着陆器构型", "Russian Mars 96 (M1) orbiter and landers configuration"),
    "PHOBOS_GRUNT": ("File:Model_of_Phobos-Grunt_spacecraft_without_labels.jpg", "1:1 模型", "俄罗斯福布斯-土壤号（含萤火一号）探测器展示模型", "Russian Phobos-Grunt spacecraft (with Yinghuo-1) exhibition model"),
}


def fetch_thumb_url(file_title: str, width: int = 960) -> str | None:
    params = urllib.parse.urlencode(
        {
            "action": "query",
            "titles": file_title,
            "prop": "imageinfo",
            "iiprop": "url",
            "iiurlwidth": str(width),
            "format": "json",
        }
    )
    url = f"https://commons.wikimedia.org/w/api.php?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=25) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    pages = data.get("query", {}).get("pages", {})
    for page in pages.values():
        infos = page.get("imageinfo")
        if infos:
            return infos[0].get("thumburl") or infos[0].get("url")
    return None


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    reg_path = ROOT / "webui" / "registry" / "spacecraft_images.json"
    reg = json.loads(reg_path.read_text(encoding="utf-8"))
    cache: dict[str, bytes] = {}
    ok_cnt = 0

    for mid, (file_title, tag_cn, cap_cn, cap_en) in WIKIMEDIA_MAP.items():
        dst = OUT_DIR / f"{mid}.jpg"
        try:
            if file_title not in cache:
                img_url = fetch_thumb_url(file_title)
                if not img_url:
                    print(f"[MISS] {mid}: no imageinfo for {file_title}", flush=True)
                    continue
                req = urllib.request.Request(img_url, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    cache[file_title] = resp.read()
            dst.write_bytes(cache[file_title])
            source_url = "https://commons.wikimedia.org/wiki/" + urllib.parse.quote(file_title.replace(" ", "_"), safe=":/")
            reg[mid] = {
                "file": f"{mid}.jpg",
                "tag_cn": tag_cn,
                "caption_cn": cap_cn,
                "caption_en": cap_en,
                "credit": "Wikimedia Commons · Public Domain / Archive",
                "source_url": source_url,
            }
            ok_cnt += 1
            print(f"[OK] {mid} <- {file_title} ({len(cache[file_title]) // 1024} KiB)", flush=True)
        except Exception as exc:
            print(f"[ERR] {mid} ({file_title}): {exc}", flush=True)

    reg_path.write_text(json.dumps(reg, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"\nDownloaded & registered {ok_cnt}/{len(WIKIMEDIA_MAP)} spacecraft images.", flush=True)


if __name__ == "__main__":
    main()
