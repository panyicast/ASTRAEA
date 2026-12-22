"""Download official/public-domain Wikimedia Commons spacecraft archival photos for Lunar Wave 3 (7 Late Soviet missions)."""

from __future__ import annotations

import json
import pathlib
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "webui" / "assets" / "spacecraft"
UA = "ASTRAEA-OrbitAtlas/1.0 (https://github.com/astraea-atlas; educational spacecraft trajectory archive)"

# Each entry: (primary_file, fallback_file, tag_cn, cap_cn, cap_en)
WIKIMEDIA_MAP: dict[str, tuple[str, str | None, str, str, str]] = {
    "LUNA_16": (
        "File:Luna 16.jpg",
        "File:Luna sample return and Lunokhod lunar rover models.jpg",
        "馆藏实物模型",
        "苏联月球 16 号（Luna 16 / Ye-8-5）人类首台无人采样返回器全尺寸模型（莫斯科宇航博物馆）",
        "Soviet Luna 16 (Ye-8-5) first robotic lunar sample-return spacecraft mockup at Memorial Museum of Cosmonautics",
    ),
    "LUNA_17": (
        "File:Luna 17 lander.png",
        "File:Lunokhod-1 model.jpg",
        "任务构型图",
        "苏联月球 17 号（Luna 17 / Ye-8）着陆平台与月球车 1 号（Lunokhod 1）构型档案",
        "Soviet Luna 17 (Ye-8) lander stage carrying Lunokhod 1 lunar rover archival depiction",
    ),
    "LUNA_19": (
        "File:Luna 17 lander.png",
        "File:Luna 16.jpg",
        "同型平台图",
        "苏联 Ye-8 系列重型平台架构（月球 19 号为基于该平台改装的 Ye-8LS 环月科学轨道器）",
        "Soviet Ye-8 heavy lunar platform reference (Luna 19 flew as the Ye-8LS orbital variant)",
    ),
    "LUNA_20": (
        "File:Luna sample return and Lunokhod lunar rover models.jpg",
        "File:Luna 16.jpg",
        "馆藏实物模型",
        "苏联 Ye-8-5 无人采样返回器与月球车展品（月球 20 号同型阿波罗尼奥斯高地采样返回构型）",
        "Soviet Ye-8-5 lunar sample-return lander and Lunokhod models (Luna 20 highlands sample-return class)",
    ),
    "LUNA_21": (
        "File:Luna 21.jpg",
        "File:Moon walker - Lunokhod 2.jpg",
        "馆藏实物照",
        "苏联月球 21 号（Luna 21）与月球车 2 号（Lunokhod 2）馆藏展品实拍",
        "Soviet Luna 21 / Lunokhod 2 lunar rover exhibition spacecraft",
    ),
    "LUNA_22": (
        "File:Luna 24 space craft, Cosmo Isle Hakui.jpg",
        "File:Luna 16.jpg",
        "同型平台图",
        "苏联 Ye-8 系列重型着陆/轨道通用平台备份实物（月球 22 号为 Ye-8LS 环月测绘改型）",
        "Soviet Ye-8 series heavy lunar bus flight-spare hardware (Luna 22 flew as the Ye-8LS mapping orbiter)",
    ),
    "LUNA_24": (
        "File:Luna 24 space craft, Cosmo Isle Hakui.jpg",
        "File:Luna 16.jpg",
        "备份实物照",
        "苏联月球 24 号（Luna 24 / Ye-8-5M）深钻采样返回器实物备份（日本羽咋宇宙科学博物馆）",
        "Soviet Luna 24 (Ye-8-5M) flight-spare spacecraft on display at Cosmo Isle Hakui, Japan",
    ),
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

    for mid, (primary_title, fallback_title, tag_cn, cap_cn, cap_en) in WIKIMEDIA_MAP.items():
        dst = OUT_DIR / f"{mid}.jpg"
        chosen_title = None
        for title in [t for t in (primary_title, fallback_title) if t]:
            try:
                if title not in cache:
                    img_url = fetch_thumb_url(title)
                    if not img_url:
                        print(f"[MISS] {mid}: no imageinfo for {title}", flush=True)
                        continue
                    req = urllib.request.Request(img_url, headers={"User-Agent": UA})
                    with urllib.request.urlopen(req, timeout=30) as resp:
                        cache[title] = resp.read()
                chosen_title = title
                break
            except Exception as exc:
                print(f"[WARN] {mid} ({title}): {exc}", flush=True)

        if not chosen_title:
            print(f"[ERR] {mid}: all candidates failed!", flush=True)
            continue

        dst.write_bytes(cache[chosen_title])
        source_url = "https://commons.wikimedia.org/wiki/" + urllib.parse.quote(
            chosen_title.replace(" ", "_"), safe=":/"
        )
        reg[mid] = {
            "file": f"{mid}.jpg",
            "tag_cn": tag_cn,
            "caption_cn": cap_cn,
            "caption_en": cap_en,
            "credit": "Wikimedia Commons · Public Domain / Archive",
            "source_url": source_url,
        }
        ok_cnt += 1
        print(f"[OK] {mid} <- {chosen_title} ({len(cache[chosen_title]) // 1024} KiB)", flush=True)

    reg_path.write_text(json.dumps(reg, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"\nDownloaded & registered {ok_cnt}/{len(WIKIMEDIA_MAP)} spacecraft images.", flush=True)


if __name__ == "__main__":
    main()
