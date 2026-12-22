"""Download official/public-domain Wikimedia Commons spacecraft archival photos for Lunar Wave 2 (21 Soviet missions)."""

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
    "LUNA_1": (
        "File:Luna 1 - 2 Spacecraft.png",
        None,
        "历史档案图",
        "苏联月球 1 号（Luna 1 / Mechta）Ye-1 球形深空探测器档案",
        "Soviet Luna 1 (Mechta) Ye-1 spherical lunar probe archival image",
    ),
    "LUNA_2": (
        "File:Kansas Cosmosphere Luna 2 Pennant 2013.JPG",
        "File:Luna 1 - 2 Spacecraft.png",
        "馆藏实物照",
        "苏联月球 2 号（Luna 2）月面撞击器纪念徽章球体展品",
        "Soviet Luna 2 pennant sphere replica at Kansas Cosmosphere",
    ),
    "LUNA_3": (
        "File:Luna-3 phototelegraph system at Tsiolkovsky State Museum of the History of Cosmonautics.jpg",
        "File:Luna 3.jpg",
        "馆藏实物照",
        "苏联月球 3 号（Luna 3）月背摄影与传真成像系统展品",
        "Soviet Luna 3 far-side phototelegraph imaging system at Tsiolkovsky Museum",
    ),
    "LUNA_4": (
        "File:The Soviet Union 1963 CPA 2850 stamp (Soviet Rocket to the Moon . 'Luna 4' approaching moon).jpg",
        "File:Luna 9 Musee du Bourget P1010505.JPG",
        "历史档案图",
        "1963 年苏联月球 4 号（Luna 4）飞越月球纪念邮票档案",
        "1963 Soviet commemorative stamp depicting Luna 4 approaching the Moon",
    ),
    "LUNA_5": (
        "File:Moon map Smart 1 Ranger 9 Luna 5 Surveyor 7 Apollo 14.png",
        "File:Luna 9 Musee du Bourget P1010505.JPG",
        "落点档案图",
        "月球 5 号（Luna 5）哥白尼环形山附近撞击位置月面标绘图",
        "Lunar map showing Luna 5 impact site near Copernicus crater",
    ),
    "LUNA_6": (
        "File:Luna 9 Musee du Bourget P1010505.JPG",
        None,
        "同型展品照",
        "苏联 Ye-6 平台同型探测器（月球 6 号与月球 9 号同属 Ye-6 构型）展品",
        "Soviet Ye-6 lunar lander bus exhibition model (same platform as Luna 6)",
    ),
    "LUNA_7": (
        "File:Moon map Luna 17 Luna 2 Apollo 15 Surveyor 6 Surveyor 4 Luna 7 Luna 8 Luna 11.png",
        "File:Luna 9 Musee du Bourget P1010505.JPG",
        "落点档案图",
        "月球 7 号（Luna 7）风暴洋撞击区月面标绘档案图",
        "Lunar map showing Luna 7 impact site in Oceanus Procellarum",
    ),
    "LUNA_8": (
        "File:Luna 8 and 9 locations Planitia Descensus 3214 med.jpg",
        "File:Luna 9 Musee du Bourget P1010505.JPG",
        "落点实拍图",
        "月球 8 号与月球 9 号在风暴洋降落平原的撞击/着陆位置轨道影像",
        "Orbital image of Luna 8 and Luna 9 sites in Planitia Descensus",
    ),
    "LUNA_9": (
        "File:Luna 9 Space Probe.jpg",
        "File:Luna 9 Musee du Bourget P1010505.JPG",
        "馆藏实物照",
        "苏联月球 9 号（Luna 9）人类首台月面软着陆舱展品实拍",
        "Soviet Luna 9 first lunar soft-landing capsule exhibition model",
    ),
    "LUNA_10": (
        "File:Luna 10 Space Probe.jpg",
        None,
        "馆藏实物照",
        "苏联月球 10 号（Luna 10）人类首颗月球人造卫星展品",
        "Soviet Luna 10 first artificial lunar satellite exhibition model",
    ),
    "LUNA_11": (
        "File:1966 CPA 3381.jpg",
        "File:Luna 10 Space Probe.jpg",
        "历史档案图",
        "1966 年苏联月球 11 号（Luna 11）环月探测器纪念档案",
        "1966 Soviet commemorative archive depicting Luna 11 lunar orbiter",
    ),
    "LUNA_12": (
        "File:LUNA 11 12 13.jpg",
        "File:Luna 10 Space Probe.jpg",
        "历史档案图",
        "苏联月球 11/12/13 号（Ye-6LF/Ye-6M）探测系列历史档案",
        "Soviet Luna 11, 12, and 13 lunar exploration archival composite",
    ),
    "LUNA_13": (
        "File:Luna13 lander vsm.jpg",
        "File:Luna 9 Space Probe.jpg",
        "馆藏实物照",
        "苏联月球 13 号（Luna 13）展开月壤力学机械臂的着陆舱展品",
        "Soviet Luna 13 lander model with deployed soil-mechanics booms",
    ),
    "LUNA_14": (
        "File:Luna 10 Space Probe.jpg",
        None,
        "同型展品照",
        "苏联 Ye-6 环月轨道器系列同型展品（月球 14 号为 Ye-6LS 通信测绘改型）",
        "Soviet Ye-6 lunar orbiter platform model (Luna 14 Ye-6LS series)",
    ),
    "LUNA_15": (
        "File:The Soviet Union 1970 CPA 3951 stamp (Luna 16 in Flight (1970.09.12)).jpg",
        "File:Luna 16 model.jpg",
        "同型档案图",
        "苏联 Ye-8-5 无人采样返回构型档案（月球 15 号与月球 16 号同型）",
        "Soviet Ye-8-5 sample-return architecture (same bus as Luna 15)",
    ),
    "ZOND_3": (
        "File:Zond 3 Space Probe 01.jpg",
        None,
        "馆藏实物照",
        "苏联探测器 3 号（Zond 3 / 3MV-4A）月背飞越深空探测器展品",
        "Soviet Zond 3 (3MV-4A) lunar far-side flyby probe model",
    ),
    "ZOND_4": (
        "File:Zond L1 drawing.svg",
        "File:Zond-5 descent module.jpg",
        "工程构型图",
        "苏联联盟 7K-L1（探测器 4~8 号）绕月飞船总体构型工程图",
        "Soviet Soyuz 7K-L1 (Zond 4-8) circumlunar spacecraft engineering drawing",
    ),
    "ZOND_5": (
        "File:Zond-5 descent module.jpg",
        None,
        "实物回收舱",
        "苏联探测器 5 号（Zond 5）人类首个绕月返回实物下降舱",
        "Soviet Zond 5 recovered circumlunar descent module on display",
    ),
    "ZOND_6": (
        "File:Miniature sheet of the USSR - Zond-6 and Zond-7.jpg",
        "File:Zond-5 descent module.jpg",
        "历史档案图",
        "苏联探测器 6 号与 7 号（Zond 6 / 7）绕月飞越与跳跃再入纪念档案",
        "Soviet commemorative sheet depicting Zond 6 and Zond 7 circumlunar missions",
    ),
    "ZOND_7": (
        "File:Postage stamp of the USSR - a picture of the Earth from Zond-7.jpg",
        "File:Zond-5 descent module.jpg",
        "历史档案图",
        "苏联探测器 7 号（Zond 7）绕月拍摄的彩色地球影像纪念档案",
        "Soviet archival stamp featuring Earth photographed by Zond 7",
    ),
    "ZOND_8": (
        "File:C Zond08 69.jpg",
        "File:Zond-5 descent module.jpg",
        "馆藏档案图",
        "苏联探测器 8 号（Zond 8）联盟 7K-L1 收官绕月任务档案",
        "Soviet Zond 8 Soyuz 7K-L1 circumlunar mission archival image",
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
