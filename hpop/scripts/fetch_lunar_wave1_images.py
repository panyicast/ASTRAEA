"""Download official/public-domain Wikimedia Commons spacecraft archival photos for Lunar Wave 1 (19 missions)."""

from __future__ import annotations

import json
import pathlib
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "webui" / "assets" / "spacecraft"
UA = "ASTRAEA-OrbitAtlas/1.0 (https://github.com/astraea-atlas; educational spacecraft trajectory archive)"

WIKIMEDIA_MAP: dict[str, tuple[str, str, str, str]] = {
    "CHANDRAYAAN_2": (
        "File:GSLV_Mk_III_M1,_Chandrayaan-2_-_Vikram_lander_mounted_on_top_of_orbiter.jpg",
        "官方档案照",
        "印度 ISRO 月船二号轨道器与维克拉姆着陆器组合体总装实拍",
        "ISRO Chandrayaan-2 orbiter and Vikram lander integrated stack",
    ),
    "HGS_1": (
        "File:Asiasat-3.gif",
        "历史档案图",
        "休斯 HS-601HP 平台亚洲 3 号 / HGS-1 (PAS-22) 通信卫星档案图",
        "Hughes HS-601HP AsiaSat 3 / HGS-1 (PAS-22) archival illustration",
    ),
    "EQUULEUS": (
        "File:EQUULEUS Cubesat.jpg",
        "官方档案照",
        "日本 JAXA / 东京大学 EQUULEUS 6U 地月 L2 立方星",
        "JAXA / University of Tokyo EQUULEUS 6U cislunar CubeSat",
    ),
    "OMOTENASHI": (
        "File:Omotenashi-jaxa.jpg",
        "官方档案照",
        "日本 JAXA OMOTENASHI 6U 半硬着陆验证立方星",
        "JAXA OMOTENASHI 6U lunar semi-hard lander CubeSat",
    ),
    "LONGJIANG_1": (
        "File:Longjiang1.png",
        "官方档案图",
        "哈尔滨工业大学龙江一号（DSLWP-A）超长波探月微卫星",
        "HIT Longjiang-1 (DSLWP-A) lunar microsatellite",
    ),
    "LONGJIANG_2": (
        "File:Longjiang-2_Impact_Site_Found!_(LROC1132_-_content_Longjiang2_Figures_after).png",
        "LROC 撞击实拍",
        "NASA LROC 拍摄的龙江二号（DSLWP-B）月背受控撞击坑实拍档案",
        "NASA LROC archival image of Longjiang-2 controlled lunar impact crater",
    ),
    "TIANDU_1": (
        "File:Queqiao_2_relay_satellite_model.png",
        "同箭搭载参考",
        "鹊桥二号中继星及天都一号/二号通导试验星同箭任务展示模型",
        "Queqiao-2 host relay satellite exhibition model (co-launched with Tiandu-1/2)",
    ),
    "TIANDU_2": (
        "File:Queqiao_2_relay_satellite_model.png",
        "同箭搭载参考",
        "鹊桥二号及天都二号通导技术试验伴星同箭任务展示模型",
        "Queqiao-2 host relay satellite exhibition model (co-launched with Tiandu-2)",
    ),
    "LUNA_25": (
        "File:Luna_25_Impact_Site.jpg",
        "LROC 撞击实拍",
        "NASA LROC 拍摄的俄罗斯月球 25 号（Luna 25）庞特库朗 G 撞击坑实拍",
        "NASA LROC archival image of Luna 25 impact crater on Pontecoulant G rim",
    ),
    "BERESHEET": (
        "File:20151014 SPACEIL MODEL.jpg",
        "工程模型照",
        "以色列 SpaceIL 创世纪号（Beresheet）商业月球着陆器展示模型",
        "SpaceIL Beresheet commercial lunar lander model",
    ),
    "HAKUTO_R_M1": (
        "File:Maquette de Hakuto-R IAC 2022.jpg",
        "官方模型照",
        "日本 ispace 白兔-R 1 号（Hakuto-R M1）月球着陆器 IAC 2022 展示模型",
        "ispace Hakuto-R Mission 1 lunar lander model at IAC 2022",
    ),
    "HAKUTO_R_M2": (
        "File:HAKUTO-R Venture Moon Mission 2 Landing Site (LROC1412).png",
        "LROC 档案照",
        "NASA LROC 拍摄的白兔-R 2 号韧性号（Resilience）冷海着陆区实拍",
        "NASA LROC archival view of Hakuto-R Mission 2 Resilience Mare Frigoris site",
    ),
    "BLUE_GHOST_M1": (
        "File:Blue Ghost lunar lander launch (8833063).jpg",
        "官方发射照",
        "Firefly Aerospace 蓝色幽灵 1 号（Blue Ghost M1）猎鹰 9 号发射实拍",
        "Firefly Aerospace Blue Ghost Mission 1 Falcon 9 launch photo",
    ),
    "IM2_ATHENA": (
        "File:IM-2 Athena Seen Obliquely (LROC1408 - content M1495922531_LRmos_warp_str01_str02_3xdecimated_1300p).png",
        "LROC 月面实拍",
        "NASA LROC 斜视拍摄的直觉机器 2 号雅典娜（IM-2 Athena）穆顿山月面着陆点",
        "NASA LROC oblique image of IM-2 Athena lander at Mons Mouton",
    ),
    "ARGOMOON": (
        "File:Artemis I - OSA Secondary Payload ARGO, BioS (KSC-20210714-PH-GEB02 0019).jpg",
        "NASA 总装照",
        "意大利 ASI / Argotec 阿尔戈月号（ArgoMoon）Artemis I 集成安装实拍",
        "ASI / Argotec ArgoMoon CubeSat integration for Artemis I (NASA KSC)",
    ),
    "LUNAR_ICECUBE": (
        "File:Lunar IceCube (1088920373808).jpg",
        "官方档案照",
        "NASA / 莫尔黑德州立大学月球冰块号（Lunar IceCube）6U 立方星",
        "NASA / Morehead State Lunar IceCube 6U CubeSat archival photo",
    ),
    "LUNAH_MAP": (
        "File:LunaH-Map.jpg",
        "官方档案照",
        "NASA / 亚利桑那州立大学 LunaH-Map 月球极区氢绘制 6U 立方星",
        "NASA / ASU LunaH-Map 6U CubeSat archival photo",
    ),
    "LUNIR": (
        "File:SkyFire lunar CubeSat.jpg",
        "官方档案图",
        "洛克希德·马丁 / NASA LunIR（原 SkyFire）月球红外成像 6U 立方星",
        "Lockheed Martin / NASA LunIR (SkyFire) 6U lunar CubeSat",
    ),
    "TEAM_MILES": (
        "File:Team Miles (1069898318977).png",
        "官方档案图",
        "Fluid & Reason / NASA Cube Quest Miles 团队号（Team Miles）6U 立方星",
        "Fluid & Reason Team Miles 6U deep-space CubeSat",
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
            source_url = "https://commons.wikimedia.org/wiki/" + urllib.parse.quote(
                file_title.replace(" ", "_"), safe=":/"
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
            print(f"[OK] {mid} <- {file_title} ({len(cache[file_title]) // 1024} KiB)", flush=True)
        except Exception as exc:
            print(f"[ERR] {mid} ({file_title}): {exc}", flush=True)

    reg_path.write_text(json.dumps(reg, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"\nDownloaded & registered {ok_cnt}/{len(WIKIMEDIA_MAP)} spacecraft images.", flush=True)


if __name__ == "__main__":
    main()
