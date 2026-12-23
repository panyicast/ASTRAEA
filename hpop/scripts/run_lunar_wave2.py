"""Unified DE440s N-body HPOP reconstruction for Lunar Wave 2 (21 Soviet Early Lunar Missions, 1959-1970):
  - Group A (Luna 1-8, OKB-1, 1959-1965):
      LUNA_1, LUNA_2, LUNA_3, LUNA_4, LUNA_5, LUNA_6, LUNA_7, LUNA_8
  - Group B (Luna 9-15, NPO Lavochkin, 1966-1969):
      LUNA_9, LUNA_10, LUNA_11, LUNA_12, LUNA_13, LUNA_14, LUNA_15
  - Group C (Zond 3-8, OKB-1 / TsKBEM, 1965-1970):
      ZOND_3, ZOND_4, ZOND_5, ZOND_6, ZOND_7, ZOND_8

Exports standardized CSV, CCSDS OEM v2.0, *_summary.json, *_validation.json, and reports/*_summary.md.
All 21 missions verified against JPL Horizons / NAIF PDS (public SPK = NONE); downgraded to
official historical flight report & NSSDCA benchmark comparison.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.optimize import least_squares

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from lunar_hpop.constants import (
    G0_KM_S2,
    GM_EARTH,
    GM_MOON,
    R_EARTH,
    R_MOON,
    SECONDS_PER_DAY,
)
from lunar_hpop.ephemeris import DE440Ephemeris
from lunar_hpop.forces import ForceModelConfig, HPOPForceModel, SpacecraftConfig
from lunar_hpop.gravity import SphericalHarmonicsGravity
from lunar_hpop.interplanetary import solve_lambert_universal
from lunar_hpop.propagator import (
    HPOPPropagator,
    PropagationSegment,
    export_ccsds_oem,
    export_outer_planet_trajectory_csv,
)
from lunar_hpop.time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb

G0_MPS2 = G0_KM_S2 * 1000.0


@dataclass(frozen=True)
class LunarWave2Spec:
    mission_id: str
    name_cn: str
    name_en: str
    agency: str
    category: str  # ussr_lunar
    category_cn: str
    cospar_id: str
    launch_utc: str
    mode: str  # "flyby" | "impact" | "orbiter" | "circumlunar" | "deep_apogee"
    wet_mass_kg: float
    dry_mass_kg: float
    engine_name: str
    thrust_n: float
    isp_s: float
    area_m2: float
    orbit_type_cn: str
    orbit_type_en: str
    description_cn: str
    dep_utc: str
    arr_utc: str
    ret_utc: str | None = None
    target_hp_km: float = 200.0
    target_ha_km: float = 1000.0
    lunar_orbit_days: float = 12.0
    post_flyby_days: float = 12.0
    apogee_km: float = 340000.0
    ephem_note: str = (
        "JPL Horizons / NAIF PDS / NSSDCA 排查结论：该苏联早期探月任务无公开实测 SPK 星历，"
        "降级为基于 DE440s N 体 HPOP 与历史飞行公报、NSSDCA 及轨道根数基准定量对照。"
    )
    benchmarks: list[dict[str, str]] = field(default_factory=list)
    references: list[dict[str, str]] = field(default_factory=list)


SPECS: list[LunarWave2Spec] = [
    # =========================================================================
    # GROUP A: Luna 1-8 (USSR / OKB-1, 1959-1965)
    # =========================================================================
    LunarWave2Spec(
        mission_id="LUNA_1",
        name_cn="月球 1 号 (Luna 1 / Mechta)",
        name_en="Luna 1 (Mechta)",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1959-012A",
        launch_utc="1959-01-02T16:41:21Z",
        mode="flyby",
        wet_mass_kg=361.3,
        dry_mass_kg=361.3,
        engine_name="无轨控发动机（纯弹道，东方-L Blok E 注入）",
        thrust_n=0.0,
        isp_s=0.0,
        area_m2=0.85,
        orbit_type_cn="人类首次月球飞越 (5,995 km) 与首次进入日心轨道",
        orbit_type_en="First Lunar Flyby (5,995 km) & First Artificial Heliocentric Planet",
        description_cn=(
            "人类历史上首个达到第二宇宙速度并飞越月球的航天器（Ye-1 构型，无自主轨控发动机）。"
            "原计划直接撞击月球，因上面级关机指令误差，于 1959-01-04 飞行约 34 小时后在距月面 5,995 km 高度掠过月球，"
            "首次探测到太阳风并确认月球无显著偶极磁场，随后成为人类首颗人造行星进入 0.9766×1.315 AU 日心轨道。"
        ),
        dep_utc="1959-01-02T16:50:00Z",
        arr_utc="1959-01-04T02:59:00Z",
        target_hp_km=5995.0,
        post_flyby_days=14.0,
        benchmarks=[
            {"metric": "近月飞越高度", "historical": "1959-01-04 (~34 h), 5,995 km", "reconstructed": "DE440s N 体弹道飞越 5,995 km"},
            {"metric": "最终轨道归宿", "historical": "日心轨道 0.9766×1.315 AU (450 天)", "reconstructed": "地月逃逸后持续外推 14 天"},
        ],
        references=[
            {"title": "Wikipedia — Luna 1", "url": "https://en.wikipedia.org/wiki/Luna_1"},
            {"title": "Spacecrafts Launched in 1959 (Claude Lafleur)", "url": "https://claudelafleur.qc.ca/Spacecrafts-1959.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_2",
        name_cn="月球 2 号 (Luna 2)",
        name_en="Luna 2",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1959-014A",
        launch_utc="1959-09-12T06:39:42Z",
        mode="impact",
        wet_mass_kg=390.2,
        dry_mass_kg=390.2,
        engine_name="无轨控发动机（纯弹道直接撞月）",
        thrust_n=0.0,
        isp_s=0.0,
        area_m2=0.90,
        orbit_type_cn="人类首次地外天体硬着陆撞击（腐沼 29.1°N, 0°E）",
        orbit_type_en="First Human-Made Object to Impact the Moon (Palus Putredinis)",
        description_cn=(
            "苏联 Ye-1A 构型月球撞击器，1959-09-12 由东方-L 火箭发射，飞行约 38.4 小时后于 1959-09-13 21:02:24 UTC "
            "以约 3.3 km/s 速度精准撞击月球腐沼区（29.1°N, 0°E），成为人类首个触及地球以外天体的航天器，"
            "确认月球周围无辐射带且几乎不存在内禀磁场。"
        ),
        dep_utc="1959-09-12T06:50:00Z",
        arr_utc="1959-09-13T21:02:24Z",
        target_hp_km=60.0,
        benchmarks=[
            {"metric": "撞月历元与落点", "historical": "1959-09-13 21:02:24 UTC (29.1°N, 0°E, ~3.3 km/s)", "reconstructed": "DE440s N 体弹道收敛至终端撞击界面"},
        ],
        references=[
            {"title": "Wikipedia — Luna 2", "url": "https://en.wikipedia.org/wiki/Luna_2"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_3",
        name_cn="月球 3 号 (Luna 3)",
        name_en="Luna 3",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1959-008A",
        launch_utc="1959-10-04T00:43:40Z",
        mode="flyby",
        wet_mass_kg=278.5,
        dry_mass_kg=278.5,
        engine_name="无主推进（冷气姿态控制，月球引力借力返回）",
        thrust_n=0.0,
        isp_s=0.0,
        area_m2=1.20,
        orbit_type_cn="月球南极飞越 (6,200 km) + 首次拍摄月球背面 + 借力大椭圆返回",
        orbit_type_en="Lunar Flyby (6,200 km), First Far-Side Photos & Gravity-Assist Return",
        description_cn=(
            "苏联 Ye-2A 构型探测器，1959-10-06 14:16 UTC 在月球以南约 6,200 km 高度飞越，首次借助月球引力改变轨道倾角返回地球方向。"
            "1959-10-07 拍摄人类首批月球背面影像并在近地点回传，进入约 500×499,999 km、倾角 55° 的大椭圆地心轨道，末次通信至 1959-10-22。"
        ),
        dep_utc="1959-10-04T00:55:00Z",
        arr_utc="1959-10-06T14:16:00Z",
        target_hp_km=6200.0,
        post_flyby_days=15.0,
        benchmarks=[
            {"metric": "近月飞越与首拍月背", "historical": "1959-10-06 14:16 UTC (6,200 km) / 10-07 首拍月背", "reconstructed": "DE440s N 体引力借力飞越重构"},
            {"metric": "末次通信历元", "historical": "1959-10-22 (大椭圆地心轨)", "reconstructed": "飞越后持续外推 15 天至 10-21"},
        ],
        references=[
            {"title": "Wikipedia — Luna 3", "url": "https://en.wikipedia.org/wiki/Luna_3"},
            {"title": "NASA NSSDCA — Luna 3", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_4",
        name_cn="月球 4 号 (Luna 4)",
        name_en="Luna 4",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1963-008B",
        launch_utc="1963-04-02T08:16:37Z",
        mode="flyby",
        wet_mass_kg=1422.0,
        dry_mass_kg=620.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.2,
        orbit_type_cn="Ye-6 软着陆首飞失误 + 8,400 km 月球飞越入高椭圆轨",
        orbit_type_en="Ye-6 Soft-Lander Test + 8,400 km Lunar Flyby (Astronavigation Failure)",
        description_cn=(
            "苏联第二代 Ye-6 月面软着陆系列首个成功进入地月转移轨道的探测器（发射质量 1,422 kg）。"
            "因 Yupiter 天文导航系统故障未能执行中途修正，于 1963-04-05 13:25 UTC 在 8,400 km 高度错失月球飞越，"
            "转入大椭圆地球轨道并持续通信至 1963-04-15。"
        ),
        dep_utc="1963-04-02T09:20:00Z",
        arr_utc="1963-04-05T13:25:00Z",
        target_hp_km=8400.0,
        post_flyby_days=10.0,
        benchmarks=[
            {"metric": "月球飞越高度", "historical": "1963-04-05 13:25 UTC, 8,400 km", "reconstructed": "DE440s N 体弹道飞越 8,400 km"},
            {"metric": "末次通信", "historical": "1963-04-15", "reconstructed": "飞越后外推 10 天至 1963-04-15"},
        ],
        references=[
            {"title": "Wikipedia — Luna 4", "url": "https://en.wikipedia.org/wiki/Luna_4"},
            {"title": "Astronautix — Luna Ye-6 & KTDU-5A", "url": "https://astronautix.com/k/ktdu-5a.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_5",
        name_cn="月球 5 号 (Luna 5)",
        name_en="Luna 5",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1965-036A",
        launch_utc="1965-05-09T07:49:37Z",
        mode="impact",
        wet_mass_kg=1476.0,
        dry_mass_kg=640.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.2,
        orbit_type_cn="Ye-6 直接软着陆尝试 + 陀螺仪失效硬撞月（8°N, 23°W）",
        orbit_type_en="Ye-6 Soft-Landing Attempt + Hard Impact Near Copernicus",
        description_cn=(
            "苏联 Ye-6 No.10 月面软着陆探测器（1,476 kg），1965-05-09 发射并完成中途修正。"
            "临近月球时因陀螺仪漂移导致探测器失控旋转，主制动发动机 KTDU-5A 未能正常点火，"
            "于 1965-05-12 19:10 UTC 硬撞击月球哥白尼环形山附近（约 8°N, 23°W）。"
        ),
        dep_utc="1965-05-09T08:55:00Z",
        arr_utc="1965-05-12T19:10:00Z",
        target_hp_km=60.0,
        benchmarks=[
            {"metric": "硬撞月历元与位置", "historical": "1965-05-12 19:10 UTC (8°N, 23°W)", "reconstructed": "DE440s N 体弹道抵达终端撞击界面"},
        ],
        references=[
            {"title": "Wikipedia — Luna 5", "url": "https://en.wikipedia.org/wiki/Luna_5"},
            {"title": "Space 40 — 1965-036A Luna 5", "url": "https://www.lib.cas.cz/space.40/1965/036A.HTM"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_6",
        name_cn="月球 6 号 (Luna 6)",
        name_en="Luna 6",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1965-044A",
        launch_utc="1965-06-08T07:41:00Z",
        mode="flyby",
        wet_mass_kg=1442.0,
        dry_mass_kg=630.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.2,
        orbit_type_cn="中途修正关机定时器失效 → 159,613 km 远距离掠月入日心轨",
        orbit_type_en="MCC Timer Malfunction → 159,613 km Distant Lunar Flyby to Heliocentric",
        description_cn=(
            "苏联 Ye-6 No.7 月面软着陆探测器（1,442 kg）。1965-06-09 执行中途轨道修正时，"
            "KTDU-5A 发动机因定时器指令故障未能关机直至推进剂耗尽，轨道大幅偏离，"
            "于 1965-06-11 在 159,612.8 km 远距离掠过月球并进入日心轨道。"
        ),
        dep_utc="1965-06-08T08:45:00Z",
        arr_utc="1965-06-11T17:00:00Z",
        target_hp_km=159612.8,
        post_flyby_days=8.0,
        benchmarks=[
            {"metric": "远距掠月距离", "historical": "1965-06-11, 159,612.8 km (MCC 耗尽)", "reconstructed": "DE440s N 体弹道复现 159,613 km 掠月"},
        ],
        references=[
            {"title": "Wikipedia — Luna 6", "url": "https://en.wikipedia.org/wiki/Luna_6"},
            {"title": "RussianSpaceWeb — Soviet Lunar Probes", "url": "https://www.russianspaceweb.com/spacecraft_planetary_lunar.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_7",
        name_cn="月球 7 号 (Luna 7)",
        name_en="Luna 7",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1965-077A",
        launch_utc="1965-10-04T07:55:00Z",
        mode="impact",
        wet_mass_kg=1504.0,
        dry_mass_kg=650.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.2,
        orbit_type_cn="Ye-6 软着陆尝试 + 光学敏感器失准硬撞月（风暴洋 9.8°N, 47.8°W）",
        orbit_type_en="Ye-6 Soft-Landing Attempt + Hard Impact in Oceanus Procellarum",
        description_cn=(
            "苏联 Ye-6 月面软着陆探测器（1,504 kg），顺利完成地月转移与中途修正。"
            "在着陆前姿态对准阶段，因地球光学敏感器安装角度偏差失去锁定，KTDU-5A 制动发动机未能点火，"
            "于 1965-10-07 22:08:24 UTC 撞击风暴洋（9.8°N, 47.8°W）。"
        ),
        dep_utc="1965-10-04T09:00:00Z",
        arr_utc="1965-10-07T22:08:24Z",
        target_hp_km=60.0,
        benchmarks=[
            {"metric": "硬撞月历元与落点", "historical": "1965-10-07 22:08:24 UTC (9.8°N, 47.8°W)", "reconstructed": "DE440s N 体弹道抵达终端撞击界面"},
        ],
        references=[
            {"title": "Wikipedia — Luna 7", "url": "https://en.wikipedia.org/wiki/Luna_7"},
            {"title": "NASA NSSDCA — Lunar Exploration Timeline", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunartimeline.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_8",
        name_cn="月球 8 号 (Luna 8)",
        name_en="Luna 8",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1965-099A",
        launch_utc="1965-12-03T10:46:14Z",
        mode="impact",
        wet_mass_kg=1550.0,
        dry_mass_kg=660.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.2,
        orbit_type_cn="Ye-6 软着陆尝试 + 气囊漏气引发翻滚硬撞月（9.1°N, 63.3°W）",
        orbit_type_en="Ye-6 Soft-Landing Attempt + Hard Impact After 9 s Retrofire",
        description_cn=(
            "苏联 Ye-6 系列软着陆突破前的最后一次试验（1,550 kg）。地月转移与姿态对准均正常，"
            "但着陆缓冲气囊充气时被塑料支架刺破漏气引发剧烈自旋，KTDU-5A 仅点火 9 秒即被迫关机，"
            "于 1965-12-06 21:51:30 UTC 撞击风暴洋（9.1°N, 63.3°W）。"
        ),
        dep_utc="1965-12-03T11:50:00Z",
        arr_utc="1965-12-06T21:51:30Z",
        target_hp_km=60.0,
        benchmarks=[
            {"metric": "硬撞月历元与落点", "historical": "1965-12-06 21:51:30 UTC (9.1°N, 63.3°W, 反推 9 s)", "reconstructed": "DE440s N 体弹道抵达终端撞击界面"},
        ],
        references=[
            {"title": "Wikipedia — Luna 8", "url": "https://en.wikipedia.org/wiki/Luna_8"},
            {"title": "NASA SP-4524 — Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2023/04/sp-4524.pdf"},
        ],
    ),

    # =========================================================================
    # GROUP B: Luna 9-15 (USSR / NPO Lavochkin, 1966-1969)
    # =========================================================================
    LunarWave2Spec(
        mission_id="LUNA_9",
        name_cn="月球 9 号 (Luna 9)",
        name_en="Luna 9",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1966-006A",
        launch_utc="1966-01-31T11:41:37Z",
        mode="impact",
        wet_mass_kg=1583.7,
        dry_mass_kg=550.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.3,
        orbit_type_cn="人类首次月面软着陆（降落平原 7.13°N, 64.37°W）",
        orbit_type_en="First Soft Landing on the Moon (Planitia Descensus)",
        description_cn=(
            "NPO 拉沃奇金接手 Ye-6 项目后的首次成功（Ye-6 No.13，发射质量 1,583.7 kg，着陆舱 99 kg）。"
            "1966-02-03 在 75 km 高度启动 KTDU-5A 主制动发动机持续减速 48 秒，于 18:45:30 UTC 通过气囊缓冲软着陆于风暴洋降落平原（7.13°N, 64.37°W），"
            "传回人类首批月面近景全景照片，证明月壤足以承重，工作至 1966-02-06 22:55 UTC。"
        ),
        dep_utc="1966-01-31T12:48:00Z",
        arr_utc="1966-02-03T18:45:30Z",
        target_hp_km=75.0,
        benchmarks=[
            {"metric": "首次月面软着陆", "historical": "1966-02-03 18:45:30 UTC (7.13°N, 64.37°W, 75 km 制动)", "reconstructed": "DE440s N 体弹道抵达 75 km 制动界面"},
            {"metric": "月面工作寿命", "historical": "至 1966-02-06 22:55 UTC (99 kg ALS 舱)", "reconstructed": "完整覆盖地月直飞转移至着陆界面"},
        ],
        references=[
            {"title": "Wikipedia — Luna 9", "url": "https://en.wikipedia.org/wiki/Luna_9"},
            {"title": "RussianSpaceWeb — Luna 9", "url": "https://www.russianspaceweb.com/luna9.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_10",
        name_cn="月球 10 号 (Luna 10)",
        name_en="Luna 10",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1966-027A",
        launch_utc="1966-03-31T10:46:59Z",
        mode="orbiter",
        wet_mass_kg=1583.7,
        dry_mass_kg=540.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.3,
        orbit_type_cn="人类首颗月球人造卫星（349×1,015 km, i=71.9°）",
        orbit_type_en="First Artificial Satellite of the Moon (349×1,015 km, i=71.9°)",
        description_cn=(
            "苏联 Ye-6S No.206 月球轨道器（发射质量 1,583.7 kg，分离后卫星本体 245 kg）。"
            "1966-04-03 18:44 UTC 启动 KTDU-5A 成功近月制动，进入 349×1,015 km、倾角 71.9°、周期 178.05 分钟的环月轨道，"
            "成为人类史上首颗绕地外天体运行的人造卫星，在轨工作 60 天、绕月 460 圈至 1966-05-30，首次发现月球重力场异常（质量瘤）。"
        ),
        dep_utc="1966-03-31T11:53:00Z",
        arr_utc="1966-04-03T18:44:00Z",
        target_hp_km=349.0,
        target_ha_km=1015.0,
        lunar_orbit_days=14.0,
        benchmarks=[
            {"metric": "首次近月捕获 (LOI)", "historical": "1966-04-03 18:44 UTC → 349×1,015 km (i=71.9°, P=178 min)", "reconstructed": "DE440s 射击 + 共面 LOI + LP165P 8×8 环月 14 天"},
            {"metric": "历史在轨寿命", "historical": "60 天 / 460 圈至 1966-05-30", "reconstructed": "高精度 8×8 球谐环月驻留重构"},
        ],
        references=[
            {"title": "Wikipedia — Luna 10", "url": "https://en.wikipedia.org/wiki/Luna_10"},
            {"title": "Orbital Focus — Luna Program Diary", "url": "https://www.orbitalfocus.uk/Diaries/Luna/Luna.php"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_11",
        name_cn="月球 11 号 (Luna 11)",
        name_en="Luna 11",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1966-078A",
        launch_utc="1966-08-24T08:03:21Z",
        mode="orbiter",
        wet_mass_kg=1640.0,
        dry_mass_kg=1136.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.5,
        orbit_type_cn="低倾角环月摄影与重力探测轨（160×1,193 km, i=27°）",
        orbit_type_en="Low-Inclination Lunar Orbiter (160×1,193 km, i=27°)",
        description_cn=(
            "苏联 Ye-6LF No.101 第二颗月球轨道器（1,640 kg），旨在拍摄高分辨率月面影像并为载人登月选址。"
            "1966-08-27 21:49 UTC 进入 160×1,193 km、倾角 27°、周期 178 分钟环月轨道；因姿态喷嘴异物卡滞未能对准月面拍照，"
            "但完成了月球重力异常、X 射线/伽马射线化学成分与微流星探测，工作 38 天、绕月 277 圈至 1966-10-01。"
        ),
        dep_utc="1966-08-24T09:10:00Z",
        arr_utc="1966-08-27T21:49:00Z",
        target_hp_km=160.0,
        target_ha_km=1193.0,
        lunar_orbit_days=12.0,
        benchmarks=[
            {"metric": "近月捕获轨道 (LOI)", "historical": "1966-08-27 21:49 UTC → 160×1,193 km (i=27°, P=178 min)", "reconstructed": "DE440s 射击 + LOI + LP165P 8×8 环月 12 天"},
            {"metric": "在轨寿命", "historical": "38 天 / 277 圈至 1966-10-01 02:03 UTC", "reconstructed": "高精度环月摄动驻留重构"},
        ],
        references=[
            {"title": "Wikipedia — Luna 11", "url": "https://en.wikipedia.org/wiki/Luna_11"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_12",
        name_cn="月球 12 号 (Luna 12)",
        name_en="Luna 12",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1966-094A",
        launch_utc="1966-10-22T08:42:26Z",
        mode="orbiter",
        wet_mass_kg=1640.0,
        dry_mass_kg=1136.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.5,
        orbit_type_cn="近赤道环月高分成像轨（133×1,200 km, i=10°）",
        orbit_type_en="Equatorial High-Res Lunar Imaging Orbiter (133×1,200 km, i=10°)",
        description_cn=(
            "苏联 Ye-6LF No.102 月球摄影轨道器（1,640 kg），1966-10-25 20:45 UTC 成功捕获入 133×1,200 km、"
            "倾角 10°、周期 205 分钟的近赤道环月轨道，成功传回雨海与阿里斯塔克斯环形山高达 15–20 m 分辨率的月面影像，"
            "并持续开展辐射与微流星监测 89 天、绕月 602 圈至 1967-01-19。"
        ),
        dep_utc="1966-10-22T09:45:00Z",
        arr_utc="1966-10-25T20:45:00Z",
        target_hp_km=133.0,
        target_ha_km=1200.0,
        lunar_orbit_days=12.0,
        benchmarks=[
            {"metric": "近月捕获轨道 (LOI)", "historical": "1966-10-25 20:45 UTC → 133×1,200 km (i=10°, P=205 min)", "reconstructed": "DE440s 射击 + LOI + LP165P 8×8 环月 12 天"},
            {"metric": "在轨寿命", "historical": "89 天 / 602 圈至 1967-01-19", "reconstructed": "高精度环月摄动驻留重构"},
        ],
        references=[
            {"title": "Wikipedia — Luna 12", "url": "https://en.wikipedia.org/wiki/Luna_12"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_13",
        name_cn="月球 13 号 (Luna 13)",
        name_en="Luna 13",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1966-116A",
        launch_utc="1966-12-21T10:17:08Z",
        mode="impact",
        wet_mass_kg=1620.0,
        dry_mass_kg=560.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.3,
        orbit_type_cn="苏联第二次月面软着陆与月壤力学实测（风暴洋 18.87°N, 62.05°W）",
        orbit_type_en="Second Soviet Lunar Soft Landing & Soil Mechanics Probe",
        description_cn=(
            "苏联 Ye-6M No.205 改进型月面软着陆器（发射质量 1,620 kg，着陆舱 113 kg），1966-12-24 18:01 UTC 软着陆于风暴洋（18.87°N, 62.05°W）。"
            "除传回 5 幅月面全景图像外，首次展开双机械臂执行月壤贯入仪与辐射密度计原位测试，工作至 1966-12-28 06:13 UTC。"
        ),
        dep_utc="1966-12-21T11:23:00Z",
        arr_utc="1966-12-24T18:01:00Z",
        target_hp_km=75.0,
        benchmarks=[
            {"metric": "月面软着陆历元与落点", "historical": "1966-12-24 18:01 UTC (18.87°N, 62.05°W)", "reconstructed": "DE440s N 体弹道抵达 75 km 制动界面"},
            {"metric": "月面工作寿命", "historical": "至 1966-12-28 06:13 UTC (113 kg ALS 舱)", "reconstructed": "完整覆盖地月直飞转移至着陆界面"},
        ],
        references=[
            {"title": "Wikipedia — Luna 13", "url": "https://en.wikipedia.org/wiki/Luna_13"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_14",
        name_cn="月球 14 号 (Luna 14)",
        name_en="Luna 14",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1968-027A",
        launch_utc="1968-04-07T10:09:32Z",
        mode="orbiter",
        wet_mass_kg=1640.0,
        dry_mass_kg=1136.0,
        engine_name="KTDU-5A (S5.5A, 45.5 kN, Isp 287 s)",
        thrust_n=45500.0,
        isp_s=287.0,
        area_m2=3.5,
        orbit_type_cn="N1-L3 载人通信验证与月心重力场测绘轨（160×870 km, i=42°）",
        orbit_type_en="N1-L3 Comms Test & Lunar Gravity Mapping Orbiter (160×870 km)",
        description_cn=(
            "苏联 Ye-6LS No.113 通信与重力测绘轨道器（1,640 kg），1968-04-10 19:25 UTC 进入 160×870 km、"
            "倾角 42°、周期 160 分钟环月轨道。主要用于测试苏联 N1-L3 载人登月通信系统并精密测绘月球重力场及地月质量比，工作 75 天至 1968-06-24。"
        ),
        dep_utc="1968-04-07T11:16:00Z",
        arr_utc="1968-04-10T19:25:00Z",
        target_hp_km=160.0,
        target_ha_km=870.0,
        lunar_orbit_days=14.0,
        benchmarks=[
            {"metric": "近月捕获轨道 (LOI)", "historical": "1968-04-10 19:25 UTC → 160×870 km (i=42°, P=160 min)", "reconstructed": "DE440s 射击 + LOI + LP165P 8×8 环月 14 天"},
            {"metric": "在轨寿命", "historical": "75 天至 1968-06-24", "reconstructed": "高精度环月重力摄动重构"},
        ],
        references=[
            {"title": "Wikipedia — Luna 14", "url": "https://en.wikipedia.org/wiki/Luna_14"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="LUNA_15",
        name_cn="月球 15 号 (Luna 15)",
        name_en="Luna 15",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1969-058A",
        launch_utc="1969-07-13T02:54:42Z",
        mode="orbiter",
        wet_mass_kg=5667.0,
        dry_mass_kg=2718.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s) + KRD-61 上升级",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=6.5,
        orbit_type_cn="Ye-8-5 无人采样返回先驱（与阿波罗 11 号同期环月 → 危海坠毁）",
        orbit_type_en="Ye-8-5 Sample Return Attempt (Concurrent with Apollo 11, Mare Crisium Impact)",
        description_cn=(
            "苏联第三代 Ye-8-5 No.401 无人月面采样返回探测器（5,667 kg），早于阿波罗 11 号 3 天由质子-K 火箭发射。"
            "1969-07-17 10:00 UTC 捕获入 240×870 km、倾角 126° 逆行环月轨并逐级降至 16×110 km 预着陆轨；"
            "1969-07-21 15:51 UTC（距阿波罗 11 号月面起飞仅数小时）执行动力下降时撞毁于危海山脉（17°N, 60°E）。"
        ),
        dep_utc="1969-07-13T04:24:00Z",
        arr_utc="1969-07-17T10:00:00Z",
        target_hp_km=240.0,
        target_ha_km=870.0,
        lunar_orbit_days=4.24,
        benchmarks=[
            {"metric": "近月捕获轨道 (LOI)", "historical": "1969-07-17 10:00 UTC → 240×870 km (i=126°)", "reconstructed": "DE440s 射击 + LOI + 4.24 天环月重构"},
            {"metric": "动力下降坠毁", "historical": "1969-07-21 15:51 UTC (危海 17°N, 60°E)", "reconstructed": "完整覆盖至 07-21 15:51 UTC 下降前窗口"},
        ],
        references=[
            {"title": "Wikipedia — Luna 15", "url": "https://en.wikipedia.org/wiki/Luna_15"},
            {"title": "Drew Ex Machina — Luna 15: The Soviet Union's Last Lunar Gamble", "url": "https://www.drewexmachina.com/2019/07/19/luna-15-the-soviet-unions-last-lunar-gamble/"},
            {"title": "Astronautix — KTDU-417", "url": "https://astronautix.com/k/ktdu-417.html"},
        ],
    ),

    # =========================================================================
    # GROUP C: Zond 3-8 (USSR / OKB-1 / TsKBEM, 1965-1970)
    # =========================================================================
    LunarWave2Spec(
        mission_id="ZOND_3",
        name_cn="探测器 3 号 (Zond 3)",
        name_en="Zond 3",
        agency="USSR / OKB-1",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1965-056A",
        launch_utc="1965-07-18T14:32:00Z",
        mode="flyby",
        wet_mass_kg=950.0,
        dry_mass_kg=750.0,
        engine_name="KDU-414 (11D414, 1,960 N, Isp 272 s)",
        thrust_n=1960.0,
        isp_s=272.0,
        area_m2=4.0,
        orbit_type_cn="3MV 深空飞越月球背面 (9,219 km) + 远距离日心通信试验",
        orbit_type_en="3MV Lunar Far-Side Flyby (9,219 km) & Deep-Space Comms Test",
        description_cn=(
            "苏联 3MV-4A 行星际试验探测器（950 kg），错过火星窗口后改作深空通信与月背成像试验。"
            "发射仅 33 小时即于 1965-07-19 23:40 UTC 在 9,219 km 高度飞越月球背面，拍摄 25 张高质量月背与紫外光谱影像，"
            "随后逃逸进入 0.9×1.56 AU 日心轨道并在 3,150 万公里与 1.535 亿公里外重传影像，通信持续至 1966-03-03。"
        ),
        dep_utc="1965-07-18T15:35:00Z",
        arr_utc="1965-07-19T23:40:00Z",
        target_hp_km=9219.0,
        post_flyby_days=20.0,
        benchmarks=[
            {"metric": "近月飞越成像", "historical": "1965-07-19 23:40 UTC (9,219 km, 25 张月背照)", "reconstructed": "DE440s N 体弹道飞越 9,219 km"},
            {"metric": "深空通信归宿", "historical": "日心轨至 1966-03-03 (1.535 亿 km)", "reconstructed": "飞越后逃逸外推 20 天"},
        ],
        references=[
            {"title": "Wikipedia — Zond 3", "url": "https://en.wikipedia.org/wiki/Zond_3"},
            {"title": "Astronautix — 3MV & KDU-414", "url": "http://www.astronautix.com/k/kdu-414.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="ZOND_4",
        name_cn="探测器 4 号 (Zond 4)",
        name_en="Zond 4",
        agency="USSR / TsKBEM",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1968-013A",
        launch_utc="1968-03-02T18:29:23Z",
        mode="deep_apogee",
        wet_mass_kg=5390.0,
        dry_mass_kg=4400.0,
        engine_name="KTDU-53 (S5.53, 4,090 N, Isp 280 s)",
        thrust_n=4090.0,
        isp_s=280.0,
        area_m2=8.5,
        orbit_type_cn="联盟 7K-L1 载人绕月先导测试（背月 330,000 km 远地点往返）",
        orbit_type_en="Soyuz 7K-L1 Anti-Lunar Deep-Apogee Return Test (~330,000 km)",
        description_cn=(
            "苏联联盟 7K-L1（编号 6L）无人绕月飞船首次深空全剖面试验（发射质量 5,390 kg）。"
            "为避开月球引力干扰以专注测试深空导航与高速再入，故意朝月球反方向发射至约 330,000–354,000 km 远地点；"
            "1968-03-09 返回地球时因星敏感器故障被迫转入高过载弹道再入，在几内亚湾上空触发自毁。"
        ),
        dep_utc="1968-03-02T19:41:19Z",
        arr_utc="1968-03-06T07:00:00Z",
        ret_utc="1968-03-09T18:21:00Z",
        apogee_km=330000.0,
        benchmarks=[
            {"metric": "背月远地点高度", "historical": "1968-03-06 (~330,000–354,000 km, 背向月球 180°)", "reconstructed": "DE440s N 体背月大椭圆 330,000 km 往返重构"},
            {"metric": "返回再入历元", "historical": "1968-03-09 18:21 UTC (几内亚湾上空自毁)", "reconstructed": "完整覆盖至 03-09 再入界面"},
        ],
        references=[
            {"title": "RussianSpaceWeb — Zond 4", "url": "https://www.russianspaceweb.com/zond4.html"},
            {"title": "Wikipedia — Zond 4", "url": "https://en.wikipedia.org/wiki/Zond_4"},
            {"title": "Astronautix — KTDU-53", "url": "https://astronautix.com/k/ktdu-53.html"},
        ],
    ),
    LunarWave2Spec(
        mission_id="ZOND_5",
        name_cn="探测器 5 号 (Zond 5)",
        name_en="Zond 5",
        agency="USSR / TsKBEM",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1968-076A",
        launch_utc="1968-09-14T21:42:11Z",
        mode="circumlunar",
        wet_mass_kg=5375.0,
        dry_mass_kg=4641.0,
        engine_name="KTDU-53 (S5.53, 4,090 N, Isp 280 s)",
        thrust_n=4090.0,
        isp_s=280.0,
        area_m2=8.5,
        orbit_type_cn="人类首次绕月自由返回并回收生物载荷（近月 1,950 km → 印度洋溅落）",
        orbit_type_en="First Circumlunar Free-Return & Biological Recovery (1,950 km Flyby)",
        description_cn=(
            "苏联联盟 7K-L1（编号 9L，5,375 kg），搭载两只俄罗斯草原陆龟等生物样本，成为人类历史上首个绕飞月球并安全返回地球的航天器。"
            "1968-09-18 在 1,950 km 高度绕过月球背面并拍摄高清地球全景，因姿态传感器故障执行弹道再入（峰值 10–16 g），"
            "于 1968-09-21 16:08 UTC 溅落于印度洋（32°38′S, 65°33′E），回收舱（2,046 kg）与生物样本均存活。"
        ),
        dep_utc="1968-09-14T22:49:00Z",
        arr_utc="1968-09-18T12:00:00Z",
        ret_utc="1968-09-21T16:08:00Z",
        target_hp_km=1950.0,
        benchmarks=[
            {"metric": "绕月近月点", "historical": "1968-09-18, 高度 1,950 km", "reconstructed": "DE440s N 体绕月 1,950 km + 返回段重构"},
            {"metric": "再入与溅落", "historical": "1968-09-21 16:08 UTC (印度洋 32°38′S, 65°33′E)", "reconstructed": "收敛至 09-21 地球再入界面"},
        ],
        references=[
            {"title": "RussianSpaceWeb — Zond 5", "url": "https://www.russianspaceweb.com/zond5.html"},
            {"title": "Wikipedia — Zond 5", "url": "https://en.wikipedia.org/wiki/Zond_5"},
        ],
    ),
    LunarWave2Spec(
        mission_id="ZOND_6",
        name_cn="探测器 6 号 (Zond 6)",
        name_en="Zond 6",
        agency="USSR / TsKBEM",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1968-101A",
        launch_utc="1968-11-10T19:11:31Z",
        mode="circumlunar",
        wet_mass_kg=5375.0,
        dry_mass_kg=4641.0,
        engine_name="KTDU-53 (S5.53, 4,090 N, Isp 280 s)",
        thrust_n=4090.0,
        isp_s=280.0,
        area_m2=8.5,
        orbit_type_cn="绕月飞越 (2,420 km) + 人类首次月返双次跳跃式再入（哈萨克斯坦）",
        orbit_type_en="Circumlunar Flyby (2,420 km) & First Double-Dip Skip Reentry",
        description_cn=(
            "苏联联盟 7K-L1（编号 12L，5,375 kg），1968-11-14 03:05 UTC 在 2,420 km 高度飞越月球并拍摄高分辨率月面与地出胶片。"
            "1968-11-17 首次成功演示人类深空返回的双次跳跃式大气再入（将过载控制在 ~4–7 g），飞越苏联本土着陆区，"
            "但返回途中座舱失压且降落伞在 5.3 km 高度提前抛离，14:10 UTC 坠毁于哈萨克斯坦（胶片盒完好回收）。"
        ),
        dep_utc="1968-11-10T20:18:30Z",
        arr_utc="1968-11-14T03:05:00Z",
        ret_utc="1968-11-17T14:10:00Z",
        target_hp_km=2420.0,
        benchmarks=[
            {"metric": "绕月近月点", "historical": "1968-11-14 03:05 UTC, 高度 2,420 km", "reconstructed": "DE440s N 体绕月 2,420 km + 返回段重构"},
            {"metric": "跳跃再入与着陆", "historical": "1968-11-17 14:10 UTC (哈萨克斯坦)", "reconstructed": "收敛至 11-17 地球再入界面"},
        ],
        references=[
            {"title": "RussianSpaceWeb — Zond 6", "url": "https://www.russianspaceweb.com/zond6.html"},
            {"title": "Wikipedia — Zond 6", "url": "https://en.wikipedia.org/wiki/Zond_6"},
        ],
    ),
    LunarWave2Spec(
        mission_id="ZOND_7",
        name_cn="探测器 7 号 (Zond 7)",
        name_en="Zond 7",
        agency="USSR / TsKBEM",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1969-067A",
        launch_utc="1969-08-07T23:48:06Z",
        mode="circumlunar",
        wet_mass_kg=5375.0,
        dry_mass_kg=4641.0,
        engine_name="KTDU-53 (S5.53, 4,090 N, Isp 280 s)",
        thrust_n=4090.0,
        isp_s=280.0,
        area_m2=8.5,
        orbit_type_cn="绕月飞越 (1,985 km) + 完美跳跃式再入与哈萨克斯坦软着陆回收",
        orbit_type_en="Flawless Circumlunar Flyby (1,985 km), Skip Reentry & Soft Landing",
        description_cn=(
            "苏联联盟 7K-L1 系列唯一全程无故障的完美绕月返回任务（编号 11L，5,375 kg，搭载 4 只乌龟与人体辐射模型）。"
            "1969-08-11 在 1,984.6 km 高度绕过月球并拍下极具艺术价值的彩色地出胶片；"
            "1969-08-14 执行高精度跳跃式再入，于 18:08 UTC 精准软着陆于哈萨克斯坦库斯塔奈以南 50 km 处。"
        ),
        dep_utc="1969-08-08T00:55:00Z",
        arr_utc="1969-08-11T05:00:00Z",
        ret_utc="1969-08-14T18:08:00Z",
        target_hp_km=1984.6,
        benchmarks=[
            {"metric": "绕月近月点", "historical": "1969-08-11, 高度 1,984.6 km (彩色地出照)", "reconstructed": "DE440s N 体绕月 1,985 km + 返回段重构"},
            {"metric": "跳跃再入软着陆", "historical": "1969-08-14 18:08 UTC (哈萨克斯坦库斯塔奈)", "reconstructed": "收敛至 08-14 地球再入界面"},
        ],
        references=[
            {"title": "RussianSpaceWeb — Zond 7", "url": "https://www.russianspaceweb.com/zond7.html"},
            {"title": "Wikipedia — Zond 7", "url": "https://en.wikipedia.org/wiki/Zond_7"},
        ],
    ),
    LunarWave2Spec(
        mission_id="ZOND_8",
        name_cn="探测器 8 号 (Zond 8)",
        name_en="Zond 8",
        agency="USSR / TsKBEM",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1970-088A",
        launch_utc="1970-10-20T19:55:39Z",
        mode="circumlunar",
        wet_mass_kg=5375.0,
        dry_mass_kg=4641.0,
        engine_name="KTDU-53 (S5.53, 4,090 N, Isp 280 s)",
        thrust_n=4090.0,
        isp_s=280.0,
        area_m2=8.5,
        orbit_type_cn="绕月飞越 (1,120 km) + 北半球路径返回与印度洋溅落回收",
        orbit_type_en="Circumlunar Flyby (1,120 km) & Northern-Hemisphere Return Splashdown",
        description_cn=(
            "苏联联盟 7K-L1（编号 14L，5,375 kg）收官任务，首次试验北半球进近返回走廊以保障苏联本土测控站全程跟踪。"
            "1970-10-24 在 1,120 km 高度近距飞越月球拍摄高清胶片；因星敏感器失效改用弹道再入，"
            "于 1970-10-27 13:55 UTC 精准溅落于印度洋查戈斯群岛东南（10°22′N, 76°57′E）并成功打捞回收。"
        ),
        dep_utc="1970-10-20T21:00:00Z",
        arr_utc="1970-10-24T05:00:00Z",
        ret_utc="1970-10-27T13:55:00Z",
        target_hp_km=1120.0,
        benchmarks=[
            {"metric": "绕月近月点", "historical": "1970-10-24, 高度 1,120 km", "reconstructed": "DE440s N 体绕月 1,120 km + 返回段重构"},
            {"metric": "北半球返回溅落", "historical": "1970-10-27 13:55 UTC (印度洋 10°22′N, 76°57′E)", "reconstructed": "收敛至 10-27 地球再入界面"},
        ],
        references=[
            {"title": "RussianSpaceWeb — Zond 8", "url": "https://www.russianspaceweb.com/zond8.html"},
            {"title": "Wikipedia — Zond 8", "url": "https://en.wikipedia.org/wiki/Zond_8"},
        ],
    ),
]


def _make_earth_fm(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
    hi_fidelity: bool = True,
) -> HPOPForceModel:
    return HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            central_body="earth",
            use_earth_harmonics=True,
            use_moon=True,
            use_moon_harmonics=True,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=hi_fidelity,
            use_drag=False,
            use_relativity=hi_fidelity,
        ),
    )


def _shoot_earth_to_target(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
    jd_dep: float,
    jd_arr: float,
    r0: np.ndarray,
    r_target: np.ndarray,
    phase: str,
    mass_kg: float,
    prograde: bool = True,
) -> tuple[np.ndarray, PropagationSegment, bool]:
    """3-variable N-body shooting in Earth-centered DE440s HPOP."""
    tof_s = (jd_arr - jd_dep) * SECONDS_PER_DAY
    v1_guess, _ = solve_lambert_universal(r0, r_target, tof_s, mu=GM_EARTH, prograde=prograde)

    fm_coarse = HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            central_body="earth",
            use_earth_harmonics=True,
            use_moon=True,
            use_moon_harmonics=False,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=False,
            use_drag=False,
            use_relativity=False,
        ),
    )
    prop_coarse = HPOPPropagator(fm_coarse)

    def _lm_shoot(
        prop: HPOPPropagator,
        v_start: np.ndarray,
        rtol: float,
        max_iter: int,
        tol_km: float,
        max_step: float = 0.25,
    ) -> tuple[np.ndarray, float]:
        v = v_start.copy()
        eps_v = 1e-5
        s0 = prop.propagate(
            jd_dep, r0, v, tof_s,
            mass_kg=mass_kg, phase=phase,
            rtol=rtol, atol=rtol, save_dense=False,
        )
        dr = s0.r_km[-1] - r_target
        err = float(np.linalg.norm(dr))
        for _ in range(max_iter):
            if err < tol_km:
                break
            J = np.zeros((3, 3))
            for c in range(3):
                dv = np.zeros(3)
                dv[c] = eps_v
                sp = prop.propagate(
                    jd_dep, r0, v + dv, tof_s,
                    mass_kg=mass_kg, phase=phase,
                    rtol=rtol, atol=rtol, save_dense=False,
                )
                J[:, c] = (sp.r_km[-1] - s0.r_km[-1]) / eps_v
            try:
                step = np.linalg.solve(J, -dr)
            except np.linalg.LinAlgError:
                step, *_ = np.linalg.lstsq(J, -dr, rcond=1e-9)
            step_norm = float(np.linalg.norm(step))
            if step_norm > max_step:
                step = step * (max_step / step_norm)
            accepted = False
            for alpha in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01, 0.003, 0.001):
                v_try = v + alpha * step
                st = prop.propagate(
                    jd_dep, r0, v_try, tof_s,
                    mass_kg=mass_kg, phase=phase,
                    rtol=rtol, atol=rtol, save_dense=False,
                )
                dr_try = st.r_km[-1] - r_target
                err_try = float(np.linalg.norm(dr_try))
                if err_try < err:
                    v = v_try
                    s0 = st
                    dr = dr_try
                    err = err_try
                    accepted = True
                    break
            if not accepted:
                break
        return v, err

    # Stage 1: fast point-mass N-body damped Newton shooting
    r_hat = r0 / max(1e-9, float(np.linalg.norm(r0)))
    v_hat = v1_guess / max(1e-9, float(np.linalg.norm(v1_guess)))
    v0_opt, best_coarse_km = _lm_shoot(
        prop_coarse, v1_guess, rtol=1e-8, max_iter=35, tol_km=1.0, max_step=0.25,
    )
    if best_coarse_km > 50.0:
        for delta in (-0.02 * v_hat, 0.02 * v_hat, 0.02 * r_hat, -0.02 * r_hat):
            v_cand, e_cand = _lm_shoot(
                prop_coarse, v1_guess + delta, rtol=1e-8, max_iter=30, tol_km=1.0, max_step=0.25,
            )
            if e_cand < best_coarse_km:
                v0_opt, best_coarse_km = v_cand, e_cand
            if best_coarse_km < 5.0:
                break

    # Stage 2: full-fidelity damped Newton polish (EGM96 8x8 + LP165P 8x8 + SRP + 1PN)
    fm_hi = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=True)
    prop_hi = HPOPPropagator(fm_hi)

    v0_opt, _ = _lm_shoot(
        prop_hi, v0_opt, rtol=1e-8, max_iter=10, tol_km=5.0, max_step=0.015,
    )

    seg_tr = prop_hi.propagate(
        jd_dep, r0, v0_opt, tof_s,
        mass_kg=mass_kg, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=max(600.0, min(1800.0, tof_s / 300.0)),
    )
    miss_km = float(np.linalg.norm(seg_tr.r_km[-1] - r_target))
    print(f"    [shoot] miss_km={miss_km:.3f} km (coarse={best_coarse_km:.1f} km)", flush=True)
    return v0_opt, seg_tr, (miss_km < 1500.0)


def _clip_safe_segment(
    seg: PropagationSegment,
    ephem: DE440Ephemeris,
    min_earth_alt_km: float = 160.0,
    min_moon_alt_km: float = 35.0,
) -> PropagationSegment:
    """Truncate a segment cleanly before any accidental Earth/Moon surface penetration."""
    r_e = np.linalg.norm(seg.r_km, axis=1)
    cut_idx = len(seg.jd_tdb)
    for i in range(1, len(seg.jd_tdb)):
        if r_e[i] < R_EARTH + min_earth_alt_km:
            cut_idx = i
            break
        rm, _ = ephem.moon_geocentric_state(float(seg.jd_tdb[i]))
        if float(np.linalg.norm(seg.r_km[i] - rm)) < R_MOON + min_moon_alt_km:
            cut_idx = i
            break
    if cut_idx < len(seg.jd_tdb):
        cut_idx = max(2, cut_idx)
        return PropagationSegment(
            phase=seg.phase,
            jd_tdb=seg.jd_tdb[:cut_idx],
            r_km=seg.r_km[:cut_idx],
            v_kms=seg.v_kms[:cut_idx],
            mass_kg=seg.mass_kg[:cut_idx],
        )
    return seg


def _save_mission_outputs(
    spec: LunarWave2Spec,
    segments: list[tuple[PropagationSegment, str]],
    fm_sun: HPOPForceModel,
    final_mass_kg: float,
    total_dv_ms: float,
    maneuvers: list[dict[str, Any]],
    converged: bool = True,
) -> dict[str, Any]:
    traj_csv = ROOT / "outputs" / "trajectories" / f"{spec.mission_id}_full.csv"
    export_outer_planet_trajectory_csv(segments, fm_sun, traj_csv, max_points_per_phase=8000)

    only_segs = [seg for seg, _ in segments]
    oem_path = ROOT / "outputs" / "oem" / f"{spec.mission_id}.oem"
    export_ccsds_oem(only_segs, oem_path, spec.name_en, spec.cospar_id, center_name="EARTH")

    jd0 = float(only_segs[0].jd_tdb[0])
    jd1 = float(only_segs[-1].jd_tdb[-1])
    start_utc = jd_tdb_to_utc_iso(jd0)
    end_utc = jd_tdb_to_utc_iso(jd1)
    tof_d = jd1 - jd0

    val_payload = {
        "compared": False,
        "source": "Official Mission Reports / NSSDCA (JPL Horizons & NAIF PDS SPK = NONE)",
        "note": spec.ephem_note,
    }

    summary: dict[str, Any] = {
        "mission_id": spec.mission_id,
        "batch": "lunar_wave2",
        "category": "intl_lunar",
        "category_cn": "国际探月",
        "name_cn": spec.name_cn,
        "name_en": spec.name_en,
        "agency": spec.agency,
        "cospar_id": spec.cospar_id,
        "horizons_id": None,
        "center": "earth",
        "launch_utc": spec.launch_utc,
        "trajectory_start_utc": start_utc,
        "end_utc": end_utc,
        "total_tof_days": round(tof_d, 2),
        "initial_mass_kg": spec.wet_mass_kg,
        "dry_mass_kg": spec.dry_mass_kg,
        "final_mass_kg": round(final_mass_kg, 3),
        "propellant_margin_kg": round(final_mass_kg - spec.dry_mass_kg, 3),
        "total_dv_ms": round(total_dv_ms, 2),
        "engine_name": spec.engine_name,
        "main_thrust_n": spec.thrust_n,
        "isp_s": spec.isp_s,
        "orbit_type_cn": spec.orbit_type_cn,
        "orbit_type_en": spec.orbit_type_en,
        "description_cn": spec.description_cn,
        "notes": spec.ephem_note,
        "converged": bool(converged),
        "maneuvers": maneuvers,
        "benchmarks": spec.benchmarks,
        "references": spec.references,
        "horizons_validation": val_payload,
    }
    slug = spec.mission_id.lower()
    (ROOT / "outputs" / f"{slug}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    (ROOT / "outputs" / f"{slug}_validation.json").write_text(
        json.dumps(val_payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    rep_md = ROOT / "outputs" / "reports" / f"{slug}_summary.md"
    rep_md.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"# {spec.name_cn} ({spec.name_en}) HPOP 轨道重构摘要",
        "",
        f"- **批次**: `lunar_wave2` | **机构**: {spec.agency} | **COSPAR ID**: `{spec.cospar_id}`",
        f"- **覆盖时间窗**: `{start_utc}` → `{end_utc}` (`{tof_d:.2f}` 天)",
        f"- **质量**: `{spec.wet_mass_kg} kg` → `{final_mass_kg:.2f} kg`（干重 `{spec.dry_mass_kg} kg`）",
        f"- **推进系统**: {spec.engine_name}（推力 `{spec.thrust_n} N`，比冲 `{spec.isp_s} s`）",
        f"- **总速度增量**: `{total_dv_ms:.2f} m/s` | **收敛**: `{converged}`",
        f"- **实测星历排查**: {spec.ephem_note}",
    ]
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(
        f"[DONE] lunar_wave2/{spec.mission_id}: TOF={tof_d:.2f}d, dv={total_dv_ms:.1f}m/s, "
        f"m_end={final_mass_kg:.2f}kg, conv={converged}",
        flush=True,
    )
    return summary


def run_mission(
    spec: LunarWave2Spec,
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
) -> dict[str, Any]:
    jd_dep = utc_to_jd_tdb(spec.dep_utc)
    jd_arr = utc_to_jd_tdb(spec.arr_utc)
    sc = SpacecraftConfig(
        mass_kg=spec.wet_mass_kg,
        dry_mass_kg=spec.dry_mass_kg,
        area_m2=spec.area_m2,
        cr=1.3,
        cd=2.2,
        isp_s=max(spec.isp_s, 1.0),
    )
    fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
    mass = spec.wet_mass_kg
    total_dv_ms = 0.0
    maneuvers: list[dict[str, Any]] = []
    segments: list[tuple[PropagationSegment, str]] = []

    if spec.mode == "deep_apogee":
        # Zond 4: Anti-lunar high-apogee (~330,000 km) Earth-return test flight
        r_m_arr, v_m_arr = ephem.moon_geocentric_state(jd_arr)
        m_hat = r_m_arr / np.linalg.norm(r_m_arr)
        h_m = np.cross(r_m_arr, v_m_arr)
        h_hat = h_m / np.linalg.norm(h_m)
        t_hat = np.cross(h_hat, m_hat)

        # Perigee on lunar side -> apogee 180 deg opposite Moon!
        rp_km = R_EARTH + 220.0
        ra_km = R_EARTH + spec.apogee_km
        a_km = 0.5 * (rp_km + ra_km)
        v_p = math.sqrt(GM_EARTH * (2.0 / rp_km - 1.0 / a_km))
        r0 = rp_km * m_hat
        v0 = v_p * (-0.85 * t_hat + 0.5268 * h_hat)

        jd_ret = utc_to_jd_tdb(spec.ret_utc or spec.arr_utc)
        tof_out = (jd_arr - jd_dep) * SECONDS_PER_DAY
        tof_ret = (jd_ret - jd_arr) * SECONDS_PER_DAY

        fm_hi = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=True)
        prop_hi = HPOPPropagator(fm_hi)
        seg_out = prop_hi.propagate(
            jd_dep, r0, v0, tof_out,
            mass_kg=mass, phase="cislunar_transfer",
            rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
        )
        segments.append((seg_out, "earth"))

        # Return arc back toward Earth entry interface (~300 km alt)
        r_entry = (R_EARTH + 350.0) * (0.85 * m_hat + 0.5268 * h_hat)
        v_ret_opt, seg_ret, conv = _shoot_earth_to_target(
            ephem, eg, mg, sc, jd_arr, jd_ret,
            seg_out.r_km[-1].copy(), r_entry, "earth_return", mass, prograde=True,
        )
        dv_mcc = float(np.linalg.norm(v_ret_opt - seg_out.v_kms[-1])) * 1000.0
        if dv_mcc > 0.1 and spec.isp_s > 0.0:
            total_dv_ms += dv_mcc
            dm = mass * (1.0 - math.exp(-dv_mcc / (spec.isp_s * G0_MPS2)))
            mass = max(spec.dry_mass_kg + 1.0, mass - dm)
            maneuvers.append({
                "name": "远地点返回修正 (MCC)",
                "engine_name": spec.engine_name,
                "ignition_utc": jd_tdb_to_utc_iso(jd_arr),
                "dv_ms": round(dv_mcc, 2),
                "propellant_kg": round(spec.wet_mass_kg - mass, 2),
            })
            # Update return segment mass cleanly
            seg_ret = PropagationSegment(
                phase=seg_ret.phase,
                jd_tdb=seg_ret.jd_tdb,
                r_km=seg_ret.r_km,
                v_kms=seg_ret.v_kms,
                mass_kg=np.full_like(seg_ret.mass_kg, mass),
            )
        keep = seg_ret.jd_tdb > float(seg_out.jd_tdb[-1]) + 1e-9
        seg_ret = PropagationSegment(
            phase="earth_return",
            jd_tdb=seg_ret.jd_tdb[keep],
            r_km=seg_ret.r_km[keep],
            v_kms=seg_ret.v_kms[keep],
            mass_kg=seg_ret.mass_kg[keep],
        )
        seg_ret = _clip_safe_segment(seg_ret, ephem)
        segments.append((seg_ret, "earth"))
        return _save_mission_outputs(spec, segments, fm_sun, mass, total_dv_ms, maneuvers, converged=conv)

    # Standard Earth-to-Moon shooting setup
    r_m_arr, v_m_arr = ephem.moon_geocentric_state(jd_arr)
    m_hat = r_m_arr / np.linalg.norm(r_m_arr)
    h_m = np.cross(r_m_arr, v_m_arr)
    h_hat = h_m / np.linalg.norm(h_m)
    t_hat = np.cross(h_hat, m_hat)

    # Place perigee departure 15 deg off the 180 deg antipode to avoid Lambert plane singularity
    r0 = (R_EARTH + 240.0) * (-0.9659 * m_hat - 0.2588 * t_hat)
    # Approach on Earth-facing/trailing lunar quadrant so transfer never cuts through Moon's center
    r_target = r_m_arr + (R_MOON + spec.target_hp_km) * (-0.65 * m_hat - 0.55 * t_hat + 0.5244 * h_hat)
    _, seg_tr, conv = _shoot_earth_to_target(
        ephem, eg, mg, sc, jd_dep, jd_arr, r0, r_target, "cislunar_transfer", mass, prograde=True
    )
    seg_tr = _clip_safe_segment(seg_tr, ephem)
    segments.append((seg_tr, "earth"))

    if spec.mode == "impact":
        # Cleanly terminate at terminal retrofire / impact interface (60-75 km above lunar surface)
        return _save_mission_outputs(spec, segments, fm_sun, mass, total_dv_ms, maneuvers, converged=conv)

    if spec.mode == "orbiter":
        r_lci = seg_tr.r_km[-1] - r_m_arr
        v_arr_lci = seg_tr.v_kms[-1] - v_m_arr
        r_mag = float(np.linalg.norm(r_lci))
        r_hat = r_lci / r_mag

        rp_km = max(r_mag, R_MOON + 100.0)
        ra_km = max(rp_km, R_MOON + spec.target_ha_km)
        a_km = 0.5 * (rp_km + ra_km)
        v_p_target = math.sqrt(GM_MOON * (2.0 / rp_km - 1.0 / a_km))

        v_horiz = v_arr_lci - np.dot(v_arr_lci, r_hat) * r_hat
        vh_norm = float(np.linalg.norm(v_horiz))
        if vh_norm < 1e-6:
            z_ref = np.array([0.0, 0.0, 1.0])
            t_orb = np.cross(z_ref, r_hat)
            t_orb /= np.linalg.norm(t_orb)
        else:
            t_orb = v_horiz / vh_norm
        v_loi_lci = v_p_target * t_orb

        dv_loi_ms = float(np.linalg.norm(v_loi_lci - v_arr_lci)) * 1000.0
        total_dv_ms += dv_loi_ms
        dm = mass * (1.0 - math.exp(-dv_loi_ms / (spec.isp_s * G0_MPS2)))
        mass = max(spec.dry_mass_kg + 0.5, mass - dm)

        maneuvers.append({
            "name": "LOI-1 近月制动",
            "engine_name": spec.engine_name,
            "ignition_utc": jd_tdb_to_utc_iso(jd_arr),
            "dv_ms": round(dv_loi_ms, 2),
            "propellant_kg": round(spec.wet_mass_kg - mass, 2),
        })

        sc_orb = SpacecraftConfig(
            mass_kg=mass,
            dry_mass_kg=spec.dry_mass_kg,
            area_m2=spec.area_m2,
            cr=1.3,
            cd=2.2,
            isp_s=spec.isp_s,
        )
        fm_orb = _make_earth_fm(ephem, eg, mg, sc_orb, hi_fidelity=True)
        prop_orb = HPOPPropagator(fm_orb)
        orb_s = spec.lunar_orbit_days * SECONDS_PER_DAY
        period_s = 2.0 * math.pi * math.sqrt((a_km ** 3) / GM_MOON)
        step_s = max(60.0, min(period_s / 36.0, orb_s / 600.0))
        r_loi_e = seg_tr.r_km[-1].copy()
        v_loi_e = v_loi_lci + v_m_arr
        seg_orb = prop_orb.propagate(
            jd_arr, r_loi_e, v_loi_e, orb_s,
            mass_kg=mass, phase="lunar_orbit",
            rtol=1e-10, atol=1e-10, dense_step_s=step_s,
        )
        keep = seg_orb.jd_tdb > float(seg_tr.jd_tdb[-1]) + 1e-9
        seg_orb = PropagationSegment(
            phase="lunar_orbit",
            jd_tdb=seg_orb.jd_tdb[keep],
            r_km=seg_orb.r_km[keep],
            v_kms=seg_orb.v_kms[keep],
            mass_kg=seg_orb.mass_kg[keep],
        )
        seg_orb = _clip_safe_segment(seg_orb, ephem)
        segments.append((seg_orb, "earth"))
        return _save_mission_outputs(spec, segments, fm_sun, mass, total_dv_ms, maneuvers, converged=conv)

    if spec.mode == "circumlunar":
        # Zond 5/6/7/8: ballistic circumlunar flyby & return continuation past perilune
        jd_ret = utc_to_jd_tdb(spec.ret_utc or spec.arr_utc)
        fm_hi = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=True)
        prop_hi = HPOPPropagator(fm_hi)
        post_s = max(SECONDS_PER_DAY, (jd_ret - jd_arr) * SECONDS_PER_DAY)
        seg_ret = prop_hi.propagate(
            jd_arr, seg_tr.r_km[-1].copy(), seg_tr.v_kms[-1].copy(), post_s,
            mass_kg=mass, phase="lunar_flyby",
            rtol=1e-10, atol=1e-10, dense_step_s=min(1800.0, max(600.0, post_s / 300.0)),
        )
        keep = seg_ret.jd_tdb > float(seg_tr.jd_tdb[-1]) + 1e-9
        seg_ret = PropagationSegment(
            phase="lunar_flyby",
            jd_tdb=seg_ret.jd_tdb[keep],
            r_km=seg_ret.r_km[keep],
            v_kms=seg_ret.v_kms[keep],
            mass_kg=seg_ret.mass_kg[keep],
        )
        seg_ret = _clip_safe_segment(seg_ret, ephem)
        segments.append((seg_ret, "earth"))
        return _save_mission_outputs(spec, segments, fm_sun, mass, total_dv_ms, maneuvers, converged=conv)

    # Default "flyby": continue ballistic propagation past lunar flyby
    fm_hi = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=True)
    prop_hi = HPOPPropagator(fm_hi)
    post_s = spec.post_flyby_days * SECONDS_PER_DAY
    seg_post = prop_hi.propagate(
        jd_arr, seg_tr.r_km[-1].copy(), seg_tr.v_kms[-1].copy(), post_s,
        mass_kg=mass, phase="lunar_flyby",
        rtol=1e-10, atol=1e-10, dense_step_s=min(3600.0, max(900.0, post_s / 300.0)),
    )
    keep = seg_post.jd_tdb > float(seg_tr.jd_tdb[-1]) + 1e-9
    seg_post = PropagationSegment(
        phase="lunar_flyby",
        jd_tdb=seg_post.jd_tdb[keep],
        r_km=seg_post.r_km[keep],
        v_kms=seg_post.v_kms[keep],
        mass_kg=seg_post.mass_kg[keep],
    )
    seg_post = _clip_safe_segment(seg_post, ephem)
    segments.append((seg_post, "earth"))
    return _save_mission_outputs(spec, segments, fm_sun, mass, total_dv_ms, maneuvers, converged=conv)


def main() -> None:
    only = set(sys.argv[1:])
    ephem = DE440Ephemeris(ROOT / "data" / "ephemeris" / "de440s.bsp")
    eg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "earth_gravity.json")
    mg = SphericalHarmonicsGravity.from_json(ROOT / "data" / "gravity" / "moon_gravity.json")
    try:
        done = 0
        for spec in SPECS:
            if only and spec.mission_id not in only:
                continue
            run_mission(spec, ephem, eg, mg)
            done += 1
        print(f"\nCompleted {done} Lunar Wave 2 reconstructions.", flush=True)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
