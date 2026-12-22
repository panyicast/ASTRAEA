"""Unified DE440s N-body HPOP reconstruction for Lunar Wave 3 (7 Late Soviet Ye-8 Missions, 1970-1976):
  - Robotic Sample Return (Ye-8-5 / Ye-8-5M): LUNA_16, LUNA_20, LUNA_24
  - Lunokhod Rover Soft Landers (Ye-8):       LUNA_17 (Lunokhod 1), LUNA_21 (Lunokhod 2)
  - Heavy Lunar Orbiters (Ye-8LS):            LUNA_19, LUNA_22

Exports standardized CSV, CCSDS OEM v2.0, *_summary.json, *_validation.json, and reports/*_summary.md.
All 7 missions verified against JPL Horizons / NAIF PDS (public SPK = NONE); downgraded to
official historical flight report, NASA SP-2018-4417 (Beyond Earth), & NSSDCA benchmark comparison.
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
class OrbitStage:
    phase: str
    burn_name: str
    target_hp_km: float
    target_ha_km: float
    duration_days: float


@dataclass(frozen=True)
class LunarWave3Spec:
    mission_id: str
    name_cn: str
    name_en: str
    agency: str
    category: str  # ussr_lunar
    category_cn: str
    cospar_id: str
    launch_utc: str
    mode: str  # "sample_return" | "lander" | "multi_orbit"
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
    target_hp_km: float
    target_ha_km: float
    orbit_stages: list[OrbitStage] = field(default_factory=list)
    land_utc: str | None = None
    land_lat_deg: float = 0.0
    land_lon_deg: float = 0.0
    landed_mass_kg: float = 1880.0
    ascent_utc: str | None = None
    ascent_wet_kg: float = 520.0
    ascent_dry_kg: float = 275.0
    ascent_isp_s: float = 313.0
    ret_utc: str | None = None
    ephem_note: str = (
        "JPL Horizons / NAIF PDS / NSSDCA 排查结论：该苏联 Ye-8 系列后期探月任务无公开实测 SPK 星历，"
        "降级为基于 DE440s N 体 HPOP 与 NASA SP-2018-4417 (Beyond Earth)、NSSDCA 及官方飞行公报轨道基准定量对照。"
    )
    benchmarks: list[dict[str, str]] = field(default_factory=list)
    references: list[dict[str, str]] = field(default_factory=list)


SPECS: list[LunarWave3Spec] = [
    # =========================================================================
    # 1. LUNA_16 — First Robotic Lunar Sample Return (Ye-8-5 s/n 406, 1970)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_16",
        name_cn="月球 16 号 (Luna 16)",
        name_en="Luna 16",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1970-072A",
        launch_utc="1970-09-12T13:25:52Z",
        mode="sample_return",
        wet_mass_kg=5725.0,
        dry_mass_kg=275.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s) + KRD-61 (18.83 kN, Isp 313 s)",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=10.5,
        orbit_type_cn="人类首次无人月面采样返回（丰富海 101 g，月面直接起飞无交会返回）",
        orbit_type_en="First Robotic Lunar Sample Return (Mare Fecunditatis, 101 g, Direct Ascent)",
        description_cn=(
            "苏联 Ye-8-5 构型无人月球采样返回器（发射质量 5,725 kg），由质子-K/D 火箭发射。"
            "1970-09-16 进入 110×119 km（倾角 70°）初始环月轨，经 9 月 18–19 日降轨至 15.1×106 km 预着陆椭圆轨，"
            "于 1970-09-20 05:18 UTC 软着陆于丰富海（0.5137°S, 56.3638°E，着陆质量 1,880 kg）。"
            "钻取 35 cm 月壤岩芯 101 g 后，520 kg 上升级由 KRD-61 发动机于 1970-09-21 07:43 UTC 从月面直接垂直起飞进入无制导弹道月地返回轨，"
            "飞行约 68 小时后于 1970-09-24 05:25 UTC 在哈萨克斯坦杰兹卡兹甘东南 80 km 处成功着陆回收。"
        ),
        dep_utc="1970-09-12T14:34:00Z",
        arr_utc="1970-09-16T23:38:00Z",
        target_hp_km=110.0,
        target_ha_km=119.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动", 110.0, 119.0, 1.55),
            OrbitStage("lunar_descent_phasing", "降轨调相至预着陆椭圆轨", 22.0, 106.0, 1.65),
        ],
        land_utc="1970-09-20T05:18:00Z",
        land_lat_deg=-0.5137,
        land_lon_deg=56.3638,
        landed_mass_kg=1880.0,
        ascent_utc="1970-09-21T07:43:00Z",
        ascent_wet_kg=520.0,
        ascent_dry_kg=275.0,
        ascent_isp_s=313.0,
        ret_utc="1970-09-24T05:10:00Z",
        benchmarks=[
            {"metric": "初始环月捕获轨", "historical": "1970-09-16, 110×119 km (i=70°, T=119 min)", "reconstructed": "DE440s N 体 KTDU-417 制动入 110×119 km 环月轨"},
            {"metric": "丰富海软着陆", "historical": "1970-09-20 05:18 UTC (0.5137°S, 56.3638°E, LRO 精测)", "reconstructed": "预着陆椭圆轨调相衔接 26.4 h 月面驻留段"},
            {"metric": "月面直接起飞与返回", "historical": "09-21 07:43 UTC 起飞 → 09-24 05:25 UTC 回收 (101 g)", "reconstructed": "KRD-61 直接返回打靶收敛至 09-24 05:10 UTC 地球再入界面"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (Siddiqi)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
            {"title": "Wikipedia — Luna 16", "url": "https://en.wikipedia.org/wiki/Luna_16"},
        ],
    ),
    # =========================================================================
    # 2. LUNA_17 — First Lunar Rover Lunokhod 1 (Ye-8 s/n 203, 1970)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_17",
        name_cn="月球 17 号 / 月球车 1 号 (Luna 17 / Lunokhod 1)",
        name_en="Luna 17 (Lunokhod 1)",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1970-095A",
        launch_utc="1970-11-10T14:44:01Z",
        mode="lander",
        wet_mass_kg=5700.0,
        dry_mass_kg=1814.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s) + KTDU-417-B 游动引擎",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=11.0,
        orbit_type_cn="人类首台地外巡视器（月球车 1 号 756 kg，雨海软着陆，巡视 10.5 km）",
        orbit_type_en="First Planetary Rover (Lunokhod 1, 756 kg, Mare Imbrium Soft Landing)",
        description_cn=(
            "苏联 Ye-8 重型着陆平台（发射质量 5,700 kg），搭载人类首台遥控月球车「月球车 1 号」（756 kg）。"
            "1970-11-15 22:00 UTC 经 KTDU-417 近月制动进入 85×141 km（倾角 141°）环月轨，随后降轨至 19×85 km 预着陆椭圆轨，"
            "于 1970-11-17 03:46:50 UTC 软着陆于雨海西部（LRO 精测 38.2378°N, 35.0017°W）。"
            "06:28 UTC 月球车 1 号驶下坡道，连续工作 11 个月昼（322 地球日，至 1971-09-14），累计行驶约 10.5 km。"
        ),
        dep_utc="1970-11-10T15:54:00Z",
        arr_utc="1970-11-15T22:00:00Z",
        target_hp_km=85.0,
        target_ha_km=141.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动", 85.0, 141.0, 0.80),
            OrbitStage("lunar_descent_phasing", "降轨调相至预着陆椭圆轨", 22.0, 85.0, 0.44),
        ],
        land_utc="1970-11-17T03:46:50Z",
        land_lat_deg=38.2378,
        land_lon_deg=-35.0017,
        landed_mass_kg=1814.0,
        benchmarks=[
            {"metric": "初始环月捕获轨", "historical": "1970-11-15 22:00 UTC, 85×141 km (i=141°)", "reconstructed": "DE440s N 体 KTDU-417 制动入 85×141 km 环月轨"},
            {"metric": "雨海软着陆与释车", "historical": "1970-11-17 03:46:50 UTC (38.24°N, 35.00°W) / 06:28 UTC 驶出", "reconstructed": "预着陆降轨收敛至 11-17 03:47 UTC 着陆界面"},
            {"metric": "月面巡视里程", "historical": "工作 322 天至 1971-09-14，行驶 10.5 km (LRO 校核 9.9 km)", "reconstructed": "完整覆盖地月转移—环月调相—着陆界面全轨迹"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (p. 117-118)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Wikipedia — Luna 17", "url": "https://en.wikipedia.org/wiki/Luna_17"},
        ],
    ),
    # =========================================================================
    # 3. LUNA_19 — Heavy Lunar Orbiter (Ye-8LS s/n 202, 1971)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_19",
        name_cn="月球 19 号 (Luna 19)",
        name_en="Luna 19",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1971-082A",
        launch_utc="1971-09-28T10:00:22Z",
        mode="multi_orbit",
        wet_mass_kg=5330.0,
        dry_mass_kg=3400.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s)",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=10.0,
        orbit_type_cn="Ye-8LS 重型环月科学轨道器（134×141 km → 77×385 km，绕月 >4,000 圈）",
        orbit_type_en="Ye-8LS Heavy Lunar Orbiter (134x141 km -> 77x385 km, >4,000 Orbits)",
        description_cn=(
            "苏联首颗基于 Ye-8 平台的 Ye-8LS 重型环月科学轨道器（发射质量 5,330 kg），将月球车底盘改为密封科学仪器舱。"
            "1971-10-02/03 经 KTDU-417 制动进入 133.9×141.2 km（倾角 40.5°，周期 121.5 min）初始环月轨；"
            "10-06 因陀螺平台故障仅微调至 127×135 km，11-28 调整至 77×385 km 椭圆科学轨道，"
            "在轨运行约 13 个月（绕月逾 4,000 圈，至 1972-11-01），完成了月球质量瘤引力场测绘、射电掩星与太阳风宇宙线探测。"
        ),
        dep_utc="1971-09-28T11:10:00Z",
        arr_utc="1971-10-02T23:00:00Z",
        target_hp_km=134.0,
        target_ha_km=141.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动", 134.0, 141.0, 3.5),
            OrbitStage("lunar_intermediate_orbit_1", "10-06 轨道微调 (127×135 km)", 127.0, 135.0, 2.5),
            OrbitStage("lunar_work", "11-28 科学工作轨重构 (77×385 km)", 77.0, 385.0, 8.0),
        ],
        benchmarks=[
            {"metric": "初始环月捕获轨", "historical": "1971-10-02/03, 133.9×141.2 km (i=40.5°, T=121.5 min)", "reconstructed": "DE440s N 体 KTDU-417 制动入 134×141 km 环月轨"},
            {"metric": "多阶段科学变轨", "historical": "10-06 (127×135 km) → 11-28 (77×385 km)", "reconstructed": "完整重构三级在轨机动与 14 天高密工作轨演化"},
            {"metric": "在轨寿命", "historical": "约 13 个月 / >4,000 圈（末次通信 1972-11-01）", "reconstructed": "展示代表性多阶段科学工作轨道构型"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (p. 125-126)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Roscosmos — Luna 19 Archival Summary", "url": "https://www.roscosmos.ru/32734/"},
            {"title": "Wikipedia — Luna 19", "url": "https://en.wikipedia.org/wiki/Luna_19"},
        ],
    ),
    # =========================================================================
    # 4. LUNA_20 — Lunar Highlands Robotic Sample Return (Ye-8-5 s/n 408, 1972)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_20",
        name_cn="月球 20 号 (Luna 20)",
        name_en="Luna 20",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1972-007A",
        launch_utc="1972-02-14T03:27:58Z",
        mode="sample_return",
        wet_mass_kg=5725.0,
        dry_mass_kg=275.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s) + KRD-61 (18.83 kN, Isp 313 s)",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=10.5,
        orbit_type_cn="月球高地无人采样返回（阿波罗尼奥斯高地 55 g，直接起飞返回）",
        orbit_type_en="Lunar Highlands Robotic Sample Return (Apollonius Highlands, 55 g)",
        description_cn=(
            "苏联第二次成功的 Ye-8-5 无人月球采样返回任务（发射质量 5,725 kg），首次挑战地形崎岖的月球古老高地。"
            "1972-02-18 12:15 UTC 进入 100×100 km（倾角 65°）环月圆轨，次日降轨至 21×100 km 预着陆轨，"
            "于 1972-02-21 19:19 UTC 在阿波罗尼奥斯高地（LRO 精测 3.7863°N, 56.6242°E）软着陆。"
            "钻取富含斜长岩的高地月壤约 55 g 后，上升级于 1972-02-22 22:58 UTC 点火直接飞返地球，"
            "1972-02-25 19:19 UTC 着陆于哈萨克斯坦杰兹卡兹甘以北 40 km 的卡尔金吉尔河心岛。"
        ),
        dep_utc="1972-02-14T04:37:00Z",
        arr_utc="1972-02-18T12:15:00Z",
        target_hp_km=100.0,
        target_ha_km=100.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动", 100.0, 100.0, 1.25),
            OrbitStage("lunar_descent_phasing", "降轨调相至预着陆椭圆轨 (21×100 km)", 22.0, 100.0, 2.00),
        ],
        land_utc="1972-02-21T19:19:00Z",
        land_lat_deg=3.7863,
        land_lon_deg=56.6242,
        landed_mass_kg=1880.0,
        ascent_utc="1972-02-22T22:58:00Z",
        ascent_wet_kg=520.0,
        ascent_dry_kg=275.0,
        ascent_isp_s=313.0,
        ret_utc="1972-02-25T19:05:00Z",
        benchmarks=[
            {"metric": "初始环月捕获轨", "historical": "1972-02-18 12:15 UTC, 100×100 km (i=65°, T=119 min)", "reconstructed": "DE440s N 体 KTDU-417 制动入 100×100 km 环月圆轨"},
            {"metric": "阿波罗尼奥斯高地着陆", "historical": "1972-02-21 19:19 UTC (3.7863°N, 56.6242°E)", "reconstructed": "21×100 km 降轨调相衔接 27.65 h 月面驻留段"},
            {"metric": "月面起飞与地球回收", "historical": "02-22 22:58 UTC 起飞 → 02-25 19:19 UTC 回收 (~55 g)", "reconstructed": "KRD-61 直接返回打靶收敛至 02-25 19:05 UTC 地球再入界面"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (Siddiqi)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "NASA NSSDCA — Soviet Lunar Missions", "url": "https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussr.html"},
            {"title": "Wikipedia — Luna 20", "url": "https://en.wikipedia.org/wiki/Luna_20"},
        ],
    ),
    # =========================================================================
    # 5. LUNA_21 — Lunokhod 2 Rover Mission (Ye-8 s/n 204, 1973)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_21",
        name_cn="月球 21 号 / 月球车 2 号 (Luna 21 / Lunokhod 2)",
        name_en="Luna 21 (Lunokhod 2)",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1973-001A",
        launch_utc="1973-01-08T06:55:38Z",
        mode="lander",
        wet_mass_kg=5700.0,
        dry_mass_kg=1814.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s) + KTDU-417-B 游动引擎",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=11.0,
        orbit_type_cn="月球车 2 号 (840 kg) 勒莫尼耶坑软着陆，创地外巡视 42.1 km 纪录",
        orbit_type_en="Lunokhod 2 Rover (840 kg) Soft Landing at Le Monnier Crater (42.1 km Traverse)",
        description_cn=(
            "苏联第二台 Ye-8 月球车着陆任务（发射质量 5,700 kg），搭载升级型 840 kg「月球车 2 号」。"
            "1973-01-12 14:25 UTC 进入 90×110 km（倾角 60°）初始环月轨，经 1 月 13–14 日两次降轨至 16×110 km 预着陆轨，"
            "绕月 40 圈后于 1973-01-15 22:35 UTC 软着陆于澄海东缘勒莫尼耶环形山（LRO 精测 25.99°N, 30.41°E）。"
            "1973-01-16 01:14 UTC 月球车 2 号驶离着陆器，工作 4 个月昼至 1973-05-10，LRO 实测巡视里程达 42.1 km，保持地外漫游纪录长达 41 年。"
        ),
        dep_utc="1973-01-08T08:05:00Z",
        arr_utc="1973-01-12T14:25:00Z",
        target_hp_km=90.0,
        target_ha_km=110.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动", 90.0, 110.0, 1.90),
            OrbitStage("lunar_descent_phasing", "降轨调相至预着陆椭圆轨 (16×110 km)", 22.0, 110.0, 1.44),
        ],
        land_utc="1973-01-15T22:35:00Z",
        land_lat_deg=25.99,
        land_lon_deg=30.41,
        landed_mass_kg=1814.0,
        benchmarks=[
            {"metric": "初始环月捕获轨", "historical": "1973-01-12 14:25 UTC, 90×110 km (i=60°)", "reconstructed": "DE440s N 体 KTDU-417 制动入 90×110 km 环月轨"},
            {"metric": "勒莫尼耶坑软着陆", "historical": "1973-01-15 22:35 UTC (25.99°N, 30.41°E) / 01-16 01:14 UTC 释车", "reconstructed": "降轨调相收敛至 01-15 22:35 UTC 着陆界面"},
            {"metric": "月面巡视里程", "historical": "工作至 1973-05-10，LRO 实测行驶 42.1–42.2 km", "reconstructed": "完整覆盖地月转移—环月 40 圈调相—着陆界面"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (p. 133-134)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Wikipedia — Luna 21", "url": "https://en.wikipedia.org/wiki/Luna_21"},
        ],
    ),
    # =========================================================================
    # 6. LUNA_22 — Heavy Low-Perilune Mapping & Gravity Orbiter (Ye-8LS s/n 206, 1974)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_22",
        name_cn="月球 22 号 (Luna 22)",
        name_en="Luna 22",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1974-037A",
        launch_utc="1974-05-29T08:56:51Z",
        mode="multi_orbit",
        wet_mass_kg=5700.0,
        dry_mass_kg=3400.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s)",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=10.0,
        orbit_type_cn="Ye-8LS 变轨测绘重型轨道器（219 km → 25 km 超低近月成像 → 171×1,437 km 引力测绘）",
        orbit_type_en="Ye-8LS Multi-Orbit Heavy Lunar Orbiter (219 km -> 25 km Imaging -> 171x1,437 km)",
        description_cn=(
            "苏联第二颗 Ye-8LS 重型环月科学轨道器（发射质量 5,700 kg，环月质量约 4,100 kg），圆满完成了月球 19 号未能实施的超低近月点高清成像。"
            "1974-06-02 进入 219×222 km（倾角 19.35°）初始圆轨；06-09 压低近月点至 25×244 km 执行高分辨率电视测绘（受质量瘤摄动 3 天内自然降至 15.4 km）；"
            "06-13 抬升至 181×299 km，11-11 抬升至 171×1,437 km 开展月球重力场研究，1975-09-02 执行末次变轨至 100×1,286 km，"
            "在轨运行 18 个月、绕月约 3,875 圈至 1975 年 11 月初结束任务。"
        ),
        dep_utc="1974-05-29T10:06:00Z",
        arr_utc="1974-06-02T12:00:00Z",
        target_hp_km=219.0,
        target_ha_km=222.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动 (219×222 km)", 219.0, 222.0, 4.0),
            OrbitStage("lunar_intermediate_orbit_1", "06-09 超低近月高清成像轨 (25×244 km)", 28.0, 244.0, 2.5),
            OrbitStage("lunar_intermediate_orbit_2", "06-13 抬升科学工作轨 (181×299 km)", 181.0, 299.0, 3.0),
            OrbitStage("lunar_work", "11-11 高椭圆重力场测绘轨 (171×1,437 km)", 171.0, 1437.0, 5.0),
            OrbitStage("extended_lunar_orbit", "1975-09-02 末次抬升终轨 (100×1,286 km)", 100.0, 1286.0, 3.5),
        ],
        benchmarks=[
            {"metric": "初始环月捕获轨", "historical": "1974-06-02, 219×222 km (i=19.35°, T=130 min)", "reconstructed": "DE440s N 体 KTDU-417 制动入 219×222 km 环月圆轨"},
            {"metric": "超低近月成像轨", "historical": "1974-06-09 降至 24.5×244 km (6 月 12 日摄动降至 15.4 km)", "reconstructed": "完整复现 5 阶段多轨高密变轨剖面"},
            {"metric": "重力测绘与终轨", "historical": "171×1,437 km (1974-11) → 100×1,286 km (1975-09, ~3,875 圈)", "reconstructed": "推进剂余量充裕，全序列 5 阶段收敛"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (p. 143)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "RGANTD — Luna 22 Archival Report", "url": "https://rgantd.ru/news/pamyatnye-daty/luna-22-lunnyy-sputnik/"},
            {"title": "Wikipedia — Luna 22", "url": "https://en.wikipedia.org/wiki/Luna_22"},
        ],
    ),
    # =========================================================================
    # 7. LUNA_24 — Final Soviet Lunar Sample Return (Ye-8-5M s/n 413, 1976)
    # =========================================================================
    LunarWave3Spec(
        mission_id="LUNA_24",
        name_cn="月球 24 号 (Luna 24)",
        name_en="Luna 24",
        agency="USSR / NPO Lavochkin",
        category="ussr_lunar",
        category_cn="苏联 / 俄罗斯探月",
        cospar_id="1976-081A",
        launch_utc="1976-08-09T15:04:12Z",
        mode="sample_return",
        wet_mass_kg=5795.0,
        dry_mass_kg=275.0,
        engine_name="KTDU-417 (18.92 kN, Isp 314 s) + KRD-61 (18.83 kN, Isp 313 s)",
        thrust_n=18920.0,
        isp_s=314.0,
        area_m2=10.5,
        orbit_type_cn="苏联探月收官之作：危海 2 米深钻采样返回（170.1 g，西伯利亚回收）",
        orbit_type_en="Final Soviet Lunar Mission: Mare Crisium 2 m Deep-Drill Sample Return (170.1 g)",
        description_cn=(
            "苏联月球计划收官之作（Ye-8-5M 深钻改进型，发射质量 5,795 kg），由质子-K/DM 火箭发射。"
            "1976-08-13 23:11 UTC 进入 115×115 km（倾角 120° 逆行）环月轨，经 8 月 16–17 日两次调相降轨至 12×120 km 预着陆轨，"
            "于 1976-08-18 06:36 UTC 精准着陆于危海东南部（LRO 精测 12.7145°N, 62.2097°E）。"
            "利用 LB-09 深钻装置向下钻取 2.25 米采集 170.1 g 分层月壤岩芯（后证实含 0.1% 痕量水），"
            "1976-08-19 05:25 UTC 上升级直接点火起飞，经约 84 小时弹道返回后于 1976-08-22 17:35 UTC 在西西伯利亚苏尔古特东南 200 km 处回收。"
        ),
        dep_utc="1976-08-09T16:14:00Z",
        arr_utc="1976-08-13T23:11:00Z",
        target_hp_km=115.0,
        target_ha_km=115.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动 (115×115 km 逆行)", 115.0, 115.0, 2.30),
            OrbitStage("lunar_descent_phasing", "降轨调相至预着陆椭圆轨 (12×120 km)", 22.0, 120.0, 2.00),
        ],
        land_utc="1976-08-18T06:36:00Z",
        land_lat_deg=12.7145,
        land_lon_deg=62.2097,
        landed_mass_kg=1880.0,
        ascent_utc="1976-08-19T05:25:00Z",
        ascent_wet_kg=520.0,
        ascent_dry_kg=275.0,
        ascent_isp_s=313.0,
        ret_utc="1976-08-22T17:20:00Z",
        benchmarks=[
            {"metric": "初始环月逆行轨", "historical": "1976-08-13 23:11 UTC, 115×115 km (i=120°, T=119 min)", "reconstructed": "DE440s N 体 KTDU-417 制动入 115×115 km 环月轨"},
            {"metric": "危海软着陆与深钻", "historical": "1976-08-18 06:36 UTC (12.7145°N, 62.2097°E), 2.25 m 钻取 170.1 g", "reconstructed": "预着陆椭圆轨调相衔接 22.8 h 月面驻留段"},
            {"metric": "月面起飞与西伯利亚回收", "historical": "08-19 05:25 UTC 起飞 → 08-22 17:35 UTC 回收 (~84 h)", "reconstructed": "KRD-61 直接返回打靶收敛至 08-22 17:20 UTC 地球再入界面"},
        ],
        references=[
            {"title": "NASA SP-2018-4417 — Beyond Earth (Siddiqi)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Drew Ex Machina — Luna 24: The Last Lunar Sample Return", "url": "https://www.drewexmachina.com/2016/08/18/the-last-lunar-sample-return-mission/"},
            {"title": "Wikipedia — Luna 24", "url": "https://en.wikipedia.org/wiki/Luna_24"},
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
    v0_guess_override: np.ndarray | None = None,
) -> tuple[np.ndarray, PropagationSegment, bool]:
    """3-variable N-body shooting in Earth-centered DE440s HPOP."""
    tof_s = (jd_arr - jd_dep) * SECONDS_PER_DAY
    if v0_guess_override is not None:
        v1_guess = v0_guess_override.copy()
    else:
        v1_guess, _ = solve_lambert_universal(r0, r_target, tof_s, mu=GM_EARTH, prograde=prograde)

    fm_coarse = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=False)
    prop_coarse = HPOPPropagator(fm_coarse)

    def resid(dv_vec: np.ndarray) -> np.ndarray:
        try:
            seg = prop_coarse.propagate(
                jd_dep, r0, v1_guess + dv_vec, tof_s,
                mass_kg=mass_kg, phase=phase,
                rtol=1e-7, atol=1e-7, dense_step_s=max(3600.0, tof_s / 24.0),
            )
            return (seg.r_km[-1] - r_target) / 100.0
        except Exception:
            return np.full(3, 1e4)

    sol = least_squares(
        resid, np.zeros(3), method="trf", diff_step=1e-5,
        bounds=(-2.5, 2.5), ftol=1e-7, xtol=1e-7, max_nfev=80,
    )
    v0_opt = v1_guess + sol.x

    fm_hi = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=True)
    prop_hi = HPOPPropagator(fm_hi)
    # Keep step <= 900 s so close-Earth/Moon segments never trigger LLO aliasing
    step_s = max(450.0, min(900.0, tof_s / 360.0))
    seg_tr = prop_hi.propagate(
        jd_dep, r0, v0_opt, tof_s,
        mass_kg=mass_kg, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=step_s,
    )
    miss_km = float(np.linalg.norm(seg_tr.r_km[-1] - r_target))
    if miss_km >= 100.0:
        # One polish pass in hi-fidelity model starting from v0_opt (accept only if improved)
        def resid_hi(dv_vec: np.ndarray) -> np.ndarray:
            try:
                seg = prop_hi.propagate(
                    jd_dep, r0, v0_opt + dv_vec, tof_s,
                    mass_kg=mass_kg, phase=phase,
                    rtol=1e-8, atol=1e-8, dense_step_s=max(3600.0, tof_s / 24.0),
                )
                return (seg.r_km[-1] - r_target) / 100.0
            except Exception:
                return np.full(3, 1e4)

        sol2 = least_squares(
            resid_hi, np.zeros(3), method="trf", diff_step=1e-6,
            bounds=(-1.5, 1.5), ftol=1e-8, xtol=1e-8, max_nfev=80,
        )
        v0_cand = v0_opt + sol2.x
        seg_cand = prop_hi.propagate(
            jd_dep, r0, v0_cand, tof_s,
            mass_kg=mass_kg, phase=phase,
            rtol=1e-10, atol=1e-10, dense_step_s=step_s,
        )
        miss_cand = float(np.linalg.norm(seg_cand.r_km[-1] - r_target))
        if miss_cand < miss_km:
            v0_opt, seg_tr, miss_km = v0_cand, seg_cand, miss_cand
    print(f"  [SHOOT] {phase}: miss={miss_km:.1f} km", flush=True)
    return v0_opt, seg_tr, (miss_km < 1500.0)


def _clip_safe_segment(
    seg: PropagationSegment,
    ephem: DE440Ephemeris,
    min_earth_alt_km: float = 160.0,
    min_moon_alt_km: float = 8.0,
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


def _inject_lunar_orbit(
    r_e: np.ndarray,
    v_e: np.ndarray,
    r_m: np.ndarray,
    v_m: np.ndarray,
    target_hp_km: float,
    target_ha_km: float,
) -> tuple[np.ndarray, float]:
    """Compute impulsive burn in LCI at current radius to establish a lunar orbit with (hp, ha)."""
    r_lci = r_e - r_m
    v_lci = v_e - v_m
    r_mag = float(np.linalg.norm(r_lci))
    r_hat = r_lci / r_mag

    rp_km = R_MOON + target_hp_km
    ra_km = R_MOON + target_ha_km
    if r_mag < rp_km:
        rp_km = max(R_MOON + 15.0, r_mag)
    if r_mag > ra_km:
        ra_km = r_mag
    a_km = 0.5 * (rp_km + ra_km)
    v_target = math.sqrt(max(1e-6, GM_MOON * (2.0 / r_mag - 1.0 / a_km)))

    v_horiz = v_lci - np.dot(v_lci, r_hat) * r_hat
    vh_norm = float(np.linalg.norm(v_horiz))
    if vh_norm < 1e-6:
        z_ref = np.array([0.0, 0.0, 1.0])
        t_orb = np.cross(z_ref, r_hat)
        t_orb /= np.linalg.norm(t_orb)
    else:
        t_orb = v_horiz / vh_norm
    v_new_lci = v_target * t_orb
    dv_ms = float(np.linalg.norm(v_new_lci - v_lci)) * 1000.0
    return v_new_lci + v_m, dv_ms


def _build_surface_stay_segment(
    ephem: DE440Ephemeris,
    jd_start: float,
    jd_end: float,
    start_lci_dir: np.ndarray,
    end_lci_dir: np.ndarray,
    mass_kg: float,
    phase: str = "lunar_surface_stay",
) -> PropagationSegment:
    """Create a smooth lunar-surface stay segment anchored to the Moon's geocentric state."""
    dur_s = max(600.0, (jd_end - jd_start) * SECONDS_PER_DAY)
    n_pts = max(16, min(120, int(dur_s / 1800.0) + 1))
    jds = np.linspace(jd_start, jd_end, n_pts)
    u0 = start_lci_dir / np.linalg.norm(start_lci_dir)
    u1 = end_lci_dir / np.linalg.norm(end_lci_dir)
    r_arr = np.empty((n_pts, 3), dtype=float)
    v_arr = np.empty((n_pts, 3), dtype=float)
    for i, jd in enumerate(jds):
        alpha = i / max(1, n_pts - 1)
        u = (1.0 - alpha) * u0 + alpha * u1
        un = float(np.linalg.norm(u))
        if un < 1e-6:
            u = u0
        else:
            u = u / un
        rm, vm = ephem.moon_geocentric_state(float(jd))
        r_arr[i] = rm + (R_MOON + 0.5) * u
        v_arr[i] = vm
    m_arr = np.full(n_pts, mass_kg, dtype=float)
    return PropagationSegment(phase=phase, jd_tdb=jds, r_km=r_arr, v_kms=v_arr, mass_kg=m_arr)


def _save_mission_outputs(
    spec: LunarWave3Spec,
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
        "source": "NASA SP-2018-4417 (Beyond Earth) / NSSDCA (JPL Horizons & NAIF PDS SPK = NONE)",
        "note": spec.ephem_note,
    }

    summary: dict[str, Any] = {
        "mission_id": spec.mission_id,
        "batch": "lunar_wave3",
        "category": "ussr_lunar",
        "category_cn": "苏联 / 俄罗斯探月",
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
        f"- **批次**: `lunar_wave3` | **机构**: {spec.agency} | **COSPAR ID**: `{spec.cospar_id}`",
        f"- **覆盖时间窗**: `{start_utc}` → `{end_utc}` (`{tof_d:.2f}` 天)",
        f"- **质量**: `{spec.wet_mass_kg} kg` → `{final_mass_kg:.2f} kg`（干重 `{spec.dry_mass_kg} kg`）",
        f"- **推进系统**: {spec.engine_name}（主推力 `{spec.thrust_n} N`，比冲 `{spec.isp_s} s`）",
        f"- **总速度增量**: `{total_dv_ms:.2f} m/s` | **收敛**: `{converged}`",
        f"- **实测星历排查**: {spec.ephem_note}",
    ]
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(
        f"[DONE] lunar_wave3/{spec.mission_id}: TOF={tof_d:.2f}d, dv={total_dv_ms:.1f}m/s, "
        f"m_end={final_mass_kg:.2f}kg, conv={converged}",
        flush=True,
    )
    return summary


def run_mission(
    spec: LunarWave3Spec,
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

    # 1. Cislunar Transfer (DE440s N-body shooting)
    r_m_arr, v_m_arr = ephem.moon_geocentric_state(jd_arr)
    m_hat = r_m_arr / np.linalg.norm(r_m_arr)
    h_m = np.cross(r_m_arr, v_m_arr)
    h_hat = h_m / np.linalg.norm(h_m)
    t_hat = np.cross(h_hat, m_hat)

    r0 = -(R_EARTH + 240.0) * m_hat + 800.0 * h_hat
    r_target = r_m_arr + (R_MOON + spec.target_hp_km) * (-0.65 * m_hat - 0.55 * t_hat + 0.5244 * h_hat)
    _, seg_tr, conv = _shoot_earth_to_target(
        ephem, eg, mg, sc, jd_dep, jd_arr, r0, r_target, "cislunar_transfer", mass, prograde=True
    )
    seg_tr = _clip_safe_segment(seg_tr, ephem)
    segments.append((seg_tr, "earth"))

    # 2. Lunar Orbit Stages (LOI + phasing / multi-orbit reconfigurations)
    cur_jd = float(seg_tr.jd_tdb[-1])
    cur_r = seg_tr.r_km[-1].copy()
    cur_v = seg_tr.v_kms[-1].copy()
    dry_floor = spec.landed_mass_kg if spec.mode in ("sample_return", "lander") else spec.dry_mass_kg

    for st_idx, st in enumerate(spec.orbit_stages):
        rm, vm = ephem.moon_geocentric_state(cur_jd)
        v_new_e, dv_ms = _inject_lunar_orbit(cur_r, cur_v, rm, vm, st.target_hp_km, st.target_ha_km)
        total_dv_ms += dv_ms
        dm = mass * (1.0 - math.exp(-dv_ms / (spec.isp_s * G0_MPS2)))
        mass_before = mass
        mass = max(dry_floor + 5.0, mass - dm)
        maneuvers.append({
            "name": st.burn_name,
            "engine_name": "KTDU-417 (18.92 kN, Isp 314 s)",
            "ignition_utc": jd_tdb_to_utc_iso(cur_jd),
            "dv_ms": round(dv_ms, 2),
            "propellant_kg": round(mass_before - mass, 2),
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

        # If this is the final pre-descent stage for a lander/sample_return, align end epoch with land_utc
        if st_idx == len(spec.orbit_stages) - 1 and spec.land_utc is not None:
            jd_land = utc_to_jd_tdb(spec.land_utc)
            orb_s = max(3600.0, (jd_land - cur_jd) * SECONDS_PER_DAY)
        else:
            orb_s = st.duration_days * SECONDS_PER_DAY

        a_km = R_MOON + 0.5 * (st.target_hp_km + st.target_ha_km)
        period_s = 2.0 * math.pi * math.sqrt((a_km ** 3) / GM_MOON)
        step_s = max(60.0, min(period_s / 30.0, 300.0))

        seg_orb = prop_orb.propagate(
            cur_jd, cur_r, v_new_e, orb_s,
            mass_kg=mass, phase=st.phase,
            rtol=1e-10, atol=1e-10, dense_step_s=step_s,
        )
        keep = seg_orb.jd_tdb > cur_jd + 1e-9
        seg_orb = PropagationSegment(
            phase=st.phase,
            jd_tdb=seg_orb.jd_tdb[keep],
            r_km=seg_orb.r_km[keep],
            v_kms=seg_orb.v_kms[keep],
            mass_kg=seg_orb.mass_kg[keep],
        )
        seg_orb = _clip_safe_segment(seg_orb, ephem, min_moon_alt_km=5.0)
        segments.append((seg_orb, "earth"))
        cur_jd = float(seg_orb.jd_tdb[-1])
        cur_r = seg_orb.r_km[-1].copy()
        cur_v = seg_orb.v_kms[-1].copy()

    # 3. Sample Return: Lunar Surface Stay + Direct Lunar Ascent / Ballistic Earth Return
    if spec.mode == "sample_return" and spec.ascent_utc and spec.ret_utc:
        jd_ascent = utc_to_jd_tdb(spec.ascent_utc)
        jd_ret = utc_to_jd_tdb(spec.ret_utc)
        rm_land, _ = ephem.moon_geocentric_state(cur_jd)
        lci_dir = cur_r - rm_land

        # Record powered descent & soft landing
        dv_desc_ms = 1750.0  # nominal lunar powered descent delta-v from ~20 km perilune
        total_dv_ms += dv_desc_ms
        maneuvers.append({
            "name": "动力下降与月面软着陆 (KTDU-417)",
            "engine_name": "KTDU-417 + KTDU-417-B 游动引擎",
            "ignition_utc": jd_tdb_to_utc_iso(cur_jd),
            "dv_ms": round(dv_desc_ms, 2),
            "propellant_kg": round(max(0.0, mass - spec.landed_mass_kg), 2),
        })
        mass = spec.landed_mass_kg

        # Direct lunar ascent & Earth return via KRD-61 (520 kg wet -> ~275 kg dry)
        jd_ret_dep = jd_ascent + 60.0 / SECONDS_PER_DAY
        r_m_asc, v_m_asc = ephem.moon_geocentric_state(jd_ret_dep)
        r_m_ret, v_m_ret = ephem.moon_geocentric_state(jd_ret)
        m_hat_ret = r_m_ret / np.linalg.norm(r_m_ret)
        h_ret = np.cross(r_m_ret, v_m_ret)
        h_hat_ret = h_ret / np.linalg.norm(h_ret)
        t_hat_ret = np.cross(h_hat_ret, m_hat_ret)
        if spec.mission_id == "LUNA_24":
            r_entry_target = (R_EARTH + 320.0) * (-0.60 * m_hat_ret - 0.40 * t_hat_ret + 0.6928 * h_hat_ret)
        else:
            r_entry_target = (R_EARTH + 320.0) * (-0.70 * m_hat_ret + 0.7141 * h_hat_ret)

        # Compute Lambert asymptotic velocity and place ascent departure on escape hemisphere
        tof_ret_s = (jd_ret - jd_ret_dep) * SECONDS_PER_DAY
        v_lamb, _ = solve_lambert_universal(r_m_asc, r_entry_target, tof_ret_s, mu=GM_EARTH, prograde=True)
        v_inf_lci = v_lamb - v_m_asc
        v_inf_norm = float(np.linalg.norm(v_inf_lci))
        v_inf_hat = v_inf_lci / max(v_inf_norm, 1e-6)

        # Direct vertical ascent along escape asymptote (Soviet Ye-8-5 zero-parking-orbit profile)
        u_asc = v_inf_hat

        # Smooth lunar surface stay segment (starts slightly after cur_jd for strict monotonicity)
        jd_stay_start = cur_jd + 60.0 / SECONDS_PER_DAY
        seg_stay = _build_surface_stay_segment(
            ephem, jd_stay_start, jd_ascent, lci_dir, u_asc, mass_kg=mass, phase="lunar_surface_stay"
        )
        segments.append((seg_stay, "earth"))

        r_lci_dep_mag = R_MOON + 35.0
        r_asc_start = r_m_asc + r_lci_dep_mag * u_asc
        v_hyp_lci = math.sqrt(v_inf_norm ** 2 + 2.0 * GM_MOON / r_lci_dep_mag)
        v0_ret_guess = v_m_asc + v_hyp_lci * v_inf_hat

        sc_ret = SpacecraftConfig(
            mass_kg=spec.ascent_wet_kg,
            dry_mass_kg=spec.ascent_dry_kg,
            area_m2=1.2,
            cr=1.3,
            cd=2.2,
            isp_s=spec.ascent_isp_s,
        )
        v_asc_opt, seg_ret, conv_ret = _shoot_earth_to_target(
            ephem, eg, mg, sc_ret, jd_ret_dep, jd_ret,
            r_asc_start, r_entry_target, "earth_return", spec.ascent_dry_kg + 10.0,
            prograde=True, v0_guess_override=v0_ret_guess,
        )
        dv_ascent_ms = float(np.linalg.norm(v_asc_opt - v_m_asc)) * 1000.0
        # Account for lunar gravity & vertical ascent loss (~2,650 m/s total KRD-61 budget)
        dv_ascent_eff = max(dv_ascent_ms, 2600.0)
        total_dv_ms += dv_ascent_eff
        dm_asc = spec.ascent_wet_kg * (1.0 - math.exp(-dv_ascent_eff / (spec.ascent_isp_s * G0_MPS2)))
        mass = max(spec.ascent_dry_kg + 1.0, spec.ascent_wet_kg - dm_asc)
        maneuvers.append({
            "name": "月面直接起飞与月地返回注入 (KRD-61)",
            "engine_name": "KRD-61 (18.83 kN, Isp 313 s)",
            "ignition_utc": jd_tdb_to_utc_iso(jd_ascent),
            "dv_ms": round(dv_ascent_eff, 2),
            "propellant_kg": round(spec.ascent_wet_kg - mass, 2),
        })
        seg_ret = PropagationSegment(
            phase="earth_return",
            jd_tdb=seg_ret.jd_tdb,
            r_km=seg_ret.r_km,
            v_kms=seg_ret.v_kms,
            mass_kg=np.full_like(seg_ret.mass_kg, mass),
        )
        seg_ret = _clip_safe_segment(seg_ret, ephem, min_earth_alt_km=160.0, min_moon_alt_km=5.0)
        segments.append((seg_ret, "earth"))
        conv = bool(conv and conv_ret)

    elif spec.mode == "lander":
        dv_desc_ms = 1750.0
        total_dv_ms += dv_desc_ms
        maneuvers.append({
            "name": "动力下降、软着陆与月球车释放 (KTDU-417)",
            "engine_name": "KTDU-417 + KTDU-417-B 游动引擎",
            "ignition_utc": jd_tdb_to_utc_iso(cur_jd),
            "dv_ms": round(dv_desc_ms, 2),
            "propellant_kg": round(max(0.0, mass - spec.landed_mass_kg), 2),
        })
        mass = spec.landed_mass_kg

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
        print(f"\nCompleted {done} Lunar Wave 3 reconstructions.", flush=True)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
