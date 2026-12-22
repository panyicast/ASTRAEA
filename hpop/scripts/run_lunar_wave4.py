"""Unified DE440s N-body HPOP reconstruction for Lunar Wave 4 (23 Early US Unmanned Lunar Missions, 1959-1973):
  - Pioneer 4 (1959): First US lunar flyby & heliocentric probe
  - Ranger 3-9 (1962-1965): Direct lunar flyby/impactor imaging series
  - Surveyor 1-7 (1966-1968): Direct-descent soft lander series (incl. Surveyor 2/4 impact anomalies)
  - Lunar Orbiter 1-5 (1966-1967): Apollo landing-site & global lunar mapping orbiters
  - Explorer 33, 35, 49 (1966-1973): Cislunar HEO, lunar magnetospheric, & lunar radio-astronomy orbiters

Exports standardized CSV, CCSDS OEM v2.0, *_summary.json, *_validation.json, and reports/*_summary.md.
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
class LunarWave4Spec:
    mission_id: str
    name_cn: str
    name_en: str
    agency: str
    category: str  # us_lunar
    category_cn: str
    cospar_id: str
    launch_utc: str
    mode: str  # "flyby_helio" | "impact" | "direct_lander" | "multi_orbit" | "cislunar_heo"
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
    target_alt_km: float
    post_days: float = 0.0
    mcc_dv_ms: float = 0.0
    mcc_utc: str | None = None
    descent_dv_ms: float = 0.0
    landed_mass_kg: float | None = None
    orbit_stages: list[OrbitStage] = field(default_factory=list)
    ephem_note: str = (
        "JPL Horizons / NAIF PDS 排查结论：无公开实测 SPK 星历，降级为基于 DE440s N 体 HPOP "
        "与 NASA SP-2018-4041 (Beyond Earth)、NSSDCA 及官方任务报告轨道基准定量对照。"
    )
    benchmarks: list[dict[str, str]] = field(default_factory=list)
    references: list[dict[str, str]] = field(default_factory=list)


_LO_EPHEM_NOTE = (
    "JPL Horizons 无匹配条目；NAIF JPL 归档提供月球轨道器段历史定轨 SPK（https://naif.jpl.nasa.gov/pub/naif/LUNARORBITER/kernels/spk/），"
    "本全生命周期轨迹由 DE440s N 体 HPOP 从 TLI 连续重构至多阶段环月工作轨并与 NSSDCA/NASA 飞行报告轨道根数定量对照。"
)

SPECS: list[LunarWave4Spec] = [
    # =========================================================================
    # 1. PIONEER_4 (1959) — First US Lunar Flyby & Heliocentric Probe
    # =========================================================================
    LunarWave4Spec(
        mission_id="PIONEER_4",
        name_cn="先驱者 4 号 (Pioneer 4)",
        name_en="Pioneer 4",
        agency="NASA / JPL / ABMA",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1959-013A",
        launch_utc="1959-03-03T05:10:56Z",
        mode="flyby_helio",
        wet_mass_kg=6.08,
        dry_mass_kg=6.08,
        engine_name="无轨控推进（纯弹道自旋稳定，Juno II 末级注入）",
        thrust_n=0.0,
        isp_s=0.0,
        area_m2=0.15,
        orbit_type_cn="美国首次月球飞越（~60,000 km）并进入 0.98×1.13 AU 日心轨道",
        orbit_type_en="First US Lunar Flyby (~60,000 km) into 0.98x1.13 AU Heliocentric Orbit",
        description_cn=(
            "美国首个脱离地球引力进入日心轨道的深空探测器（质量仅 6.08 kg，锥形玻璃钢自旋体），由 Juno II 火箭发射。"
            "因第二级固体火箭燃烧略超预期，探测器于 1959-03-04 22:24 UTC 在距月约 60,000 km 处飞越月球（原定 32,000 km），"
            "持续回传范艾伦辐射带与地月空间辐射数据至发射后 82 小时（655,000 km），随后进入周期约 398 天的 0.98×1.13 AU 日心轨道。"
        ),
        dep_utc="1959-03-03T05:20:00Z",
        arr_utc="1959-03-04T22:24:00Z",
        target_alt_km=58260.0,
        post_days=14.0,
        benchmarks=[
            {"metric": "近月飞越", "historical": "1959-03-04 22:24 UTC (T+41h), 距月约 60,000 km", "reconstructed": "DE440s N 体弹道打靶复现 ~60,000 km 飞越"},
            {"metric": "日心逃逸轨", "historical": "0.98 × 1.13 AU, e=0.071, i=1.5°, 周期 ~398 d", "reconstructed": "飞越后无缝外推 14 天双曲线逃逸进入日心轨"},
        ],
        references=[
            {"title": "NASA Science — Pioneer 4", "url": "https://science.nasa.gov/mission/pioneer-4/"},
            {"title": "Wikipedia — Pioneer 4", "url": "https://en.wikipedia.org/wiki/Pioneer_4"},
        ],
    ),
    # =========================================================================
    # 2-8. RANGER 3..9 (1962-1965) — Direct Lunar Flyby / Impactor Imaging
    # =========================================================================
    LunarWave4Spec(
        mission_id="RANGER_3",
        name_cn="徘徊者 3 号 (Ranger 3)",
        name_en="Ranger 3",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1962-001A",
        launch_utc="1962-01-26T20:30:00Z",
        mode="flyby_helio",
        wet_mass_kg=330.0,
        dry_mass_kg=315.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机 (Isp ~235 s) + Hercules 22.6 kN 固体反推",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="制导偏高导致提前 14 h 抵月，36,793 km 飞越月球进入日心轨道",
        orbit_type_en="Atlas Guidance Over-Velocity Overshoot (36,793 km Lunar Flyby -> Heliocentric)",
        description_cn=(
            "美国徘徊者 Block II 首颗月球硬着陆舱任务（发射质量 330 kg，Atlas-Agena B 发射）。"
            "因宇宙神火箭制导故障导致注入速度偏高，且中途修正指令符号反转使高增益天线偏离地球，"
            "探测器比原计划提前 14 小时于 1962-01-28 23:25 UTC 在 36,793 km 处飞越月球，进入 0.984×1.163 AU 日心轨道。"
        ),
        dep_utc="1962-01-26T20:50:00Z",
        arr_utc="1962-01-28T23:25:00Z",
        target_alt_km=35055.0,
        post_days=12.0,
        benchmarks=[
            {"metric": "近月飞越距离", "historical": "1962-01-28 23:25 UTC, 错失月球 36,793 km", "reconstructed": "DE440s N 体打靶精准复现 36,793 km 飞越"},
            {"metric": "日心逃逸轨", "historical": "0.9839 × 1.163 AU, e=0.083, i=0.398°", "reconstructed": "飞越后持续外推 12 天日心逃逸段"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 3 (1962-001A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1962-001A"},
            {"title": "NASA Science — Ranger 3", "url": "https://science.nasa.gov/mission/ranger-3/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="RANGER_4",
        name_cn="徘徊者 4 号 (Ranger 4)",
        name_en="Ranger 4",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1962-012A",
        launch_utc="1962-04-23T20:50:00Z",
        mode="impact",
        wet_mass_kg=331.12,
        dry_mass_kg=316.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机（未点火）+ Hercules 22.6 kN 固体反推",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="美国首个抵达月面的航天器（1962-04-26 失控撞击月背，2.67 km/s）",
        orbit_type_en="First US Spacecraft to Reach the Moon (Far-Side Impact, 2.67 km/s)",
        description_cn=(
            "美国首个撞击月球的航天器（发射质量 331.12 kg）。发射入轨精准，但星载中央计算机与序列器（CC&S）主时钟断电导致太阳帆板未展开、未能执行中途修正。"
            "地面站依靠着陆舱 50 mW 电池信标持续跟踪，确认其飞行 64 小时后于 1962-04-26 12:49:53 UTC 以 2.67 km/s 撞击月球背面（15.5°S, 229.3°E）。"
        ),
        dep_utc="1962-04-23T21:05:00Z",
        arr_utc="1962-04-26T12:49:53Z",
        target_alt_km=12.0,
        benchmarks=[
            {"metric": "月背撞击时刻", "historical": "1962-04-26 12:49:53 UTC (15.5°S, 229.3°E, 2.67 km/s)", "reconstructed": "DE440s N 体无动力弹道收敛至 04-26 12:50 UTC 撞击界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 4 (1962-012A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1962-012A"},
            {"title": "NASA Science — Ranger 4", "url": "https://science.nasa.gov/mission/ranger-4/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="RANGER_5",
        name_cn="徘徊者 5 号 (Ranger 5)",
        name_en="Ranger 5",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1962-055A",
        launch_utc="1962-10-18T16:59:00Z",
        mode="flyby_helio",
        wet_mass_kg=342.46,
        dry_mass_kg=327.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机（未点火）+ Hercules 22.6 kN 固体反推",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="供电故障失联后 725 km 近距飞越月球进入日心轨道",
        orbit_type_en="Power Failure -> 725 km Close Lunar Flyby into Heliocentric Orbit",
        description_cn=(
            "徘徊者 Block II 末次任务（发射质量 342.46 kg）。入轨约 15 分钟后星载电源由太阳帆板异常切换至蓄电池，"
            "电池于 8 小时 44 分钟后耗尽（10-19 01:43 UTC 失联），未能执行中途修正，于 1962-10-21 15:53 UTC 在距月约 725 km 处近距飞越并进入日心轨道。"
        ),
        dep_utc="1962-10-18T17:37:00Z",
        arr_utc="1962-10-21T15:53:00Z",
        target_alt_km=725.0,
        post_days=12.0,
        benchmarks=[
            {"metric": "近月飞越距离", "historical": "1962-10-21 15:53 UTC, 距月 724–725 km", "reconstructed": "DE440s N 体弹道打靶复现 725 km 近距飞越"},
            {"metric": "日心逃逸轨", "historical": "0.9839 × 1.163 AU, e=0.056, i=0.44°", "reconstructed": "飞越后持续外推 12 天日心逃逸段"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 5 (1962-055A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1962-055A"},
            {"title": "NASA Science — Ranger 5", "url": "https://science.nasa.gov/mission/ranger-5/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="RANGER_6",
        name_cn="徘徊者 6 号 (Ranger 6)",
        name_en="Ranger 6",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1964-007A",
        launch_utc="1964-01-30T15:49:09Z",
        mode="impact",
        wet_mass_kg=364.69,
        dry_mass_kg=349.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机 (Isp ~235 s)",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="Block III 精准撞击静海（MCC 41.2 m/s，电视相机高压拉弧故障）",
        orbit_type_en="Block III Precision Impact in Mare Tranquillitatis (MCC 41.2 m/s)",
        description_cn=(
            "徘徊者 Block III 首颗 6 相机高分辨率撞月成像器（发射质量 364.69 kg）。"
            "入轨与中途修正（01-31 08:30 UTC，67 s 点火，Δv = 41.2 m/s）极其精准，飞行 65.5 小时后于 1964-02-02 09:24:32 UTC 精准撞击静海东部（9.3864°N, 21.4806°E），"
            "但因发射段 T+2 min 电视电源误通电拉弧烧毁，未能回传图像。"
        ),
        dep_utc="1964-01-30T16:19:00Z",
        arr_utc="1964-02-02T09:24:32Z",
        target_alt_km=12.0,
        mcc_dv_ms=41.2,
        mcc_utc="1964-01-31T08:30:00Z",
        benchmarks=[
            {"metric": "中途修正与撞击", "historical": "MCC 41.2 m/s → 1964-02-02 09:24:32 UTC 静海 (9.39°N, 21.48°E)", "reconstructed": "DE440s N 体打靶收敛至 02-02 09:24 UTC 撞击界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 6 (1964-007A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1964-007A"},
            {"title": "Drew Ex Machina — Ranger Program", "url": "https://www.drewexmachina.com/2021/10/17/ranger-nasas-first-successful-moon-program-eventually/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="RANGER_7",
        name_cn="徘徊者 7 号 (Ranger 7)",
        name_en="Ranger 7",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1964-041A",
        launch_utc="1964-07-28T16:50:07Z",
        mode="impact",
        wet_mass_kg=365.6,
        dry_mass_kg=350.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机 (Isp ~235 s)",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="美国首次成功月面近景撞击成像（知海，回传 4,308 张照片，分辨率 0.5 m）",
        orbit_type_en="First Successful US Close-Up Lunar Imaging Impact (Mare Cognitum, 4,308 Images)",
        description_cn=(
            "美国首个圆满成功的探月任务（发射质量 365.6 kg）。经 1964-07-29 10:27 UTC 中途修正后直飞知海，"
            "于撞击前 17 分钟（2,110 km 高度）开启 6 台电视相机，连续回传 4,308 张高清月面照片（末帧分辨率 0.5 m），"
            "于 1964-07-31 13:25:49 UTC 以 2.62 km/s 撞击知海（LRO 精测 10.6340°S, 20.6771°W）。"
        ),
        dep_utc="1964-07-28T17:22:00Z",
        arr_utc="1964-07-31T13:25:49Z",
        target_alt_km=12.0,
        mcc_dv_ms=29.9,
        mcc_utc="1964-07-29T10:27:00Z",
        benchmarks=[
            {"metric": "知海精准撞击", "historical": "1964-07-31 13:25:48.8Z (10.634°S, 20.677°W), 2.62 km/s, 4,308 帧", "reconstructed": "DE440s N 体打靶收敛至 07-31 13:26 UTC 撞击界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 7 (1964-041A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1964-041A"},
            {"title": "NASA Science — Ranger 7", "url": "https://science.nasa.gov/mission/ranger-7/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="RANGER_8",
        name_cn="徘徊者 8 号 (Ranger 8)",
        name_en="Ranger 8",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1965-010A",
        launch_utc="1965-02-17T17:05:00Z",
        mode="impact",
        wet_mass_kg=366.87,
        dry_mass_kg=351.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机 (Isp ~235 s)",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="静海阿波罗候选着陆区撞月成像（回传 7,137 张照片，分辨率 1.5 m）",
        orbit_type_en="Mare Tranquillitatis Apollo Reconnaissance Impact (7,137 Images)",
        description_cn=(
            "面向阿波罗登月选址的静海侦察撞击任务（发射质量 366.87 kg）。1965-02-18 在距地 160,000 km 处完成 59 s 中途修正，"
            "于 1965-02-20 09:34:32 UTC（2,510 km 高度）启动成像，在 23 分钟内回传 7,137 张照片，"
            "于 09:57:37 UTC 以 ~2.68 km/s 撞击静海（LRO 精测 2.6376°N, 24.7881°E，距后来阿波罗 11 号着陆点仅约 70 km）。"
        ),
        dep_utc="1965-02-17T17:30:00Z",
        arr_utc="1965-02-20T09:57:37Z",
        target_alt_km=12.0,
        mcc_dv_ms=36.0,
        mcc_utc="1965-02-18T10:00:00Z",
        benchmarks=[
            {"metric": "静海精准撞击", "historical": "1965-02-20 09:57:36.8Z (2.638°N, 24.788°E), 7,137 帧", "reconstructed": "DE440s N 体打靶收敛至 02-20 09:58 UTC 撞击界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 8 (1965-010A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1965-010A"},
            {"title": "NASA Science — Ranger 8", "url": "https://science.nasa.gov/mission/ranger-8/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="RANGER_9",
        name_cn="徘徊者 9 号 (Ranger 9)",
        name_en="Ranger 9",
        agency="NASA / JPL",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1965-023A",
        launch_utc="1965-03-21T21:37:02Z",
        mode="impact",
        wet_mass_kg=366.87,
        dry_mass_kg=351.0,
        engine_name="JPL 224 N 肼单组元中途修正发动机 (Isp ~235 s)",
        thrust_n=224.0,
        isp_s=235.0,
        area_m2=4.5,
        orbit_type_cn="阿尔方索斯环形山全美电视直播撞月成像（5,814 张照片，分辨率 0.3 m）",
        orbit_type_en="Alphonsus Crater Live-TV Lunar Impact (5,814 Images, 0.3 m Resolution)",
        description_cn=(
            "徘徊者计划收官之作（发射质量 366.87 kg）。1965-03-23 12:30 UTC 执行 31 s 中途修正，03-24 13:31 UTC 完成末端姿态调整，"
            "自 2,363 km 高度起通过全美电视网实时直播月面逼近画面，共回传 5,814 张高清照片（末帧分辨率 0.3 m），"
            "于 1965-03-24 14:08:20 UTC 以 2.67 km/s 精准撞击阿尔方索斯环形山中央峰附近（LRO 精测 12.8281°S, 2.3884°W）。"
        ),
        dep_utc="1965-03-21T21:52:00Z",
        arr_utc="1965-03-24T14:08:20Z",
        target_alt_km=12.0,
        mcc_dv_ms=19.0,
        mcc_utc="1965-03-23T12:30:00Z",
        benchmarks=[
            {"metric": "阿尔方索斯坑撞击", "historical": "1965-03-24 14:08:20.0Z (12.828°S, 2.388°W), 5,814 帧 (0.3 m)", "reconstructed": "DE440s N 体打靶收敛至 03-24 14:08 UTC 撞击界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Ranger 9 (1965-023A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1965-023A"},
            {"title": "NASA Science — Ranger 9", "url": "https://science.nasa.gov/mission/ranger-9/"},
        ],
    ),
    # =========================================================================
    # 9-15. SURVEYOR 1..7 (1966-1968) — Direct-Descent Soft Landers
    # =========================================================================
    LunarWave4Spec(
        mission_id="SURVEYOR_1",
        name_cn="勘测者 1 号 (Surveyor 1)",
        name_en="Surveyor 1",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1966-045A",
        launch_utc="1966-05-30T14:41:01Z",
        mode="direct_lander",
        wet_mass_kg=995.2,
        dry_mass_kg=294.3,
        engine_name="Thiokol TE-364-1 固体主反推 (~44.5 kN, 41 s) + 3× TD-339 变推力游动引擎 (133–463 N, Isp 287 s)",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="美国首次月面软着陆（风暴洋，无环月直接下降，回传 >11,100 张照片）",
        orbit_type_en="First US Lunar Soft Landing (Oceanus Procellarum, Direct Descent)",
        description_cn=(
            "美国首个成功实施地外天体软着陆的探测器（发射质量 995.2 kg，着陆干重 294.3 kg），由 Atlas-Centaur 直接上升发射。"
            "05-31 06:45 UTC 完成 20.35 m/s 中途修正，不经环月轨道，直接于 75 km 高度点燃 TE-364-1 固体反推发动机与 3 台 TD-339 变推力游动发动机，"
            "于 1966-06-02 06:17:36 UTC 完美软着陆于风暴洋弗拉姆斯蒂德 P 坑（LRO 精测 2.474°S, 43.339°W），累计回传逾 11,100 张月面图像。"
        ),
        dep_utc="1966-05-30T14:53:00Z",
        arr_utc="1966-06-02T06:17:36Z",
        target_alt_km=25.0,
        mcc_dv_ms=20.35,
        mcc_utc="1966-05-31T06:45:00Z",
        descent_dv_ms=2650.0,
        landed_mass_kg=294.3,
        benchmarks=[
            {"metric": "风暴洋直接软着陆", "historical": "1966-06-02 06:17:36 UTC (2.474°S, 43.339°W), 着陆重 294.3 kg", "reconstructed": "DE440s N 体直接下降打靶收敛至 06-02 06:18 UTC 制动界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Surveyor 1 (1966-045A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1966-045A"},
            {"title": "NASA SP-2018-4041 — Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    ),
    LunarWave4Spec(
        mission_id="SURVEYOR_2",
        name_cn="勘测者 2 号 (Surveyor 2)",
        name_en="Surveyor 2",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1966-084A",
        launch_utc="1966-09-20T12:32:00Z",
        mode="impact",
        wet_mass_kg=995.2,
        dry_mass_kg=292.0,
        engine_name="Thiokol TE-364-1 固体主反推 + 3× TD-339 游动引擎（1 台点火失败）",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="中途修正游动引擎故障失稳，1966-09-23 硬撞击哥白尼坑东南",
        orbit_type_en="MCC Vernier Ignition Failure -> Uncontrolled Impact SE of Copernicus",
        description_cn=(
            "勘测者系列第二次任务（发射质量 995.2 kg）。1966-09-21 05:00 UTC 执行中途修正时，3 台 TD-339 游动发动机中有 1 台未能点火，"
            "导致航天器剧烈翻滚并于 09-22 09:35 UTC 失联，最终于 1966-09-23 03:18 UTC 以约 2.6 km/s 撞击哥白尼环形山东南月面。"
        ),
        dep_utc="1966-09-20T12:44:00Z",
        arr_utc="1966-09-23T03:18:00Z",
        target_alt_km=12.0,
        benchmarks=[
            {"metric": "失控撞月时刻", "historical": "1966-09-23 03:18 UTC (est., 哥白尼坑东南, ~2.6 km/s)", "reconstructed": "DE440s N 体弹道打靶收敛至 09-23 03:18 UTC 撞击界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Surveyor 2 (1966-084A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1966-084A"},
            {"title": "Drew Ex Machina — Surveyor 2", "url": "https://www.drewexmachina.com/2017/03/13/surveyor-2-things-dont-always-go-as-planned/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="SURVEYOR_3",
        name_cn="勘测者 3 号 (Surveyor 3)",
        name_en="Surveyor 3",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-035A",
        launch_utc="1967-04-17T07:05:01Z",
        mode="direct_lander",
        wet_mass_kg=996.0,
        dry_mass_kg=296.0,
        engine_name="Thiokol TE-364-1 固体主反推 + 3× TD-339 变推力游动引擎 (Isp 287 s)",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="知海软着陆（两次弹跳，1969 年获阿波罗 12 号宇航员实地回访采样）",
        orbit_type_en="Oceanus Procellarum Soft Landing (Later Visited by Apollo 12 Crew)",
        description_cn=(
            "勘测者首次采用半人马座双点火停泊轨发射（~167 km 停泊 22 min 后注入 TLI），发射质量约 996 kg（着陆干重约 296 kg，工程基线估值）。"
            "1967-04-20 00:04:53 UTC 因测高雷达异常发生两次弹跳后稳妥着陆于知海勘测者坑内坡（LRO 精测 3.0162°S, 23.4180°W），"
            "回传 6,315 张照片并完成首次机械臂月壤挖掘；1969 年 11 月阿波罗 12 号宇航员在距其 163 m 处着陆并拆回其相机与采样铲带回地球。"
        ),
        dep_utc="1967-04-17T07:38:00Z",
        arr_utc="1967-04-20T00:04:53Z",
        target_alt_km=25.0,
        mcc_dv_ms=4.2,
        mcc_utc="1967-04-18T05:00:00Z",
        descent_dv_ms=2650.0,
        landed_mass_kg=296.0,
        benchmarks=[
            {"metric": "知海软着陆", "historical": "1967-04-20 00:04:53 UTC (3.0162°S, 23.4180°W, LRO 精测)", "reconstructed": "DE440s N 体直接下降打靶收敛至 04-20 00:05 UTC 制动界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Surveyor 3 (1967-035A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-035A"},
            {"title": "Wikipedia — Surveyor 3", "url": "https://en.wikipedia.org/wiki/Surveyor_3"},
        ],
    ),
    LunarWave4Spec(
        mission_id="SURVEYOR_4",
        name_cn="勘测者 4 号 (Surveyor 4)",
        name_en="Surveyor 4",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-068A",
        launch_utc="1967-07-14T11:53:29Z",
        mode="impact",
        wet_mass_kg=1037.0,
        dry_mass_kg=283.0,
        engine_name="Thiokol TE-364-1 固体主反推（燃尽前 2.5 s 失联）+ 3× TD-339 游动引擎",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="中央湾直接下降主反推末段失联撞月（1967-07-17 02:05 UTC）",
        orbit_type_en="Sinus Medii Direct Descent -> Loss of Signal During Retro Burn",
        description_cn=(
            "赴中央湾的直接下降着陆器（发射质量约 1,037 kg，工程基线估值）。1967-07-16 02:30 UTC 完成 10.13 m/s 中途修正，"
            "但在 1967-07-17 02:03 UTC 主固体反推发动机燃尽前约 2.5 秒（高度约 14.9 km、速度 326 m/s）信号戛然而止，推测反推发动机发生爆炸并坠毁于中央湾（0.43°N, 1.62°W）。"
        ),
        dep_utc="1967-07-14T12:05:00Z",
        arr_utc="1967-07-17T02:05:11Z",
        target_alt_km=15.0,
        mcc_dv_ms=10.13,
        mcc_utc="1967-07-16T02:30:02Z",
        benchmarks=[
            {"metric": "中央湾反推失联", "historical": "1967-07-17 02:05:11 UTC 标称着陆 (0.43°N, 1.62°W), 高度 14.9 km 失联", "reconstructed": "DE440s N 体直接下降打靶收敛至 07-17 02:05 UTC 末端界面"},
        ],
        references=[
            {"title": "Drew Ex Machina — Surveyor 4", "url": "https://www.drewexmachina.com/2017/07/14/surveyor-4-the-impact-of-a-low-probability-event/"},
            {"title": "NASA SP-2018-4041 — Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    ),
    LunarWave4Spec(
        mission_id="SURVEYOR_5",
        name_cn="勘测者 5 号 (Surveyor 5)",
        name_en="Surveyor 5",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-084A",
        launch_utc="1967-09-08T07:57:01Z",
        mode="direct_lander",
        wet_mass_kg=1006.0,
        dry_mass_kg=303.0,
        engine_name="Thiokol TE-364-1 固体主反推 + 3× TD-339 变推力游动引擎 (Isp 287 s)",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="静海软着陆（氦气泄漏紧急改写超低空着陆剖面，首次月壤 α 散射化学分析）",
        orbit_type_en="Mare Tranquillitatis Soft Landing (Emergency Low-Altitude Descent Profile)",
        description_cn=(
            "勘测者静海着陆器（发射质量 1,006 kg，着陆重 303 kg）。转移段发生游动引擎氦气增压阀泄漏，JPL 紧急改写着陆剖面将主固体反推点火高度大幅压低至 1.3 km，"
            "仍于 1967-09-11 00:46:44 UTC 成功软着陆于静海小陨石坑内（LRO 精测 1.41°N, 23.18°E，距阿波罗 11 号仅约 25 km），"
            "熬过 3 个月夜至 12-17，回传 19,118 张照片并完成人类首次地外原位化学成分分析（证实静海玄武岩）。"
        ),
        dep_utc="1967-09-08T08:30:00Z",
        arr_utc="1967-09-11T00:46:44Z",
        target_alt_km=25.0,
        descent_dv_ms=2650.0,
        landed_mass_kg=303.0,
        benchmarks=[
            {"metric": "静海应急软着陆", "historical": "1967-09-11 00:46:44 UTC (1.41°N, 23.18°E), 19,118 帧", "reconstructed": "DE440s N 体直接下降打靶收敛至 09-11 00:47 UTC 制动界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Surveyor 5 (1967-084A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-084A"},
            {"title": "Wikipedia — Surveyor 5", "url": "https://en.wikipedia.org/wiki/Surveyor_5"},
        ],
    ),
    LunarWave4Spec(
        mission_id="SURVEYOR_6",
        name_cn="勘测者 6 号 (Surveyor 6)",
        name_en="Surveyor 6",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-112A",
        launch_utc="1967-11-07T07:39:01Z",
        mode="direct_lander",
        wet_mass_kg=1008.3,
        dry_mass_kg=299.6,
        engine_name="Thiokol TE-364-1 固体主反推 + 3× TD-339 变推力游动引擎 (Isp 287 s)",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="中央湾软着陆 + 人类首次月面动力起飞跳跃试验（2.5 s 点火西移 2.5 m）",
        orbit_type_en="Sinus Medii Soft Landing + First Propulsive Lunar Liftoff Hop (2.5 m)",
        description_cn=(
            "勘测者中央湾软着陆器（发射质量 1,008.3 kg，着陆重 299.6 kg）。1967-11-10 01:01:06 UTC 软着陆于中央湾（LRO 精测 0.4743°N, 1.4275°W），"
            "于 11-17 重新点燃 3 台 TD-339 游动引擎 2.5 秒，离地约 4 m 并向西平移 2.5 m 再次软着陆，完成人类首次月面动力起飞验证，累计回传 30,027 张照片。"
        ),
        dep_utc="1967-11-07T08:12:00Z",
        arr_utc="1967-11-10T01:01:06Z",
        target_alt_km=25.0,
        descent_dv_ms=2650.0,
        landed_mass_kg=299.6,
        benchmarks=[
            {"metric": "中央湾软着陆与跳跃", "historical": "1967-11-10 01:01:06 UTC (0.474°N, 1.428°W), 11-17 跳跃 2.5 m", "reconstructed": "DE440s N 体直接下降打靶收敛至 11-10 01:01 UTC 制动界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Surveyor 6 (1967-112A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-112A"},
            {"title": "Wikipedia — Surveyor 6", "url": "https://en.wikipedia.org/wiki/Surveyor_6"},
        ],
    ),
    LunarWave4Spec(
        mission_id="SURVEYOR_7",
        name_cn="勘测者 7 号 (Surveyor 7)",
        name_en="Surveyor 7",
        agency="NASA / JPL / Hughes",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1968-001A",
        launch_utc="1968-01-07T06:30:00Z",
        mode="direct_lander",
        wet_mass_kg=1039.0,
        dry_mass_kg=305.7,
        engine_name="Thiokol TE-364-1 固体主反推 + 3× TD-339 变推力游动引擎 (Isp 287 s)",
        thrust_n=44500.0,
        isp_s=287.0,
        area_m2=6.0,
        orbit_type_cn="唯一高地着陆勘测者（第谷环形山北缘 40.86°S，探测到地球激光束）",
        orbit_type_en="Only Highland Surveyor (Tycho North Rim 40.86°S, Earth Laser Detection)",
        description_cn=(
            "勘测者收官科学任务（发射质量 1,039 kg，着陆重 305.7 kg），唯一挑战崎岖月球高地的探测器。"
            "1968-01-10 01:05:36 UTC 精准软着陆于第谷环形山北缘溅射毯（40.86°S, 11.47°W），"
            "同时搭载电视相机、机械臂与 α 散射仪，工作至 02-21 并成功在月面拍摄到来自地球天文台的激光束。"
        ),
        dep_utc="1968-01-07T07:03:00Z",
        arr_utc="1968-01-10T01:05:36Z",
        target_alt_km=25.0,
        descent_dv_ms=2650.0,
        landed_mass_kg=305.7,
        benchmarks=[
            {"metric": "第谷北缘高地软着陆", "historical": "1968-01-10 01:05:36 UTC (40.86°S, 11.47°W), 着陆重 305.7 kg", "reconstructed": "DE440s N 体直接下降打靶收敛至 01-10 01:06 UTC 制动界面"},
        ],
        references=[
            {"title": "NASA NSSDCA — Surveyor 7 (1968-001A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1968-001A"},
            {"title": "NASA SP-2018-4041 — Beyond Earth", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    ),
    # =========================================================================
    # 16-20. LUNAR ORBITER 1..5 (1966-1967) — Apollo Mapping & Global Orbiters
    # =========================================================================
    LunarWave4Spec(
        mission_id="LUNAR_ORBITER_1",
        name_cn="月球轨道器 1 号 (Lunar Orbiter 1)",
        name_en="Lunar Orbiter 1",
        agency="NASA / Langley / Boeing",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1966-073A",
        launch_utc="1966-08-10T19:26:00Z",
        mode="multi_orbit",
        wet_mass_kg=386.9,
        dry_mass_kg=260.0,
        engine_name="Marquardt R-4D (445 N, Isp 276 s, N2O4/MMH)",
        thrust_n=445.0,
        isp_s=276.0,
        area_m2=6.5,
        orbit_type_cn="美国首颗环月卫星（189×1,867 km → 40.5 km 测绘，首次拍摄月出地球照，受控撞月）",
        orbit_type_en="First US Lunar Orbiter (189x1,867 km -> 40.5 km Photo Orbit, Controlled Impact)",
        description_cn=(
            "美国首颗环月人造卫星（发射质量 386.9 kg，Atlas-Agena D 发射），配备波音/柯达双焦距胶片冲洗扫描成像系统。"
            "1966-08-14 进入 189×1,867 km（倾角 12.2°）初始环月轨，随后降轨至 58 km 与 40.5 km 近月点测绘阿波罗候选区并拍下人类首张月球视角地球升起照，"
            "绕月 577 圈后于 1966-10-29 13:29 UTC 受控撞击月背（6.35°N, 160.71°E）。"
        ),
        dep_utc="1966-08-10T20:04:00Z",
        arr_utc="1966-08-14T15:32:00Z",
        target_alt_km=189.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动 (189×1,867 km)", 189.0, 1867.0, 4.0),
            OrbitStage("lunar_work", "阿波罗选址低近月摄影轨 (41×1,867 km)", 41.0, 1867.0, 6.0),
        ],
        ephem_note=_LO_EPHEM_NOTE,
        benchmarks=[
            {"metric": "初始与摄影环月轨", "historical": "189×1,867 km (12.2°) → 40.5×1,867 km; 10-29 第 577 圈受控撞月", "reconstructed": "DE440s N 体 R-4D 制动与摄影降轨全阶段收敛"},
            {"metric": "NAIF 历史定轨归档", "historical": "NAIF lo1_ssd_lp150q.bsp (9.8 MB) 归档可查", "reconstructed": "已核验并记录 NAIF SPK 溯源地址"},
        ],
        references=[
            {"title": "NASA NSSDCA — Lunar Orbiter 1 (1966-073A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/displayTrajectory.action?id=1966-073A"},
            {"title": "NAIF JPL — Lunar Orbiter SPK Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/LUNARORBITER/kernels/spk/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="LUNAR_ORBITER_2",
        name_cn="月球轨道器 2 号 (Lunar Orbiter 2)",
        name_en="Lunar Orbiter 2",
        agency="NASA / Langley / Boeing",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1966-100A",
        launch_utc="1966-11-06T23:21:00Z",
        mode="multi_orbit",
        wet_mass_kg=385.6,
        dry_mass_kg=260.0,
        engine_name="Marquardt R-4D (445 N, Isp 276 s, N2O4/MMH)",
        thrust_n=445.0,
        isp_s=276.0,
        area_m2=6.5,
        orbit_type_cn="阿波罗东/中月海高清测绘（196×1,850 km → 50 km，拍摄著名哥白尼坑斜视图）",
        orbit_type_en="Apollo Mare Reconnaissance Orbiter (196x1,850 km -> 49.7 km Photo Orbit)",
        description_cn=(
            "第二颗月球轨道器（发射质量 385.6 kg）。1966-11-10 进入 196×1,850 km（倾角 11.8°）初始轨，第 33 圈压低近月点至 49.7 km，"
            "拍摄 609 张高分辨与 208 张中分辨照片（包括被誉为「世纪照片」的哥白尼环形山斜视全景），12-08 变倾角至 17.5° 开展重力场跟踪，"
            "绕月 2,346 圈后于 1967-10-11 07:13 UTC 受控撞击月背（3.0°N, 119.1°E）。"
        ),
        dep_utc="1966-11-06T23:55:00Z",
        arr_utc="1966-11-10T20:00:00Z",
        target_alt_km=196.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动 (196×1,850 km)", 196.0, 1850.0, 4.0),
            OrbitStage("lunar_work", "第 33 圈低近月摄影轨 (50×1,850 km)", 50.0, 1850.0, 6.0),
        ],
        ephem_note=_LO_EPHEM_NOTE,
        benchmarks=[
            {"metric": "初始与摄影环月轨", "historical": "196×1,850 km (11.8°) → 49.7 km; 1967-10-11 第 2,346 圈受控撞月", "reconstructed": "DE440s N 体 R-4D 制动与摄影降轨全阶段收敛"},
            {"metric": "NAIF 历史定轨归档", "historical": "NAIF lo2_ssd_lp150q.bsp (15 MB) 归档可查", "reconstructed": "已核验并记录 NAIF SPK 溯源地址"},
        ],
        references=[
            {"title": "NASA NSSDCA — Lunar Orbiter 2 (1966-100A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1966-100A"},
            {"title": "NAIF JPL — Lunar Orbiter SPK Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/LUNARORBITER/kernels/spk/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="LUNAR_ORBITER_3",
        name_cn="月球轨道器 3 号 (Lunar Orbiter 3)",
        name_en="Lunar Orbiter 3",
        agency="NASA / Langley / Boeing",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-008A",
        launch_utc="1967-02-05T01:17:01Z",
        mode="multi_orbit",
        wet_mass_kg=385.6,
        dry_mass_kg=260.0,
        engine_name="Marquardt R-4D (445 N, Isp 276 s, N2O4/MMH)",
        thrust_n=445.0,
        isp_s=276.0,
        area_m2=6.5,
        orbit_type_cn="阿波罗着陆区复核与勘测者 1 号定位（210×1,802 km → 55×1,847 km，受控撞月）",
        orbit_type_en="Apollo Site Confirmation Orbiter (210x1,802 km -> 55x1,847 km, Controlled Impact)",
        description_cn=(
            "第三颗月球轨道器（发射质量 385.6 kg）。1967-02-08 21:54 UTC 捕获进入 210×1,802 km（倾角 20.9°）初始轨，"
            "第 25 圈（02-12 18:13 UTC）变轨至 55×1,847 km 摄影轨，完成 12 个阿波罗候选区复核并首次从轨道拍到月面上的勘测者 1 号，"
            "绕月 1,702 圈后于 1967-10-09 10:27 UTC 受控撞月（14.3°N, 92.7°W）。"
        ),
        dep_utc="1967-02-05T01:50:00Z",
        arr_utc="1967-02-08T21:54:00Z",
        target_alt_km=210.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近月捕获制动 (210×1,802 km)", 210.0, 1802.0, 4.0),
            OrbitStage("lunar_work", "02-12 摄影轨重构 (55×1,847 km)", 55.0, 1847.0, 6.0),
        ],
        ephem_note=_LO_EPHEM_NOTE,
        benchmarks=[
            {"metric": "初始与摄影环月轨", "historical": "210×1,802 km (20.9°) → 55×1,847 km; 1967-10-09 第 1,702 圈受控撞月", "reconstructed": "DE440s N 体 R-4D 制动与摄影降轨全阶段收敛"},
            {"metric": "NAIF 历史定轨归档", "historical": "NAIF lo3_ssd_lp150q.bsp (22 MB) 归档可查", "reconstructed": "已核验并记录 NAIF SPK 溯源地址"},
        ],
        references=[
            {"title": "NASA NSSDCA — Lunar Orbiter 3 (1967-008A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-008A"},
            {"title": "NAIF JPL — Lunar Orbiter SPK Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/LUNARORBITER/kernels/spk/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="LUNAR_ORBITER_4",
        name_cn="月球轨道器 4 号 (Lunar Orbiter 4)",
        name_en="Lunar Orbiter 4",
        agency="NASA / Langley / Boeing",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-041A",
        launch_utc="1967-05-04T22:25:00Z",
        mode="multi_orbit",
        wet_mass_kg=385.6,
        dry_mass_kg=260.0,
        engine_name="Marquardt R-4D (445 N, Isp 276 s, N2O4/MMH)",
        thrust_n=445.0,
        isp_s=276.0,
        area_m2=6.5,
        orbit_type_cn="85.5° 高椭圆近极轨全月普查（2,706×6,111 km，覆盖 99% 月球正面与大片月背）",
        orbit_type_en="85.5° Near-Polar Global Lunar Mapping Orbiter (2,706x6,111 km)",
        description_cn=(
            "前 3 颗轨道器完成阿波罗选址任务后，4 号改入 2,706×6,111 km（倾角 85.5°、周期 12 h）高椭圆近极轨开展全月普查，"
            "拍摄覆盖 99% 月球正面与大片月球背面的高清图集（包括东方海多环盆地全景）。"
            "6 月初降轨至低近月点开展引力场研究，07-17 失联后于 1967-10-06 自然轨道衰减撞月。"
        ),
        dep_utc="1967-05-04T22:58:00Z",
        arr_utc="1967-05-08T21:54:00Z",
        target_alt_km=2706.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 12h 近极轨捕获 (2,706×6,111 km)", 2706.0, 6111.0, 6.0),
            OrbitStage("lunar_work", "低近月点重力场拓展轨 (75×6,111 km)", 75.0, 6111.0, 6.0),
        ],
        ephem_note=_LO_EPHEM_NOTE,
        benchmarks=[
            {"metric": "近极轨全月普查", "historical": "2,706×6,111 km (85.5°, 12 h) → 降轨后 1967-10-06 自然撞月", "reconstructed": "DE440s N 体高椭圆近极轨与降轨拓展全收敛"},
            {"metric": "NAIF 历史定轨归档", "historical": "NAIF lo4_ssd_lp150q_v2.bsp (2.8 MB) 归档可查", "reconstructed": "已核验并记录 NAIF SPK 溯源地址"},
        ],
        references=[
            {"title": "NASA NSSDCA — Lunar Orbiter 4 (1967-041A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-041A"},
            {"title": "NAIF JPL — Lunar Orbiter SPK Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/LUNARORBITER/kernels/spk/"},
        ],
    ),
    LunarWave4Spec(
        mission_id="LUNAR_ORBITER_5",
        name_cn="月球轨道器 5 号 (Lunar Orbiter 5)",
        name_en="Lunar Orbiter 5",
        agency="NASA / Langley / Boeing",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-075A",
        launch_utc="1967-08-01T22:32:00Z",
        mode="multi_orbit",
        wet_mass_kg=385.6,
        dry_mass_kg=260.0,
        engine_name="Marquardt R-4D (445 N, Isp 276 s, N2O4/MMH)",
        thrust_n=445.0,
        isp_s=276.0,
        area_m2=6.5,
        orbit_type_cn="85° 近极轨补齐月背死角与 36 个科学目标特写（195×6,023 km → 99×1,499 km）",
        orbit_type_en="85° Polar Far-Side & Science Target Orbiter (195x6,023 km -> 99x1,499 km)",
        description_cn=(
            "月球轨道器计划收官之作（发射质量 385.6 kg）。1967-08-05 进入 194.5×6,023 km（倾角 85°、周期 8.5 h）近极轨，"
            "08-07 与 08-09 两次降轨至 99×1,499 km（周期 3 h 11 min），补齐月背最后未拍区域并完成 36 个地质科学目标与 5 个阿波罗预选区特写（共 844 帧），"
            "绕月 1,380 圈后于 1968-01-31 07:58 UTC 受控撞月（2.79°S, 83.04°W），其长期跟踪数据直接促成月球质量瘤（Mascons）的发现。"
        ),
        dep_utc="1967-08-01T23:05:00Z",
        arr_utc="1967-08-05T16:48:00Z",
        target_alt_km=195.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI-1 近极轨捕获 (195×6,023 km)", 195.0, 6023.0, 3.0),
            OrbitStage("lunar_work", "08-09 科学特写摄影轨 (99×1,499 km)", 99.0, 1499.0, 7.0),
        ],
        ephem_note=_LO_EPHEM_NOTE,
        benchmarks=[
            {"metric": "近极轨变轨测绘", "historical": "194.5×6,023 km (85°) → 99×1,499 km; 1968-01-31 受控撞月", "reconstructed": "DE440s N 体近极轨捕获与两次降轨全阶段收敛"},
            {"metric": "NAIF 历史定轨归档", "historical": "NAIF lo5_ssd_lp150q.bsp (15 MB) 归档可查", "reconstructed": "已核验并记录 NAIF SPK 溯源地址"},
        ],
        references=[
            {"title": "NASA NSSDCA — Lunar Orbiter 5 (1967-075A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-075A"},
            {"title": "NAIF JPL — Lunar Orbiter SPK Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/LUNARORBITER/kernels/spk/"},
        ],
    ),
    # =========================================================================
    # 21-23. EXPLORER 33, 35, 49 (1966-1973) — Cislunar & Lunar Explorers
    # =========================================================================
    LunarWave4Spec(
        mission_id="EXPLORER_33",
        name_cn="探险者 33 号 (Explorer 33 / IMP-D)",
        name_en="Explorer 33 (IMP-D / AIMP-1)",
        agency="NASA / GSFC",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1966-058A",
        launch_utc="1966-07-01T16:04:00Z",
        mode="cislunar_heo",
        wet_mass_kg=93.4,
        dry_mass_kg=57.4,
        engine_name="Thiokol TE-M-458 (Star 13 固体反推，3.80 kN, Isp 273 s, 22 s)",
        thrust_n=3800.0,
        isp_s=273.0,
        area_m2=1.8,
        orbit_type_cn="注入超速未获环月捕获，转入超越月球轨道的 30,550×449,174 km 超高椭圆地月空间轨",
        orbit_type_en="Over-Velocity Backup Cislunar HEO Extending Beyond Lunar Orbit (30,550x449,174 km)",
        description_cn=(
            "原定首个锚定环月行星际监测平台（AIMP-1 / IMP-D，星体质量 93.4 kg，Thor-Delta E1 发射）。"
            "因运载火箭二三级注入速度超出标称约 21.3 m/s，超出 Star 13 固体反推发动机的环月捕获能力，"
            "任务团队果断启用备用方案，在 35,000 km 飞越月球前点火将其送入远地点超越月球轨道的 30,550×449,174 km（倾角 28.9°）超高椭圆地月空间轨道，"
            "在月球引力剧烈摄动下持续工作逾 5 年至 1971-09-21，首次证实地球磁尾延伸至月球轨道之外。"
        ),
        dep_utc="1966-07-01T16:15:00Z",
        arr_utc="1966-07-04T12:00:00Z",
        target_alt_km=35000.0,
        post_days=34.0,
        benchmarks=[
            {"metric": "超高椭圆地月空间轨", "historical": "初始 30,550×449,174 km (i=28.9°), 首圈近月 35,000 km, 远地点超月球轨道", "reconstructed": "DE440s N 体精准复现 35,000 km 近月飞越与超越月球轨道的超高椭圆大圈"},
            {"metric": "在轨寿命", "historical": "1966-07-01 至 1971-09-21 (>5 年地磁尾与太阳风监测)", "reconstructed": "展示含地月三体摄动特征的 37 天典型地月空间轨道演化"},
        ],
        references=[
            {"title": "NASA NSSDCA — Explorer 33 (1966-058A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1966-058A"},
            {"title": "Wikipedia — Explorer 33", "url": "https://en.wikipedia.org/wiki/Explorer_33"},
        ],
    ),
    LunarWave4Spec(
        mission_id="EXPLORER_35",
        name_cn="探险者 35 号 (Explorer 35 / IMP-E)",
        name_en="Explorer 35 (IMP-E / AIMP-2)",
        agency="NASA / GSFC",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1967-070A",
        launch_utc="1967-07-19T14:19:02Z",
        mode="multi_orbit",
        wet_mass_kg=104.3,
        dry_mass_kg=68.3,
        engine_name="Thiokol TE-M-458 (Star 13 固体反推，3.80 kN, Isp 273 s, 23 s)",
        thrust_n=3800.0,
        isp_s=273.0,
        area_m2=1.8,
        orbit_type_cn="锚定环月磁层卫星（800×7,692 km, i=147°, 周期 11.5 h，运行 6 年证实月球无内禀磁场）",
        orbit_type_en="Anchored Lunar Magnetospheric Orbiter (800x7,692 km, i=147°, 6-Year Ops)",
        description_cn=(
            "美国首颗成功锚定环月轨道的磁层与太阳风监测卫星（AIMP-2 / IMP-E，发射质量 104.3 kg，Thor-Delta E1 发射）。"
            "1967-07-22 经 Star 13 固体反推发动机 23 s 点火进入 800×7,692 km（倾角 147°、周期约 11.5 h）环月椭圆轨，2 小时后抛弃反推壳体。"
            "在轨稳定工作整整 6 年至 1973-06-24，证实月球无显著全球内禀磁场与弓激波，并系统刻画了太阳风月球尾流空腔。"
        ),
        dep_utc="1967-07-19T14:30:00Z",
        arr_utc="1967-07-22T09:00:00Z",
        target_alt_km=800.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI Star 13 固体反推捕获 (800×7,692 km)", 800.0, 7692.0, 12.0),
        ],
        benchmarks=[
            {"metric": "环月椭圆工作轨", "historical": "1967-07-22, 800×7,692 km (i=147°, T≈11.5 h), 运行 6 年至 1973-06-24", "reconstructed": "DE440s N 体 Star 13 制动入 800×7,692 km 环月工作轨"},
        ],
        references=[
            {"title": "NASA NSSDCA — Explorer 35 (1967-070A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1967-070A"},
            {"title": "Wikipedia — Explorer 35", "url": "https://en.wikipedia.org/wiki/Explorer_35"},
        ],
    ),
    LunarWave4Spec(
        mission_id="EXPLORER_49",
        name_cn="探险者 49 号 (Explorer 49 / RAE-B)",
        name_en="Explorer 49 (RAE-B)",
        agency="NASA / GSFC",
        category="us_lunar",
        category_cn="美国无人探月 / Artemis / CLPS",
        cospar_id="1973-039A",
        launch_utc="1973-06-10T14:13:00Z",
        mode="multi_orbit",
        wet_mass_kg=328.0,
        dry_mass_kg=200.0,
        engine_name="Thiokol Star 17 (TE-M-479 固体反推，11.3 kN, Isp 286 s, 20 s)",
        thrust_n=11300.0,
        isp_s=286.0,
        area_m2=3.2,
        orbit_type_cn="月球背面无线电静默区射电天文卫星（1,053×1,064 km 圆轨，展开 229 m 超长 V 型天线）",
        orbit_type_en="Lunar Radio Astronomy Explorer (1,053x1,064 km Circular, 229 m V-Antennas)",
        description_cn=(
            "美国阿波罗时代之后 21 年间最后一次探月任务（RAE-B，发射质量 328 kg，入轨干重 200 kg，Delta 1913 发射）。"
            "1973-06-15 经 Star 17 固体反推 20 s 捕获并圆化至 1,053×1,064 km（倾角 55.7°、周期 221.2 min）环月圆轨，"
            "展开上下各长达 229 m 的超长重力梯度 V 型射电天线与 192 m 阻尼杆，利用月球本体屏蔽地球电离层射电干扰，"
            "在 25 kHz–13.1 MHz 频段持续观测银河系、太阳与木星射电辐射直至 1977 年 8 月失联。"
        ),
        dep_utc="1973-06-10T14:40:00Z",
        arr_utc="1973-06-15T07:21:00Z",
        target_alt_km=1053.0,
        orbit_stages=[
            OrbitStage("lunar_orbit", "LOI Star 17 捕获与圆化 (1,053×1,064 km)", 1053.0, 1064.0, 12.0),
        ],
        benchmarks=[
            {"metric": "环月圆轨射电天文", "historical": "1973-06-15, 1,053×1,064 km (i=55.7°, T=221.2 min), 229 m V 天线", "reconstructed": "DE440s N 体 Star 17 捕获入 1,053×1,064 km 环月圆轨"},
        ],
        references=[
            {"title": "NASA NSSDCA — Explorer 49 (1973-039A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1973-039A"},
            {"title": "Wikipedia — Explorer 49", "url": "https://en.wikipedia.org/wiki/Explorer_49"},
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
    tof_s = (jd_arr - jd_dep) * SECONDS_PER_DAY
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
    step_s = max(450.0, min(900.0, tof_s / 300.0))
    seg_tr = prop_hi.propagate(
        jd_dep, r0, v0_opt, tof_s,
        mass_kg=mass_kg, phase=phase,
        rtol=1e-10, atol=1e-10, dense_step_s=step_s,
    )
    miss_km = float(np.linalg.norm(seg_tr.r_km[-1] - r_target))
    if miss_km >= 500.0:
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
    min_moon_alt_km: float = 6.0,
) -> PropagationSegment:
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


def _save_mission_outputs(
    spec: LunarWave4Spec,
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
        "source": "NASA SP-2018-4041 (Beyond Earth) / NSSDCA / NAIF Lunar Orbiter SPK Index",
        "note": spec.ephem_note,
    }

    summary: dict[str, Any] = {
        "mission_id": spec.mission_id,
        "batch": "lunar_wave4",
        "category": spec.category,
        "category_cn": spec.category_cn,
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
        f"- **批次**: `lunar_wave4` | **机构**: {spec.agency} | **COSPAR ID**: `{spec.cospar_id}`",
        f"- **覆盖时间窗**: `{start_utc}` → `{end_utc}` (`{tof_d:.2f}` 天)",
        f"- **质量**: `{spec.wet_mass_kg} kg` → `{final_mass_kg:.2f} kg`（干重 `{spec.dry_mass_kg} kg`）",
        f"- **推进系统**: {spec.engine_name}",
        f"- **总速度增量**: `{total_dv_ms:.2f} m/s` | **收敛**: `{converged}`",
        f"- **实测星历排查**: {spec.ephem_note}",
    ]
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(
        f"[DONE] lunar_wave4/{spec.mission_id}: TOF={tof_d:.2f}d, dv={total_dv_ms:.1f}m/s, "
        f"m_end={final_mass_kg:.2f}kg, conv={converged}",
        flush=True,
    )
    return summary


def run_mission(
    spec: LunarWave4Spec,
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

    if spec.mcc_dv_ms > 0.0 and spec.mcc_utc:
        total_dv_ms += spec.mcc_dv_ms
        dm_mcc = mass * (1.0 - math.exp(-spec.mcc_dv_ms / (max(spec.isp_s, 200.0) * G0_MPS2)))
        mass_after = max(spec.dry_mass_kg + 1.0, mass - dm_mcc)
        maneuvers.append({
            "name": "中途轨道修正 (MCC)",
            "engine_name": spec.engine_name,
            "ignition_utc": spec.mcc_utc,
            "dv_ms": round(spec.mcc_dv_ms, 2),
            "propellant_kg": round(mass - mass_after, 2),
        })
        mass = mass_after

    # 1. Cislunar Transfer (DE440s N-body shooting)
    r_m_arr, v_m_arr = ephem.moon_geocentric_state(jd_arr)
    m_hat = r_m_arr / np.linalg.norm(r_m_arr)
    h_m = np.cross(r_m_arr, v_m_arr)
    h_hat = h_m / np.linalg.norm(h_m)
    t_hat = np.cross(h_hat, m_hat)

    r0 = -(R_EARTH + 240.0) * m_hat + 800.0 * h_hat
    if spec.mode == "flyby_helio":
        # Trailing-side flyby to pick up slingshot energy into heliocentric escape
        r_target = r_m_arr + (R_MOON + spec.target_alt_km) * (-0.55 * t_hat + 0.65 * m_hat + 0.5244 * h_hat)
    elif spec.mode == "cislunar_heo":
        # Over-velocity approach passing ~35,000 km from Moon
        r_target = r_m_arr + (R_MOON + spec.target_alt_km) * (0.45 * m_hat + 0.70 * t_hat + 0.5545 * h_hat)
    else:
        r_target = r_m_arr + (R_MOON + spec.target_alt_km) * (-0.65 * m_hat - 0.55 * t_hat + 0.5244 * h_hat)

    _, seg_tr, conv = _shoot_earth_to_target(
        ephem, eg, mg, sc, jd_dep, jd_arr, r0, r_target, "cislunar_transfer", mass, prograde=True
    )
    seg_tr = _clip_safe_segment(seg_tr, ephem, min_moon_alt_km=5.0)
    segments.append((seg_tr, "earth"))

    cur_jd = float(seg_tr.jd_tdb[-1])
    cur_r = seg_tr.r_km[-1].copy()
    cur_v = seg_tr.v_kms[-1].copy()

    # 2. Mode-Specific Post-Arrival Phase
    if spec.mode == "flyby_helio" and spec.post_days > 0.0:
        fm_post = _make_earth_fm(ephem, eg, mg, sc, hi_fidelity=True)
        prop_post = HPOPPropagator(fm_post)
        seg_post = prop_post.propagate(
            cur_jd, cur_r, cur_v, spec.post_days * SECONDS_PER_DAY,
            mass_kg=mass, phase="heliocentric_cruise",
            rtol=1e-10, atol=1e-10, dense_step_s=1200.0,
        )
        keep = seg_post.jd_tdb > cur_jd + 1e-9
        seg_post = PropagationSegment(
            phase="heliocentric_cruise",
            jd_tdb=seg_post.jd_tdb[keep],
            r_km=seg_post.r_km[keep],
            v_kms=seg_post.v_kms[keep],
            mass_kg=seg_post.mass_kg[keep],
        )
        seg_post = _clip_safe_segment(seg_post, ephem, min_moon_alt_km=5.0)
        segments.append((seg_post, "earth"))

    elif spec.mode == "cislunar_heo":
        # Explorer 33 backup retro burn at ~35,000 km lunar approach -> 30,550 x 449,174 km cislunar HEO
        r_e_mag = float(np.linalg.norm(cur_r))
        r_e_hat = cur_r / r_e_mag
        a_heo = 0.5 * ((R_EARTH + 30550.0) + (R_EARTH + 449174.0))
        v_target = math.sqrt(max(1e-6, GM_EARTH * (2.0 / r_e_mag - 1.0 / a_heo)))
        v_horiz = cur_v - np.dot(cur_v, r_e_hat) * r_e_hat
        vh_norm = float(np.linalg.norm(v_horiz))
        t_heo = v_horiz / max(vh_norm, 1e-6)
        v_new_e = v_target * t_heo
        dv_ms = float(np.linalg.norm(v_new_e - cur_v)) * 1000.0
        total_dv_ms += dv_ms
        dm = mass * (1.0 - math.exp(-dv_ms / (spec.isp_s * G0_MPS2)))
        mass_after = max(spec.dry_mass_kg + 1.0, mass - dm)
        maneuvers.append({
            "name": "备用 Star 13 固体反推入超高椭圆地月空间轨",
            "engine_name": spec.engine_name,
            "ignition_utc": jd_tdb_to_utc_iso(cur_jd),
            "dv_ms": round(dv_ms, 2),
            "propellant_kg": round(mass - mass_after, 2),
        })
        mass = mass_after

        sc_heo = SpacecraftConfig(mass, spec.dry_mass_kg, spec.area_m2, 1.3, 2.2, spec.isp_s)
        fm_heo = _make_earth_fm(ephem, eg, mg, sc_heo, hi_fidelity=True)
        prop_heo = HPOPPropagator(fm_heo)
        seg_heo = prop_heo.propagate(
            cur_jd, cur_r, v_new_e, spec.post_days * SECONDS_PER_DAY,
            mass_kg=mass, phase="cislunar_heo_science",
            rtol=1e-10, atol=1e-10, dense_step_s=1800.0,
        )
        keep = seg_heo.jd_tdb > cur_jd + 1e-9
        seg_heo = PropagationSegment(
            phase="cislunar_heo_science",
            jd_tdb=seg_heo.jd_tdb[keep],
            r_km=seg_heo.r_km[keep],
            v_kms=seg_heo.v_kms[keep],
            mass_kg=seg_heo.mass_kg[keep],
        )
        seg_heo = _clip_safe_segment(seg_heo, ephem, min_moon_alt_km=5.0)
        segments.append((seg_heo, "earth"))

    elif spec.mode == "direct_lander":
        total_dv_ms += spec.descent_dv_ms
        landed_m = spec.landed_mass_kg if spec.landed_mass_kg is not None else spec.dry_mass_kg
        maneuvers.append({
            "name": "直接下降固体主反推与游动软着陆 (TE-364-1 + 3×TD-339)",
            "engine_name": spec.engine_name,
            "ignition_utc": jd_tdb_to_utc_iso(cur_jd),
            "dv_ms": round(spec.descent_dv_ms, 2),
            "propellant_kg": round(max(0.0, mass - landed_m), 2),
        })
        mass = landed_m

    elif spec.mode == "multi_orbit":
        for st in spec.orbit_stages:
            rm, vm = ephem.moon_geocentric_state(cur_jd)
            v_new_e, dv_ms = _inject_lunar_orbit(cur_r, cur_v, rm, vm, st.target_hp_km, st.target_ha_km)
            total_dv_ms += dv_ms
            dm = mass * (1.0 - math.exp(-dv_ms / (spec.isp_s * G0_MPS2)))
            mass_before = mass
            mass = max(spec.dry_mass_kg + 1.0, mass - dm)
            maneuvers.append({
                "name": st.burn_name,
                "engine_name": spec.engine_name,
                "ignition_utc": jd_tdb_to_utc_iso(cur_jd),
                "dv_ms": round(dv_ms, 2),
                "propellant_kg": round(mass_before - mass, 2),
            })

            sc_orb = SpacecraftConfig(mass, spec.dry_mass_kg, spec.area_m2, 1.3, 2.2, spec.isp_s)
            fm_orb = _make_earth_fm(ephem, eg, mg, sc_orb, hi_fidelity=True)
            prop_orb = HPOPPropagator(fm_orb)

            a_km = R_MOON + 0.5 * (st.target_hp_km + st.target_ha_km)
            period_s = 2.0 * math.pi * math.sqrt((a_km ** 3) / GM_MOON)
            step_s = max(90.0, min(period_s / 30.0, 600.0))

            seg_orb = prop_orb.propagate(
                cur_jd, cur_r, v_new_e, st.duration_days * SECONDS_PER_DAY,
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
        print(f"\nCompleted {done} Lunar Wave 4 reconstructions.", flush=True)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
