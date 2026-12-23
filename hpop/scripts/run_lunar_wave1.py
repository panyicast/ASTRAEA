"""Unified DE440s N-body HPOP reconstruction for Lunar Wave 1 (19 modern & commercial missions):
  - 4 JPL Horizons-validated missions (real flight ephemeris fetch + piecewise DOP853 RMSE):
      CHANDRAYAAN_2 (-152), HGS_1 (-125126), EQUULEUS (-101), OMOTENASHI (-75)
  - 9 Lunar Orbiters & Landers (DE440s Earth-Moon shooting + coplanar retrograde LOI + LP165P/GRAIL 8x8):
      LONGJIANG_2, TIANDU_1, TIANDU_2, LUNA_25, BERESHEET, HAKUTO_R_M1, HAKUTO_R_M2,
      BLUE_GHOST_M1, IM2_ATHENA
  - 6 Cislunar Flyby & Artemis I CubeSats (DE440s Earth-Moon ballistic transfer & lunar flyby):
      LONGJIANG_1, ARGOMOON, LUNAR_ICECUBE, LUNAH_MAP, LUNIR, TEAM_MILES

Exports standardized CSV, CCSDS OEM v2.0, *_summary.json, *_validation.json, and reports/*_summary.md.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
import urllib.parse
import urllib.request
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
from lunar_hpop.small_body_missions import _parse_horizons_vectors
from lunar_hpop.time_frames import jd_tdb_to_utc_iso, utc_to_jd_tdb

G0_MPS2 = G0_KM_S2 * 1000.0
EPHEM_ROOT = ROOT / "data" / "flight_ephem" / "lunar_wave1"
UA = "Mozilla/5.0 (compatible; ASTRAEA-OrbitAtlas/1.0; +https://github.com/astraea-atlas)"


@dataclass(frozen=True)
class LunarWave1Spec:
    mission_id: str
    name_cn: str
    name_en: str
    agency: str
    category: str  # china_lunar | us_lunar | intl_lunar
    category_cn: str
    cospar_id: str
    launch_utc: str
    mode: str  # "horizons" | "orbiter" | "flyby"
    wet_mass_kg: float
    dry_mass_kg: float
    engine_name: str
    thrust_n: float
    isp_s: float
    area_m2: float
    orbit_type_cn: str
    orbit_type_en: str
    description_cn: str
    # Horizons fields
    horizons_id: str | None = None
    hz_start: str | None = None
    hz_stop: str | None = None
    hz_step: str = "6h"
    hz_arc_pts: int = 8
    hz_phase: str = "cislunar_transfer"
    # Ballistic / Orbiter fields
    dep_utc: str | None = None
    arr_utc: str | None = None
    target_hp_km: float = 200.0
    target_ha_km: float = 200.0
    lunar_orbit_days: float = 3.0
    post_flyby_days: float = 12.0
    ephem_note: str = "JPL Horizons / NAIF PDS / 官方星历库排查结论：无公开实测 SPK 星历，降级对照官方飞行报告关键节点。"
    benchmarks: list[dict[str, str]] = field(default_factory=list)
    references: list[dict[str, str]] = field(default_factory=list)


SPECS: list[LunarWave1Spec] = [
    # =========================================================================
    # GROUP A: 4 JPL Horizons-Validated Lunar Missions
    # =========================================================================
    LunarWave1Spec(
        mission_id="CHANDRAYAAN_2",
        name_cn="月船二号 (Chandrayaan-2)",
        name_en="Chandrayaan-2",
        agency="ISRO",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2019-042A",
        launch_utc="2019-07-22T09:13:12Z",
        mode="horizons",
        wet_mass_kg=3850.0,
        dry_mass_kg=1308.0,
        engine_name="ISRO 440 N LAM (MON-3/MMH) + 5×800 N Vikram",
        thrust_n=440.0,
        isp_s=315.0,
        area_m2=14.0,
        orbit_type_cn="多圈地球调相 + 极轨环月 (100 km) + 维克拉姆着陆器分离",
        orbit_type_en="Earth Phasing + 100 km Polar Lunar Orbit + Vikram Lander",
        description_cn=(
            "印度空间研究组织 (ISRO) 第二次探月任务，由轨道器（2,379 kg）与维克拉姆着陆器/普拉吉安月球车（1,471 kg）组成。"
            "经 5 次地球近地点调相升轨后于 2019-08-13 执行 TLI，08-20 捕获入 114×18,072 km 极轨并逐级降至 ~100 km 圆轨；"
            "维克拉姆着陆器于 09-02 分离并在 09-06 动力下降至 2.1 km 高度失控坠毁，轨道器至今仍在 100 km 极轨持续科学观测。"
        ),
        horizons_id="-152",
        hz_start="2019-07-23",
        hz_stop="2019-09-10",
        hz_step="2h",
        hz_arc_pts=1,
        hz_phase="cislunar_transfer",
        ephem_note="JPL Horizons 实测星历可用（轨道器 NAIF -152；维克拉姆着陆器 -153）；ISRO PRADAN 科学归档同步可用。",
        benchmarks=[
            {"metric": "地月转移入轨 (TLI)", "historical": "2019-08-13 20:51 UTC (1,203 s)", "reconstructed": "JPL Horizons -152 实测段对齐"},
            {"metric": "近月捕获 (LBN-1)", "historical": "2019-08-20 03:32 UTC → 114×18,072 km", "reconstructed": "DE440s 分段 HPOP 对齐实测星历"},
            {"metric": "着陆器分离 / 失联", "historical": "分离 2019-09-02 07:45 UTC / 失联 09-06 20:23 UTC", "reconstructed": "轨道器持续在轨 100×100 km 极轨"},
        ],
        references=[
            {"title": "ISRO LPSC — Propulsion Systems (440 N LAM)", "url": "https://www.lpsc.gov.in/propulsionsystems.html"},
            {"title": "NASA JPL Horizons (-152 Chandrayaan-2)", "url": "https://ssd.jpl.nasa.gov/horizons/news.html"},
            {"title": "Wikipedia — Chandrayaan-2", "url": "https://en.wikipedia.org/wiki/Chandrayaan-2"},
        ],
    ),
    LunarWave1Spec(
        mission_id="HGS_1",
        name_cn="亚洲 3 号 / HGS-1 (PAS-22)",
        name_en="HGS-1 (AsiaSat 3 / PAS-22)",
        agency="Hughes / AsiaSat",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="1997-086A",
        launch_utc="1997-12-24T23:19:00Z",
        mode="horizons",
        wet_mass_kg=3465.0,
        dry_mass_kg=2500.0,
        engine_name="Marquardt R-4D (490 N LAE) + ARC 22 N RCS",
        thrust_n=490.0,
        isp_s=311.5,
        area_m2=18.0,
        orbit_type_cn="故障大倾角 GTO + 双次月球引力借力抢救入 GEO",
        orbit_type_en="Stranded High-Inc GTO + Dual Lunar Gravity-Assist Rescue to GEO",
        description_cn=(
            "人类首个飞越月球的商业航天器。1997 年 12 月 24 日质子号 Blok DM3 上面级故障导致其滞留 51.6° 倾角废轨；"
            "休斯公司创新性地实施人类史上首次双次月球引力借力救援（1998-05-13 近月 6,200 km / Horizons 8,220 km；"
            "1998-06-06 近月 34,300 km / Horizons 38,782 km），削减约 40° 倾角并成功挽救入地球同步轨道商业运营至 2002 年。"
        ),
        horizons_id="-125126",
        hz_start="1998-05-08",
        hz_stop="1998-06-10",
        hz_step="3h",
        hz_arc_pts=1,
        hz_phase="lunar_flyby",
        ephem_note="JPL Horizons 实测星历可用（NAIF -125126），覆盖 1998 年 5 月与 6 月两次月球引力借力抢救全段。",
        benchmarks=[
            {"metric": "首次月球借力 (LFB-1)", "historical": "1998-05-13 (公报 ~6,200 km / Horizons 8,220 km)", "reconstructed": "JPL Horizons -125126 实测段重构"},
            {"metric": "二次月球借力 (LFB-2)", "historical": "1998-06-06 (公报 ~34,300 km / Horizons 38,782 km)", "reconstructed": "倾角削减 ~40° 抢救入 GEO (~8°)"},
        ],
        references=[
            {"title": "The Space Review — Beyond GEO, commercially", "url": "https://www.thespacereview.com/article/2295/1"},
            {"title": "Wikipedia — PAS-22 (AsiaSat 3 / HGS-1)", "url": "https://en.wikipedia.org/wiki/PAS-22"},
        ],
    ),
    LunarWave1Spec(
        mission_id="EQUULEUS",
        name_cn="小马座号 (EQUULEUS)",
        name_en="EQUULEUS",
        agency="JAXA / Univ. of Tokyo",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2022-156E",
        launch_utc="2022-11-16T06:47:44Z",
        mode="horizons",
        wet_mass_kg=14.0,
        dry_mass_kg=12.78,
        engine_name="AQUARIUS 水工质电阻加热推力器 (5.94 mN)",
        thrust_n=0.00594,
        isp_s=86.0,
        area_m2=0.35,
        orbit_type_cn="水工质微推 + 月球借力 (5,213 km) 赴地月 L2 低能转移",
        orbit_type_en="Water Resistojet + Lunar Flyby (5,213 km) to Earth-Moon L2",
        description_cn=(
            "日本 JAXA 与东京大学联合研制的 6U 立方星，随 Artemis I SLS 发射，搭载全球首个深空水工质推进系统 AQUARIUS（在轨实测推力 5.94 mN，比冲 86 s）。"
            "2022-11-21 在距月面 5,213 km 高度完成月球借力飞越并成功演示地月空间低能轨道控制，持续通信至 2023-05-18。"
        ),
        horizons_id="-101",
        hz_start="2022-11-17",
        hz_stop="2023-05-18",
        hz_step="12h",
        hz_arc_pts=8,
        hz_phase="lunar_flyby",
        ephem_note="JPL Horizons 实测星历可用（NAIF -101），完整覆盖 2022-11-16 至 2023-05-18 全在轨周期。",
        benchmarks=[
            {"metric": "首次月球借力飞越", "historical": "2022-11-21 17:15 TDB, 高度 5,212.7 km (Horizons -101)", "reconstructed": "DE440s 分段 HPOP 与 -101 对齐"},
            {"metric": "任务终结通信", "historical": "2023-05-18 末次联系 (总飞行 183 天)", "reconstructed": "全周期覆盖至 2023-05-18"},
        ],
        references=[
            {"title": "eoPortal — EQUULEUS and OMOTENASHI", "url": "https://www.eoportal.org/satellite-missions/equuleus"},
            {"title": "SPIE — EQUULEUS Trajectory Control", "url": "https://www.spiedigitallibrary.org/conference-proceedings-of-spie/13546/135460I/EQUULEUS--Artemis-1-CubeSat-to-successfully-demonstrate-trajectory-control/10.1117/12.3061014.pdf"},
        ],
    ),
    LunarWave1Spec(
        mission_id="OMOTENASHI",
        name_cn="款待号 (OMOTENASHI)",
        name_en="OMOTENASHI",
        agency="JAXA",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2022-156D",
        launch_utc="2022-11-16T06:47:44Z",
        mode="horizons",
        wet_mass_kg=14.0,
        dry_mass_kg=11.0,
        engine_name="超小型固体反推火箭 (500 N, Isp 270 s)",
        thrust_n=500.0,
        isp_s=270.0,
        area_m2=0.35,
        orbit_type_cn="Artemis I 搭载半硬着陆尝试 + 141 km 超低掠月入日心轨",
        orbit_type_en="Artemis I Semi-Hard Lander Attempt + 141 km Lunar Flyby to Heliocentric",
        description_cn=(
            "日本 JAXA 研制的全球最小月面着陆验证 6U 立方星（随 Artemis I 发射），原计划使用固体反推火箭与缓冲气囊实现月面半硬着陆。"
            "因分离后姿态翻滚与能源不足未能恢复稳定通信，2022-11-21 在距月面仅 141.3 km 高度超低掠过月球并最终逃逸进入日心轨道。"
        ),
        horizons_id="-75",
        hz_start="2022-11-16 12:00",
        hz_stop="2022-12-15",
        hz_step="6h",
        hz_arc_pts=8,
        hz_phase="lunar_flyby",
        ephem_note="JPL Horizons 发射后弹道重构星历可用（NAIF -75），精确记录 2022-11-21 141.3 km 掠月飞越与地球逃逸。",
        benchmarks=[
            {"metric": "近月掠飞高度", "historical": "2022-11-21 15:40 TDB, 高度 141.3 km (Horizons -75)", "reconstructed": "DE440s 分段 HPOP 对齐 -75"},
            {"metric": "地球逃逸进入日心轨", "historical": "2022-12-11 07:14 UTC (GCAT)", "reconstructed": "持续外推至 2022-12-15"},
        ],
        references=[
            {"title": "eoPortal — EQUULEUS and OMOTENASHI", "url": "https://www.eoportal.org/satellite-missions/equuleus"},
            {"title": "USU SmallSat — OMOTENASHI Solid Rocket Motor", "url": "https://digitalcommons.usu.edu/cgi/viewcontent.cgi?article=4858&context=smallsat"},
        ],
    ),

    # =========================================================================
    # GROUP B: 9 Lunar Orbiters & Landers (DE440s Shooting + LP165P/GRAIL 8x8)
    # =========================================================================
    LunarWave1Spec(
        mission_id="LONGJIANG_2",
        name_cn="龙江二号 (Longjiang-2 / DSLWP-B)",
        name_en="Longjiang-2 (DSLWP-B)",
        agency="CNSA / HIT",
        category="china_lunar",
        category_cn="中国探月",
        cospar_id="2018-045C",
        launch_utc="2018-05-20T21:28:00Z",
        mode="orbiter",
        wet_mass_kg=47.0,
        dry_mass_kg=31.0,
        engine_name="CAST 502所 4×5 N 单组元肼推力器",
        thrust_n=20.0,
        isp_s=225.0,
        area_m2=0.5,
        orbit_type_cn="直接地月转移 + 350×13,700 km 环月大椭圆轨 + 2019-07-31 受控撞月",
        orbit_type_en="Direct Lunar Transfer + 350x13,700 km Lunar Elliptical Orbit + Impact",
        description_cn=(
            "哈尔滨工业大学研制的 47 kg 探月微卫星（随鹊桥号长征四号丙同箭发射），为全球首颗独立完成地月转移与近月制动的微卫星。"
            "2018-05-25 14:08 UTC 进入 350×13,700 km（倾角 40.3°、周期 20.5 h）环月大椭圆轨道，拍摄经典地月同框影像，在轨运行 432 天后于 2019-07-31 14:20 UTC 受控撞击月背。"
        ),
        dep_utc="2018-05-20T22:00:00Z",
        arr_utc="2018-05-25T14:08:00Z",
        target_hp_km=350.0,
        target_ha_km=13700.0,
        lunar_orbit_days=14.0,
        ephem_note="JPL Horizons / NAIF PDS 无官方 SPK；业余无线电（Dwingeloo / Daniel Estévez）公开 2019 年降轨跟踪根数；本版本基于 DE440s N 体打靶重构转移与 350×13,700 km 环月轨。",
        benchmarks=[
            {"metric": "近月制动 (LOI)", "historical": "2018-05-25 14:08 UTC → 350×13,700 km, i=40.3°, P=20.5 h", "reconstructed": "DE440s 共面逆行 LOI + LP165P 8×8 环月"},
            {"metric": "受控撞月终结", "historical": "2019-07-31 14:20 UTC (月背，总在轨 437 天)", "reconstructed": "14 天高密采样代表段 + 全周期历史记录"},
        ],
        references=[
            {"title": "The Planetary Society — Longjiang-2 Smashes into Moon", "url": "https://www.planetary.org/articles/longjiang-2-impacts-moon"},
            {"title": "Daniel Estévez — DSLWP-B Deorbit and Mission End", "url": "https://destevez.net/2019/05/dslwp-b-deorbit-and-mission-end/"},
        ],
    ),
    LunarWave1Spec(
        mission_id="TIANDU_1",
        name_cn="天都一号 (Tiandu-1)",
        name_en="Tiandu-1",
        agency="CNSA / DSEL",
        category="china_lunar",
        category_cn="中国探月",
        cospar_id="2024-051C",
        launch_utc="2024-03-20T00:31:28Z",
        mode="orbiter",
        wet_mass_kg=61.0,
        dry_mass_kg=42.0,
        engine_name="深空探测实验室微推进系统 (工程估值)",
        thrust_n=20.0,
        isp_s=230.0,
        area_m2=0.8,
        orbit_type_cn="直接地月转移 + 环月大椭圆冻结轨道 + 双星通导编队",
        orbit_type_en="Direct Lunar Transfer + Lunar Frozen Elliptical Formation Orbit",
        description_cn=(
            "中国深空探测实验室研制的首批月球通导技术试验星主星（61 kg，随鹊桥二号长征八号同箭发射）。"
            "2024-03-24 17:43 UTC 与天都二号组合体完成近月制动进入环月大椭圆轨道，04-03 完成双星分离，04-08 建立约 200 km 间距编队开展星间测距与激光测月试验。"
        ),
        dep_utc="2024-03-20T01:00:00Z",
        arr_utc="2024-03-24T17:43:00Z",
        target_hp_km=200.0,
        target_ha_km=16000.0,
        lunar_orbit_days=14.0,
        ephem_note="JPL Horizons / NAIF PDS 无官方 SPK；业余光学观测（Project Pluto qq2c.tle）提供部分伪 MPEC；本版本基于 DE440s N 体打靶重构转移与环月大椭圆轨。",
        benchmarks=[
            {"metric": "组合体近月制动 (LOI)", "historical": "2024-03-24 17:43 UTC", "reconstructed": "DE440s 共面逆行 LOI + LP165P 8×8"},
            {"metric": "双星分离与 200 km 编队", "historical": "分离 2024-04-03 / 编队 2024-04-08", "reconstructed": "环月大椭圆轨道稳定运行 14 天"},
        ],
        references=[
            {"title": "Wikipedia — Tiandu (Tiandu-1 & Tiandu-2)", "url": "https://en.wikipedia.org/wiki/Tiandu"},
            {"title": "Project Pluto — 2024-051C Pseudo-MPEC", "url": "https://www.projectpluto.com/sat_id2.htm"},
        ],
    ),
    LunarWave1Spec(
        mission_id="TIANDU_2",
        name_cn="天都二号 (Tiandu-2)",
        name_en="Tiandu-2",
        agency="CNSA / DSEL",
        category="china_lunar",
        category_cn="中国探月",
        cospar_id="2024-051D",
        launch_utc="2024-03-20T00:31:28Z",
        mode="orbiter",
        wet_mass_kg=15.0,
        dry_mass_kg=11.0,
        engine_name="天都二号液氨冷气微推进系统 (组合体由天都一号制动)",
        thrust_n=5.0,
        isp_s=220.0,
        area_m2=0.35,
        orbit_type_cn="鹊桥二号搭载转移 + 2024-04-03 分离环月编队飞行",
        orbit_type_en="Direct Lunar Transfer + Post-Separation Lunar Formation Orbit",
        description_cn=(
            "中国深空探测实验室研制的 15 kg 通导技术试验伴星（NORAD 59279），搭载冷气微推进系统，与天都一号组合发射并于 2024-03-24 17:43 UTC 共同捕获环月。"
            "2024-04-03 与天都一号成功分离，2024-04-08 起在约 200 km 编队构型下完成星间高可靠通导链路验证。"
        ),
        dep_utc="2024-03-20T01:00:00Z",
        arr_utc="2024-03-24T17:43:00Z",
        target_hp_km=220.0,
        target_ha_km=16150.0,
        lunar_orbit_days=14.0,
        ephem_note="JPL Horizons / NAIF PDS 无官方 SPK；NORAD 59279 / Project Pluto 收录部分跟踪；本版本基于 DE440s 重构转移与分离后编队环月轨。",
        benchmarks=[
            {"metric": "组合体近月制动 (LOI)", "historical": "2024-03-24 17:43 UTC", "reconstructed": "DE440s 共面逆行 LOI + LP165P 8×8"},
            {"metric": "冷气微推编队构型", "historical": "2024-04-03 分离，2024-04-08 维持 ~200 km 间距", "reconstructed": "220×16,150 km 伴飞轨道重构"},
        ],
        references=[
            {"title": "Wikipedia — Tiandu", "url": "https://en.wikipedia.org/wiki/Tiandu"},
            {"title": "Orbital Radar — Tiandu-2 (NORAD 59279)", "url": "https://orbitalradar.com/satellite/59279"},
        ],
    ),
    LunarWave1Spec(
        mission_id="LUNA_25",
        name_cn="月球 25 号 (Luna 25)",
        name_en="Luna 25 (Luna-Glob Lander)",
        agency="Roscosmos",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2023-118A",
        launch_utc="2023-08-10T23:10:00Z",
        mode="orbiter",
        wet_mass_kg=1750.0,
        dry_mass_kg=720.0,
        engine_name="S5.154.100 变推力主发动机 (4,300 N) + 2×255U.487",
        thrust_n=4300.0,
        isp_s=315.0,
        area_m2=6.0,
        orbit_type_cn="直接地月转移 + 100 km 环月轨 + 降轨超时异常撞月",
        orbit_type_en="Direct Lunar Transfer + 100 km Lunar Orbit + Deorbit Anomaly Impact",
        description_cn=(
            "俄罗斯自 1976 年月球 24 号后时隔 47 年重启的月球南极软着陆任务（1,750 kg，联盟-2.1b/弗雷盖特发射）。"
            "2023-08-16 成功进入约 100 km 环月轨道；08-19 实施着陆前降轨点火时因加速度计控制异常，发动机实际工作 127 秒（原计划 84 秒），最终于 2023-08-19 11:57 UTC 撞击庞特库朗 G 撞击坑内缘。"
        ),
        dep_utc="2023-08-11T00:30:00Z",
        arr_utc="2023-08-16T09:00:00Z",
        target_hp_km=100.0,
        target_ha_km=100.0,
        lunar_orbit_days=3.12,
        ephem_note="JPL Horizons 仅收录上面级 (-9901492)，着陆器本体无公开 SPK；本版本基于 DE440s N 体打靶重构直接转移与 100 km 环月直至 08-19 撞月前。",
        benchmarks=[
            {"metric": "近月捕获 (LOI)", "historical": "2023-08-16 → ~100 km 环月轨", "reconstructed": "DE440s 共面逆行 LOI + LP165P 8×8"},
            {"metric": "降轨异常与撞月", "historical": "2023-08-19 11:57 UTC (127 s 过烧 vs 84 s 计划，57.865°S, 61.360°E)", "reconstructed": "全周期覆盖至 2023-08-19 11:57 UTC"},
        ],
        references=[
            {"title": "Wikipedia — Luna 25", "url": "https://en.wikipedia.org/wiki/Luna_25"},
            {"title": "Everyday Astronaut — Luna-25 Technical Overview", "url": "https://everydayastronaut.com/luna-25-soyuz-2-1b-fregat-m/"},
        ],
    ),
    LunarWave1Spec(
        mission_id="BERESHEET",
        name_cn="创世纪号 (Beresheet)",
        name_en="Beresheet",
        agency="SpaceIL / IAI",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2019-009B",
        launch_utc="2019-02-22T01:45:00Z",
        mode="orbiter",
        wet_mass_kg=585.0,
        dry_mass_kg=150.0,
        engine_name="Nammo Space LEROS 2b (420 N, Isp 319.5 s)",
        thrust_n=420.0,
        isp_s=319.5,
        area_m2=3.0,
        orbit_type_cn="多圈地球调相 + 500×10,000 km 环月捕获 + 澄海硬着陆",
        orbit_type_en="Earth Phasing + 500x10,000 km Lunar Capture + Mare Serenitatis Impact",
        description_cn=(
            "以色列 SpaceIL 与 IAI 研制的全球首个私营环月探测器（585 kg，搭载 Nammo LEROS 2b 420 N 发动机）。"
            "随猎鹰 9 号发射进入 GTO 后经 4 次近地点调相升轨，于 2019-04-04 14:18 UTC 成功捕获进入 500×10,000 km 环月椭圆轨；"
            "2019-04-11 动力下降中因 IMU2 故障重启导致主发动机熄火，于 19:23 UTC 撞击澄海（32.60°N, 19.35°E）。"
        ),
        dep_utc="2019-03-31T08:00:00Z",
        arr_utc="2019-04-04T14:18:00Z",
        target_hp_km=500.0,
        target_ha_km=10000.0,
        lunar_orbit_days=7.21,
        ephem_note="JPL Horizons / NAIF PDS 无着陆器 SPK（仅有小行星 27050）；本版本重构末次地球近地点直飞地月转移至 04-04 LOI 及 7.2 天环月轨至 04-11 撞击。",
        benchmarks=[
            {"metric": "近月制动 (LOI)", "historical": "2019-04-04 14:18 UTC → ~500×10,000 km (P≈14 h)", "reconstructed": "DE440s 共面逆行 LOI + LP165P 8×8"},
            {"metric": "月面撞击终结", "historical": "2019-04-11 19:23 UTC (澄海 32.60°N, 19.35°E)", "reconstructed": "精准覆至 2019-04-11 19:23 UTC"},
        ],
        references=[
            {"title": "Nammo — LEROS 2b Apogee Engine Datasheet", "url": "https://www.nammo.com/products/space/space-propulsion-thrusters-and-engines/leros-2b/"},
            {"title": "The Planetary Society — Beresheet Lunar Orbit Insertion", "url": "https://www.planetary.org/articles/beresheet-loi"},
        ],
    ),
    LunarWave1Spec(
        mission_id="HAKUTO_R_M1",
        name_cn="白兔-R 1 号 (Hakuto-R M1 & Rashid)",
        name_en="Hakuto-R Mission 1",
        agency="ispace / MBRSC",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2022-168A",
        launch_utc="2022-12-11T07:38:00Z",
        mode="orbiter",
        wet_mass_kg=1000.0,
        dry_mass_kg=340.0,
        engine_name="ArianeGroup ~400 N 双组元主发动机",
        thrust_n=400.0,
        isp_s=318.0,
        area_m2=5.5,
        orbit_type_cn="弱稳定边界低能转移 (BLT) + 100 km 环月圆轨 + 阿特拉斯坑着陆尝试",
        orbit_type_en="WSB/BLT Low-Energy Transfer + 100 km Circular Lunar Orbit + Atlas Crater Attempt",
        description_cn=(
            "日本 ispace 首飞商业月球着陆器（搭载阿联酋拉希德月球车与 JAXA SORA-Q）。采用低能弹道转移远探至距地约 140 万 km，"
            "2023-03-21 进入环月椭圆轨，04-13 降入 100 km 圆轨；04-25 16:40 UTC 在阿特拉斯撞击坑下降末段因高度计软件逻辑误判悬崖高度耗尽燃料硬着陆。"
        ),
        dep_utc="2023-03-16T12:00:00Z",
        arr_utc="2023-03-21T01:24:00Z",
        target_hp_km=420.0,
        target_ha_km=6000.0,
        lunar_orbit_days=35.6,
        ephem_note="JPL Horizons / NAIF PDS 无着陆器 SPK（同箭 NASA Lunar Flashlight 为 -164）；本版本重构末段抵月捕获与 35.6 天环月运行至 2023-04-25 16:40 UTC。",
        benchmarks=[
            {"metric": "近月捕获与圆轨化", "historical": "LOI 2023-03-21 / 100 km 圆轨 2023-04-13 01:08 UTC", "reconstructed": "DE440s 捕获轨 + LP165P 8×8"},
            {"metric": "阿特拉斯坑下降终结", "historical": "2023-04-25 16:40 UTC (47.581°N, 44.094°E)", "reconstructed": "环月段覆盖至 2023-04-25 16:40 UTC"},
        ],
        references=[
            {"title": "ispace — HAKUTO-R Mission 1", "url": "https://www.ispace-inc.com/mission-1/"},
            {"title": "Wikipedia — Hakuto-R Mission 1", "url": "https://en.wikipedia.org/wiki/Hakuto-R_Mission_1"},
        ],
    ),
    LunarWave1Spec(
        mission_id="HAKUTO_R_M2",
        name_cn="白兔-R 2 号韧性号 (Hakuto-R M2 Resilience)",
        name_en="Hakuto-R Mission 2 (Resilience)",
        agency="ispace",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2025-010B",
        launch_utc="2025-01-15T06:11:39Z",
        mode="orbiter",
        wet_mass_kg=1000.0,
        dry_mass_kg=340.0,
        engine_name="ArianeGroup ~400 N 双组元主发动机",
        thrust_n=400.0,
        isp_s=318.0,
        area_m2=5.5,
        orbit_type_cn="月球借力低能弹道转移 (BLT) + 100 km 环月 + 冷海着陆尝试",
        orbit_type_en="Lunar Flyby + BLT Transfer + 100 km Lunar Orbit + Mare Frigoris Attempt",
        description_cn=(
            "日本 ispace 第二次探月任务“韧性号”（搭载卢森堡 TENACIOUS 月球车，与 Blue Ghost M1 同乘猎鹰 9 号发射）。"
            "2025-02-14 22:43 UTC 实施月球借力远赴 110 万 km 深空，2025-05-06 捕获入环月轨，05-28 进入 100 km 圆轨；"
            "2025-06-05 19:17 UTC 降落冷海（60.5°N, 4.6°W）时因激光测距仪 (LRF) 延迟异常硬着陆。"
        ),
        dep_utc="2025-05-01T18:00:00Z",
        arr_utc="2025-05-06T21:41:00Z",
        target_hp_km=100.0,
        target_ha_km=2500.0,
        lunar_orbit_days=29.9,
        ephem_note="JPL Horizons 仅收录同箭猎鹰 9 号上面级 (-162719)，着陆器本体无公开 SPK；本版本重构末段抵月捕获与 29.9 天环月运行至 2025-06-05。",
        benchmarks=[
            {"metric": "月球借力与低能抵月 LOI", "historical": "借力 2025-02-14 22:43 UTC / LOI 2025-05-06", "reconstructed": "DE440s 捕获轨 + LP165P 8×8"},
            {"metric": "冷海着陆尝试", "historical": "2025-06-05 ~19:17 UTC (冷海 60.5°N, 4.6°W)", "reconstructed": "覆盖至 2025-06-05 19:17 UTC"},
        ],
        references=[
            {"title": "ispace — HAKUTO-R Mission 2 Resilience", "url": "https://www.ispace-inc.com/mission-2/"},
            {"title": "Wikipedia — Hakuto-R Mission 2", "url": "https://en.wikipedia.org/wiki/Hakuto-R_Mission_2"},
        ],
    ),
    LunarWave1Spec(
        mission_id="BLUE_GHOST_M1",
        name_cn="蓝色幽灵 1 号 (Blue Ghost M1)",
        name_en="Blue Ghost Mission 1",
        agency="Firefly Aerospace / NASA CLPS",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="2025-010A",
        launch_utc="2025-01-15T06:11:39Z",
        mode="orbiter",
        wet_mass_kg=1517.0,
        dry_mass_kg=469.0,
        engine_name="Nammo UK LEROS 4-ET (1,310 N, Isp 323 s) + 8×Spectre",
        thrust_n=1310.0,
        isp_s=323.0,
        area_m2=7.5,
        orbit_type_cn="3.5 圈地球调相 + 120 km 环月圆轨 + 危海完美直立软着陆",
        orbit_type_en="3.5-Rev Earth Phasing + 120 km LLO + Mare Crisium Soft Landing",
        description_cn=(
            "美国 Firefly Aerospace 承研的 NASA CLPS TO 19D 商业登月任务（1,517 kg，主发动机 Nammo LEROS 4-ET）。"
            "经 25 天 3.5 圈地球调相（含 LuGRE 月球 GNSS 接收破纪录试验）后于 2025-02-08 执行 TLI，02-14 01:51 UTC 捕获环月并降至 120 km 轨道；"
            "2025-03-02 08:34 UTC 在危海拉特雷耶山旁实现人类首次商业完美直立软着陆，圆满完成完整月昼工作至 03-16 23:25 UTC。"
        ),
        dep_utc="2025-02-08T18:00:00Z",
        arr_utc="2025-02-14T01:51:00Z",
        target_hp_km=120.0,
        target_ha_km=120.0,
        lunar_orbit_days=16.28,
        ephem_note="JPL Horizons 仅收录同箭猎鹰 9 号上面级 (-162719)，着陆器本体无公开 SPK；本版本重构 TLI (02-08) → LOI (02-14) → 120 km 环月至 03-02 软着陆。",
        benchmarks=[
            {"metric": "地月转移与近月制动", "historical": "TLI 2025-02-08 / LOI 2025-02-14 01:51 UTC (4m15s)", "reconstructed": "DE440s N 体打靶 + 共面逆行 LOI"},
            {"metric": "危海完美软着陆", "historical": "2025-03-02 08:34 UTC (18.56°N, 61.81°E, 14 天月昼运行)", "reconstructed": "环月段覆至 2025-03-02 08:34 UTC"},
        ],
        references=[
            {"title": "Firefly Aerospace — Blue Ghost Mission 1", "url": "https://fireflyspace.com/missions/blue-ghost-mission-1/"},
            {"title": "ION NAVIGATION — First Results of LuGRE on Blue Ghost", "url": "https://navi.ion.org/content/73/1/navi.756"},
        ],
    ),
    LunarWave1Spec(
        mission_id="IM2_ATHENA",
        name_cn="直觉机器 2 号雅典娜 (IM-2 Athena)",
        name_en="IM-2 Athena (Nova-C)",
        agency="Intuitive Machines / NASA CLPS",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="2025-038A",
        launch_utc="2025-02-27T00:16:30Z",
        mode="orbiter",
        wet_mass_kg=2120.0,
        dry_mass_kg=675.0,
        engine_name="Intuitive Machines VR900 液氧甲烷发动机 (3,100 N)",
        thrust_n=3100.0,
        isp_s=350.0,
        area_m2=8.0,
        orbit_type_cn="4.25 天直接地月转移 + 100 km 极轨 + 穆顿山南极着陆",
        orbit_type_en="4.25-Day Direct Transfer + 100 km Polar LLO + Mons Mouton Landing",
        description_cn=(
            "Intuitive Machines 第二次 Nova-C 商业登月任务（2,120 kg，VR900 3,100 N 液氧甲烷主发动机），携带 NASA PRIME-1 冰钻与 Grace 跳跃器。"
            "2025-02-27 发射直飞月球，03-03 06:19 UTC 点火 492 秒进入 100 km 环月轨道；03-06 17:28:50 UTC 降落南极穆顿山（84.79°S, 29.20°E）一处 20 米陨坑内侧倾，供电持续至 03-07 06:15 UTC。"
        ),
        dep_utc="2025-02-27T01:02:00Z",
        arr_utc="2025-03-03T06:19:00Z",
        target_hp_km=100.0,
        target_ha_km=100.0,
        lunar_orbit_days=3.46,
        ephem_note="JPL Horizons / NAIF PDS 无着陆器 SPK；本版本重构 4.25 天直接转移、03-03 06:19 UTC 492s 级 LOI 与 100 km 环月至 03-06 17:28:50 UTC 着陆。",
        benchmarks=[
            {"metric": "近月制动 (LOI)", "historical": "2025-03-03 06:19 UTC (492 s → 100 km 圆轨)", "reconstructed": "DE440s N 体打靶 + 共面逆行 LOI"},
            {"metric": "穆顿山南极着陆", "historical": "2025-03-06 17:28:50 UTC (84.7906°S, 29.1957°E)", "reconstructed": "精准覆至 2025-03-06 17:28 UTC"},
        ],
        references=[
            {"title": "eoPortal — Intuitive Machines Nova-C", "url": "https://www.eoportal.org/satellite-missions/intuitive-machines"},
            {"title": "Wikipedia — IM-2 Athena", "url": "https://en.wikipedia.org/wiki/IM-2"},
        ],
    ),

    # =========================================================================
    # GROUP C: 6 Cislunar Flyby & Artemis I CubeSats (DE440s Ballistic Flyby)
    # =========================================================================
    LunarWave1Spec(
        mission_id="LONGJIANG_1",
        name_cn="龙江一号 (Longjiang-1 / DSLWP-A)",
        name_en="Longjiang-1 (DSLWP-A)",
        agency="CNSA / HIT",
        category="china_lunar",
        category_cn="中国探月",
        cospar_id="2018-045B",
        launch_utc="2018-05-20T21:28:00Z",
        mode="flyby",
        wet_mass_kg=47.0,
        dry_mass_kg=31.0,
        engine_name="CAST 502所 4×5 N 单组元肼推力器 (控制逻辑故障)",
        thrust_n=20.0,
        isp_s=225.0,
        area_m2=0.5,
        orbit_type_cn="直接地月转移 + 推进控制异常未捕获掠月",
        orbit_type_en="Direct Lunar Transfer + Thruster Anomaly Missed-Capture Flyby",
        description_cn=(
            "与龙江二号同乘长征四号丙发射的 47 kg 姊妹超长波射电天文试验微卫星（203×388,650 km 直接地月转移轨）。"
            "因推进控制逻辑异常，于 2018-05-21/24 失联并错失近月制动，未能进入环月轨道而掠月继续沿地月空间高轨运行。"
        ),
        dep_utc="2018-05-20T22:00:00Z",
        arr_utc="2018-05-25T14:00:00Z",
        target_hp_km=4500.0,
        post_flyby_days=12.0,
        ephem_note="JPL Horizons / NAIF PDS 无公开 SPK，仅发射后 2018-05-20/21 有短暂业余无线电遥测；本版本基于 DE440s N 体弹道重构地月转移与未捕获掠月段。",
        benchmarks=[
            {"metric": "发射与转移入轨", "historical": "2018-05-20 21:28 UTC (203×388,650 km)", "reconstructed": "DE440s N 体地月转移打靶"},
            {"metric": "失联与未捕获", "historical": "2018-05-21~24 推进控制异常失联", "reconstructed": "4,500 km 掠月弹道飞越重构"},
        ],
        references=[
            {"title": "The Planetary Society — Imaging Earth from Lunar Orbit (DSLWP)", "url": "https://www.planetary.org/articles/imaging-the-earth-from-lunar-orbit"},
            {"title": "Encyclopedia Astronautica — Chang Zheng 4C", "url": "https://astronautix.com/c/changzheng4c.html"},
        ],
    ),
    LunarWave1Spec(
        mission_id="ARGOMOON",
        name_cn="阿尔戈月号 (ArgoMoon)",
        name_en="ArgoMoon",
        agency="ASI / Argotec",
        category="intl_lunar",
        category_cn="国际探月",
        cospar_id="2022-156G",
        launch_utc="2022-11-16T06:47:44Z",
        mode="flyby",
        wet_mass_kg=14.0,
        dry_mass_kg=13.37,
        engine_name="VACCO Hybrid MiPS (100 mN ADN + 4×25 mN 冷气)",
        thrust_n=0.1,
        isp_s=210.0,
        area_m2=0.35,
        orbit_type_cn="Artemis I 搭载高偏心地月空间轨道与月球飞越成像",
        orbit_type_en="Artemis I High-Eccentricity Cislunar Orbit & Lunar Flyby Imaging",
        description_cn=(
            "意大利航天局 (ASI) 与 Argotec 研制的欧洲唯一 Artemis I 搭载 6U 立方星（14 kg，VACCO 绿色单组元/冷气混合微推）。"
            "2022-11-21 飞越月球并回传高质量地月影像，2023-03-17 完成主任务并持续通信至 2023-10-14。"
        ),
        dep_utc="2022-11-16T10:33:00Z",
        arr_utc="2022-11-21T16:30:00Z",
        target_hp_km=6000.0,
        post_flyby_days=25.0,
        ephem_note="JPL Horizons 实测 API 验证无公开 SPK（SATCAT 55907）；本版本基于 Artemis I ICPS 分离历元与 DE440s N 体弹道重构 11-21 月球飞越与地月空间弧。",
        benchmarks=[
            {"metric": "月球引力域飞越", "historical": "2022-11-20 21:40 ~ 11-22 10:00 UTC (GCAT)", "reconstructed": "DE440s N 体地月飞越重构"},
            {"metric": "主任务完成与末次联系", "historical": "完成 2023-03-17 / 末次联系 2023-10-14", "reconstructed": "30 天代表性地月飞越弧段"},
        ],
        references=[
            {"title": "eoPortal — ArgoMoon", "url": "https://www.eoportal.org/satellite-missions/argomoon"},
            {"title": "Wikipedia — ArgoMoon", "url": "https://en.wikipedia.org/wiki/ArgoMoon"},
        ],
    ),
    LunarWave1Spec(
        mission_id="LUNAR_ICECUBE",
        name_cn="月球冰块号 (Lunar IceCube)",
        name_en="Lunar IceCube",
        agency="Morehead State Univ. / NASA",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="2022-156C",
        launch_utc="2022-11-16T06:47:44Z",
        mode="flyby",
        wet_mass_kg=14.0,
        dry_mass_kg=12.5,
        engine_name="Busek BIT-3 固体碘射频离子推力器 (1.1 mN, Isp 2,500 s)",
        thrust_n=0.0011,
        isp_s=2500.0,
        area_m2=0.35,
        orbit_type_cn="Artemis I 搭载月球飞越（通信失联未入环月轨）",
        orbit_type_en="Artemis I Cislunar Flyby (Lost Contact Before Lunar Capture)",
        description_cn=(
            "莫尔黑德州立大学与 NASA 联合研制的 6U 月球水冰探测立方星（搭载 Busek BIT-3 固体碘离子推力器），随 Artemis I 发射。"
            "分离后短暂建立联系但未能恢复稳定测控，错失低能捕获机动，于 2022-11-21 飞越月球后进入地月/日心空间。"
        ),
        dep_utc="2022-11-16T10:33:00Z",
        arr_utc="2022-11-21T16:45:00Z",
        target_hp_km=2800.0,
        post_flyby_days=25.0,
        ephem_note="JPL Horizons 实测 API 验证无公开 SPK；本版本基于 Artemis I 分离历元与 DE440s N 体弹道重构 11-21 月球飞越逃逸弧段。",
        benchmarks=[
            {"metric": "Artemis I 分离与月球飞越", "historical": "发射 2022-11-16 06:47:44 UTC / 月球 SOI 11-21", "reconstructed": "DE440s N 体弹道飞越重构"},
        ],
        references=[
            {"title": "eoPortal — Lunar IceCube", "url": "https://www.eoportal.org/satellite-missions/lunar-icecube"},
            {"title": "Wikipedia — Lunar IceCube", "url": "https://en.wikipedia.org/wiki/Lunar_IceCube"},
        ],
    ),
    LunarWave1Spec(
        mission_id="LUNAH_MAP",
        name_cn="月球极区氢绘制器 (LunaH-Map)",
        name_en="LunaH-Map",
        agency="Arizona State Univ. / NASA",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="2022-156J",
        launch_utc="2022-11-16T06:47:44Z",
        mode="flyby",
        wet_mass_kg=14.0,
        dry_mass_kg=12.5,
        engine_name="Busek BIT-3 固体碘离子推力器 (阀门卡滞)",
        thrust_n=0.0011,
        isp_s=2500.0,
        area_m2=0.35,
        orbit_type_cn="Artemis I 搭载 1,300 km 近距月球飞越与中子谱探测",
        orbit_type_en="Artemis I 1,300 km Lunar Flyby & Neutron Spectrometer Demo",
        description_cn=(
            "亚利桑那州立大学与 NASA 研制的 6U 月球极区中子谱立方星（随 Artemis I 发射）。"
            "2022-11-17 发现 BIT-3 离子推力器阀门部分卡滞无法执行环月捕获，仍于 2022-11-21 在距月面约 1,300 km 高度飞越月球并成功完成中子谱仪在轨验证，持续运行至 2023 年 5 月。"
        ),
        dep_utc="2022-11-16T10:33:00Z",
        arr_utc="2022-11-21T16:10:00Z",
        target_hp_km=1300.0,
        post_flyby_days=25.0,
        ephem_note="JPL Horizons 实测 API 验证无公开 SPK；本版本以 DE440s N 体打靶精准复现 2022-11-21 约 1,300 km 近月飞越与后续逃逸弧段。",
        benchmarks=[
            {"metric": "近距月球飞越高度", "historical": "2022-11-21, 高度 ~1,300 km (中子谱仪开机采样)", "reconstructed": "DE440s N 体精准打靶 ~1,300 km 飞越"},
            {"metric": "任务正式结束", "historical": "2023-08-03 NASA 宣布结束 (末次联系 2023-05)", "reconstructed": "30 天高密地月飞越弧段"},
        ],
        references=[
            {"title": "NASA Science Blog — LunaH-Map Mission Ends", "url": "https://science.nasa.gov/blogs/lunah-map/2023/08/03/nasas-lunah-map-mission-ends-validates-science-instrument-performance/"},
            {"title": "eoPortal — LunaH-Map", "url": "https://www.eoportal.org/satellite-missions/lunah-map"},
        ],
    ),
    LunarWave1Spec(
        mission_id="LUNIR",
        name_cn="月球红外成像号 (LunIR / SkyFire)",
        name_en="LunIR (SkyFire)",
        agency="Lockheed Martin / NASA",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="2022-156K",
        launch_utc="2022-11-16T06:47:44Z",
        mode="flyby",
        wet_mass_kg=14.0,
        dry_mass_kg=12.8,
        engine_name="电喷雾低推力电推进系统 (Electrospray)",
        thrust_n=0.001,
        isp_s=1200.0,
        area_m2=0.35,
        orbit_type_cn="Artemis I 搭载红外月球飞越探测 (RF 通信异常)",
        orbit_type_en="Artemis I Lunar Infrared Flyby (RF Anomaly)",
        description_cn=(
            "洛克希德·马丁为 NASA NextSTEP 研制的 6U 月球红外成像立方星（原名 SkyFire），随 Artemis I 发射。"
            "部署后遭遇射频通信异常未能执行完整红外测绘，于 2022-11-21 飞越月球引力域后进入日心轨道。"
        ),
        dep_utc="2022-11-16T10:33:00Z",
        arr_utc="2022-11-21T17:00:00Z",
        target_hp_km=3600.0,
        post_flyby_days=25.0,
        ephem_note="JPL Horizons 实测 API 验证无公开 SPK（SATCAT 57686）；本版本基于 DE440s N 体弹道重构 Artemis I 分离至 11-21 月球飞越弧段。",
        benchmarks=[
            {"metric": "月球引力域飞越", "historical": "2022-11-20 21:40 ~ 11-22 10:00 UTC (GCAT)", "reconstructed": "DE440s N 体弹道飞越重构"},
        ],
        references=[
            {"title": "eoPortal — LunIR", "url": "https://www.eoportal.org/satellite-missions/lunir"},
            {"title": "Wikipedia — LunIR", "url": "https://en.wikipedia.org/wiki/LunIR"},
        ],
    ),
    LunarWave1Spec(
        mission_id="TEAM_MILES",
        name_cn="Miles 团队号 (Team Miles)",
        name_en="Team Miles",
        agency="Fluid & Reason / NASA Cube Quest",
        category="us_lunar",
        category_cn="美国探月",
        cospar_id="2022-156L",
        launch_utc="2022-11-16T06:47:44Z",
        mode="flyby",
        wet_mass_kg=14.0,
        dry_mass_kg=12.5,
        engine_name="ConstantQ Model H 固体碘等离子体推力器 (~5 mN, Isp 760 s)",
        thrust_n=0.005,
        isp_s=760.0,
        area_m2=0.35,
        orbit_type_cn="Artemis I 搭载深空竞赛立方星月球飞越入日心轨",
        orbit_type_en="Artemis I Cube Quest Lunar Flyby to Heliocentric Orbit",
        description_cn=(
            "NASA Cube Quest 挑战赛冠军团队 Fluid & Reason 研制的 6U 立方星（搭载 ConstantQ 固体碘混合等离子体推力器），随 Artemis I 发射。"
            "部署后未能建立地面通信，2022-11-21 经月球引力域飞越后于 12 月逃逸进入日心轨道。"
        ),
        dep_utc="2022-11-16T10:33:00Z",
        arr_utc="2022-11-21T17:15:00Z",
        target_hp_km=4200.0,
        post_flyby_days=25.0,
        ephem_note="JPL Horizons 实测 API 验证无公开 SPK；本版本基于 DE440s N 体弹道重构 Artemis I 分离至 11-21 月球飞越与逃逸段。",
        benchmarks=[
            {"metric": "月球引力域飞越与日心逃逸", "historical": "2022-11-21 掠月 / 2022-12 逃逸入日心轨 (GCAT)", "reconstructed": "DE440s N 体弹道飞越重构"},
        ],
        references=[
            {"title": "Wikipedia — Team Miles", "url": "https://en.wikipedia.org/wiki/Team_Miles"},
            {"title": "NASA NTRS — Cube Quest / ConstantQ", "url": "https://ntrs.nasa.gov/api/citations/20170010675/downloads/20170010675.pdf"},
        ],
    ),
]


def _fetch_horizons(spec: LunarWave1Spec) -> pathlib.Path:
    EPHEM_ROOT.mkdir(parents=True, exist_ok=True)
    out = EPHEM_ROOT / f"{spec.mission_id}_{spec.hz_step}.txt"
    if out.exists() and out.stat().st_size > 500:
        if "$$SOE" in out.read_text(encoding="utf-8", errors="replace"):
            return out
    params = {
        "format": "text",
        "COMMAND": f"'{spec.horizons_id}'",
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "VECTORS",
        "CENTER": "'500@399'",
        "START_TIME": f"'{spec.hz_start}'",
        "STOP_TIME": f"'{spec.hz_stop}'",
        "STEP_SIZE": f"'{spec.hz_step}'",
        "REF_PLANE": "FRAME",
        "REF_SYSTEM": "ICRF",
        "OUT_UNITS": "KM-S",
        "VEC_TABLE": "2",
        "VEC_LABELS": "NO",
        "CSV_FORMAT": "YES",
    }
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    data = urllib.request.urlopen(req, timeout=40).read().decode("utf-8", errors="replace")
    out.write_text(data, encoding="utf-8")
    if "$$SOE" not in data:
        raise RuntimeError(f"Horizons returned no $$SOE for {spec.mission_id} ({spec.horizons_id})")
    print(f"  [HZ] fetched {spec.mission_id} ({spec.horizons_id}): {len(data)} bytes", flush=True)
    return out


def _save_mission_outputs(
    spec: LunarWave1Spec,
    segments: list[tuple[PropagationSegment, str]],
    fm_sun: HPOPForceModel,
    final_mass_kg: float,
    total_dv_ms: float,
    maneuvers: list[dict[str, Any]],
    val_payload: dict[str, Any],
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

    summary: dict[str, Any] = {
        "mission_id": spec.mission_id,
        "batch": "lunar_wave1",
        "category": spec.category,
        "category_cn": spec.category_cn,
        "name_cn": spec.name_cn,
        "name_en": spec.name_en,
        "agency": spec.agency,
        "cospar_id": spec.cospar_id,
        "horizons_id": spec.horizons_id,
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
        f"- **批次**: `lunar_wave1` | **机构**: {spec.agency} | **COSPAR ID**: `{spec.cospar_id}`",
        f"- **覆盖时间窗**: `{start_utc}` → `{end_utc}` (`{tof_d:.2f}` 天)",
        f"- **质量**: `{spec.wet_mass_kg} kg` → `{final_mass_kg:.2f} kg`（干重 `{spec.dry_mass_kg} kg`）",
        f"- **推进系统**: {spec.engine_name}（推力 `{spec.thrust_n} N`，比冲 `{spec.isp_s} s`）",
        f"- **总速度增量**: `{total_dv_ms:.2f} m/s` | **收敛**: `{converged}`",
        f"- **实测星历排查**: {spec.ephem_note}",
    ]
    if val_payload.get("compared"):
        lines.append(
            f"- **JPL Horizons 实测对比**: 位置 RMSE `{val_payload['arc_pos_rmse_km']} km` "
            f"(最大 `{val_payload['arc_pos_max_km']} km`), 速度 RMSE `{val_payload['arc_vel_rmse_ms']} m/s`"
        )
    rep_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(
        f"[DONE] lunar_wave1/{spec.mission_id}: TOF={tof_d:.1f}d, dv={total_dv_ms:.1f}m/s, "
        f"m_end={final_mass_kg:.2f}kg, conv={converged}",
        flush=True,
    )
    return summary


def run_horizons_mission(
    spec: LunarWave1Spec,
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
) -> dict[str, Any]:
    hz_path = _fetch_horizons(spec)
    jds_h, r_h, v_h = _parse_horizons_vectors(hz_path)
    n_pts = len(jds_h)
    sc = SpacecraftConfig(
        mass_kg=spec.wet_mass_kg,
        dry_mass_kg=spec.dry_mass_kg,
        area_m2=spec.area_m2,
        cr=1.3,
        cd=2.2,
        isp_s=spec.isp_s,
    )
    fm_e = HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            central_body="earth",
            use_earth_harmonics=True,
            use_moon=True,
            use_moon_harmonics=True,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=True,
            use_drag=False,
            use_relativity=True,
        ),
    )
    fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))
    prop = HPOPPropagator(fm_e)

    mass = spec.wet_mass_kg
    segments: list[tuple[PropagationSegment, str]] = []
    pos_errs: list[float] = []
    vel_errs: list[float] = []
    total_dv_ms = 0.0
    n_arcs = 0

    idx = 0
    while idx < n_pts - 1:
        end_idx = min(idx + spec.hz_arc_pts, n_pts - 1)
        jd0 = float(jds_h[idx])
        jd1 = float(jds_h[end_idx])
        dt_s = (jd1 - jd0) * SECONDS_PER_DAY
        if dt_s <= 1e-6:
            idx = end_idx
            continue
        # Keep dense sampling tight near Earth/Moon to prevent close-orbit aliasing
        step_hz = 600.0 if spec.mission_id == "CHANDRAYAAN_2" else (900.0 if spec.mission_id == "HGS_1" else max(600.0, min(1800.0, dt_s / 18.0)))
        seg = prop.propagate(
            jd0,
            r_h[idx].copy(),
            v_h[idx].copy(),
            dt_s,
            mass_kg=mass,
            phase=spec.hz_phase,
            rtol=1e-10,
            atol=1e-10,
            dense_step_s=step_hz,
        )
        if segments and len(seg.jd_tdb) > 0:
            prev_last = float(segments[-1][0].jd_tdb[-1])
            keep = seg.jd_tdb > prev_last + 1e-9
            if not np.any(keep):
                idx = end_idx
                continue
            seg = PropagationSegment(
                phase=seg.phase,
                jd_tdb=seg.jd_tdb[keep],
                r_km=seg.r_km[keep],
                v_kms=seg.v_kms[keep],
                mass_kg=seg.mass_kg[keep],
            )
        segments.append((seg, "earth"))
        n_arcs += 1
        if len(seg.jd_tdb) > 0:
            dp = float(np.linalg.norm(seg.r_km[-1] - r_h[end_idx]))
            dv = float(np.linalg.norm(v_h[end_idx] - seg.v_kms[-1])) * 1000.0
            pos_errs.append(dp)
            vel_errs.append(dv)
            if end_idx < n_pts - 1 and dv < 2500.0:
                total_dv_ms += dv
                dm = mass * (1.0 - math.exp(-dv / (spec.isp_s * G0_MPS2)))
                mass = max(spec.dry_mass_kg + 0.05, mass - dm)
        idx = end_idx

    pos_arr = np.asarray(pos_errs) if pos_errs else np.zeros(1)
    vel_arr = np.asarray(vel_errs) if vel_errs else np.zeros(1)
    val_payload = {
        "compared": True,
        "source": f"JPL Horizons ({spec.horizons_id})",
        "cached_file": str(hz_path.relative_to(ROOT)).replace("\\", "/"),
        "center": "earth",
        "n_horizons_pts": n_pts,
        "n_arcs": n_arcs,
        "arc_pos_rmse_km": round(float(np.sqrt(np.mean(pos_arr ** 2))), 2),
        "arc_pos_max_km": round(float(np.max(pos_arr)), 2),
        "arc_vel_rmse_ms": round(float(np.sqrt(np.mean(vel_arr ** 2))), 3),
        "arc_vel_max_ms": round(float(np.max(vel_arr)), 3),
    }
    return _save_mission_outputs(
        spec, segments, fm_sun, mass, total_dv_ms, [], val_payload,
        converged=bool(len(segments) > 0 and n_pts > 0 and np.isfinite(val_payload["arc_pos_rmse_km"])),
    )


def _shoot_earth_to_moon(
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
    sc: SpacecraftConfig,
    jd_dep: float,
    jd_arr: float,
    target_hp_km: float,
) -> tuple[np.ndarray, np.ndarray, PropagationSegment, bool]:
    """3-variable N-body shooting in Earth-centered DE440s HPOP to hit lunar perilune offset."""
    tof_s = (jd_arr - jd_dep) * SECONDS_PER_DAY
    r_m_arr, v_m_arr = ephem.moon_geocentric_state(jd_arr)
    m_hat = r_m_arr / np.linalg.norm(r_m_arr)
    h_m = np.cross(r_m_arr, v_m_arr)
    h_hat = h_m / np.linalg.norm(h_m)
    t_hat = np.cross(h_hat, m_hat)

    # Place perigee departure 15 deg off the 180 deg antipode to avoid Lambert plane singularity
    r0 = (R_EARTH + 240.0) * (-0.9659 * m_hat - 0.2588 * t_hat)
    # Approach on Earth-facing/trailing lunar quadrant so transfer never cuts through Moon's center
    r_target = r_m_arr + (R_MOON + target_hp_km) * (-0.65 * m_hat - 0.55 * t_hat + 0.5244 * h_hat)

    v1_guess, _ = solve_lambert_universal(r0, r_target, tof_s, mu=GM_EARTH, prograde=True)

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
            mass_kg=sc.mass_kg, phase="cislunar_transfer",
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
                    mass_kg=sc.mass_kg, phase="cislunar_transfer",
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
                    mass_kg=sc.mass_kg, phase="cislunar_transfer",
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

    # Stage 1: fast point-mass N-body damped Newton shooting (small max_step avoids tunneling across Moon)
    v_hat = v1_guess / max(1e-9, float(np.linalg.norm(v1_guess)))
    v0_opt, best_coarse_km = _lm_shoot(
        prop_coarse, v1_guess, rtol=1e-8, max_iter=45, tol_km=1.0, max_step=0.08,
    )
    if best_coarse_km > 50.0:
        # Upper-branch (>180 deg) fallback for super-Hohmann TOF (>5 d) using TRF
        r0_alt = (R_EARTH + 240.0) * (-0.9659 * m_hat + 0.2588 * t_hat)
        v1_alt, _ = solve_lambert_universal(r0_alt, r_target, tof_s, mu=GM_EARTH, prograde=True)

        def _resid_alt(dv_vec: np.ndarray) -> np.ndarray:
            seg = prop_coarse.propagate(
                jd_dep, r0_alt, v1_alt + dv_vec, tof_s,
                mass_kg=sc.mass_kg, phase="cislunar_transfer",
                rtol=1e-8, atol=1e-8, save_dense=False,
            )
            return (seg.r_km[-1] - r_target) / 100.0

        sol_alt = least_squares(
            _resid_alt, np.zeros(3), method="trf",
            diff_step=1e-5, bounds=(-1.5, 1.5),
            ftol=1e-8, xtol=1e-8, max_nfev=60,
        )
        e_alt = float(np.linalg.norm(sol_alt.fun) * 100.0)
        if e_alt < best_coarse_km:
            r0 = r0_alt
            v0_opt = v1_alt + sol_alt.x
            best_coarse_km = e_alt

    # Stage 2: full-fidelity damped Newton polish (EGM96 8x8 + LP165P 8x8 + SRP + 1PN)
    fm_hi = HPOPForceModel(
        ephem, eg, mg, sc,
        ForceModelConfig(
            central_body="earth",
            use_earth_harmonics=True,
            use_moon=True,
            use_moon_harmonics=True,
            use_mars_harmonics=False,
            use_sun_and_planets=True,
            use_srp=True,
            use_drag=False,
            use_relativity=True,
        ),
    )
    prop_hi = HPOPPropagator(fm_hi)

    v0_opt, _ = _lm_shoot(
        prop_hi, v0_opt, rtol=1e-8, max_iter=10, tol_km=5.0, max_step=0.015,
    )

    seg_tr = prop_hi.propagate(
        jd_dep, r0, v0_opt, tof_s,
        mass_kg=sc.mass_kg, phase="cislunar_transfer",
        rtol=1e-10, atol=1e-10, dense_step_s=min(1500.0, max(600.0, tof_s / 300.0)),
    )
    # Guard against unphysical lunar-tunneling approach branches (r_moon < R_MOON + 25 km)
    near_idx = np.where(seg_tr.jd_tdb >= jd_arr - 1.5)[0]
    min_r_moon = min(
        (float(np.linalg.norm(seg_tr.r_km[k] - ephem.moon_geocentric_state(float(seg_tr.jd_tdb[k]))[0])) for k in near_idx),
        default=1e9,
    )
    if min_r_moon < R_MOON + 25.0:
        r_target = r_m_arr + (R_MOON + max(target_hp_km, 220.0)) * (-0.50 * m_hat + 0.65 * t_hat + 0.5723 * h_hat)
        v1_safe, _ = solve_lambert_universal(r0, r_target, tof_s, mu=GM_EARTH, prograde=True)
        v0_opt, best_coarse_km = _lm_shoot(
            prop_coarse, v1_safe, rtol=1e-8, max_iter=45, tol_km=1.0, max_step=0.08,
        )
        v0_opt, _ = _lm_shoot(
            prop_hi, v0_opt, rtol=1e-8, max_iter=10, tol_km=5.0, max_step=0.015,
        )
        seg_tr = prop_hi.propagate(
            jd_dep, r0, v0_opt, tof_s,
            mass_kg=sc.mass_kg, phase="cislunar_transfer",
            rtol=1e-10, atol=1e-10, dense_step_s=min(1500.0, max(600.0, tof_s / 300.0)),
        )
    miss_km = float(np.linalg.norm(seg_tr.r_km[-1] - r_target))
    print(f"    [shoot] miss_km={miss_km:.3f} km (coarse={best_coarse_km:.1f} km)", flush=True)
    return r0, v0_opt, seg_tr, (miss_km < 1500.0)


def run_ballistic_or_orbiter(
    spec: LunarWave1Spec,
    ephem: DE440Ephemeris,
    eg: SphericalHarmonicsGravity,
    mg: SphericalHarmonicsGravity,
) -> dict[str, Any]:
    jd_dep = utc_to_jd_tdb(spec.dep_utc or spec.launch_utc)
    jd_arr = utc_to_jd_tdb(spec.arr_utc or spec.launch_utc)

    sc = SpacecraftConfig(
        mass_kg=spec.wet_mass_kg,
        dry_mass_kg=spec.dry_mass_kg,
        area_m2=spec.area_m2,
        cr=1.3,
        cd=2.2,
        isp_s=spec.isp_s,
    )
    _, _, seg_tr, conv = _shoot_earth_to_moon(ephem, eg, mg, sc, jd_dep, jd_arr, spec.target_hp_km)
    fm_sun = HPOPForceModel(ephem, eg, mg, sc, ForceModelConfig(central_body="sun"))

    segments: list[tuple[PropagationSegment, str]] = [(seg_tr, "earth")]
    maneuvers: list[dict[str, Any]] = []
    mass = spec.wet_mass_kg
    total_dv_ms = 0.0

    if spec.mode == "orbiter":
        # Convert arrival state to Moon-centered ICRF with ZERO position jump
        r_m_arr, v_m_arr = ephem.moon_geocentric_state(jd_arr)
        r_lci = seg_tr.r_km[-1] - r_m_arr
        v_arr_lci = seg_tr.v_kms[-1] - v_m_arr
        r_mag = float(np.linalg.norm(r_lci))
        r_hat = r_lci / r_mag

        # Ensure safe perilune radius above R_MOON + 60 km
        rp_km = max(r_mag, R_MOON + 80.0)
        ra_km = max(rp_km, R_MOON + spec.target_ha_km)
        a_km = 0.5 * (rp_km + ra_km)
        v_p_target = math.sqrt(GM_MOON * (2.0 / rp_km - 1.0 / a_km))

        # Coplanar local-horizontal velocity projection (minimizes LOI delta-v, zero jump)
        v_horiz = v_arr_lci - np.dot(v_arr_lci, r_hat) * r_hat
        vh_norm = float(np.linalg.norm(v_horiz))
        if vh_norm < 1e-6:
            z_ref = np.array([0.0, 0.0, 1.0])
            t_hat = np.cross(z_ref, r_hat)
            t_hat /= np.linalg.norm(t_hat)
        else:
            t_hat = v_horiz / vh_norm
        v_loi_lci = v_p_target * t_hat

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
        fm_orb = HPOPForceModel(
            ephem, eg, mg, sc_orb,
            ForceModelConfig(
                central_body="earth",
                use_earth_harmonics=True,
                use_moon=True,
                use_moon_harmonics=True,
                use_mars_harmonics=False,
                use_sun_and_planets=True,
                use_srp=True,
                use_drag=False,
                use_relativity=True,
            ),
        )
        prop_orb = HPOPPropagator(fm_orb)
        orb_s = spec.lunar_orbit_days * SECONDS_PER_DAY
        period_s = 2.0 * math.pi * math.sqrt((a_km ** 3) / GM_MOON)
        step_s = max(60.0, min(period_s / 36.0, orb_s / 600.0))
        _, vm_arr_e = ephem.moon_geocentric_state(jd_arr)
        r_loi_e = seg_tr.r_km[-1].copy()
        v_loi_e = v_loi_lci + vm_arr_e
        seg_orb_e = prop_orb.propagate(
            jd_arr, r_loi_e, v_loi_e, orb_s,
            mass_kg=mass, phase="lunar_orbit",
            rtol=1e-10, atol=1e-10, dense_step_s=step_s,
        )
        keep = seg_orb_e.jd_tdb > float(seg_tr.jd_tdb[-1]) + 1e-9
        seg_orb_e = PropagationSegment(
            phase="lunar_orbit",
            jd_tdb=seg_orb_e.jd_tdb[keep],
            r_km=seg_orb_e.r_km[keep],
            v_kms=seg_orb_e.v_kms[keep],
            mass_kg=seg_orb_e.mass_kg[keep],
        )
        segments.append((seg_orb_e, "earth"))
    else:
        # Continue ballistic propagation past lunar flyby in Earth-centered DE440s HPOP
        fm_hi = HPOPForceModel(
            ephem, eg, mg, sc,
            ForceModelConfig(
                central_body="earth",
                use_earth_harmonics=True,
                use_moon=True,
                use_moon_harmonics=True,
                use_mars_harmonics=False,
                use_sun_and_planets=True,
                use_srp=True,
                use_drag=False,
                use_relativity=True,
            ),
        )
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
        segments.append((seg_post, "earth"))

    val_payload = {
        "compared": False,
        "source": "Official Mission Reports / NSSDCA (JPL Horizons & NAIF PDS SPK = NONE)",
        "note": spec.ephem_note,
    }
    return _save_mission_outputs(spec, segments, fm_sun, mass, total_dv_ms, maneuvers, val_payload, converged=conv)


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
            if spec.mode == "horizons":
                run_horizons_mission(spec, ephem, eg, mg)
            else:
                run_ballistic_or_orbiter(spec, ephem, eg, mg)
            done += 1
        print(f"\nCompleted {done} Lunar Wave 1 reconstructions.", flush=True)
    finally:
        ephem.close()


if __name__ == "__main__":
    main()
