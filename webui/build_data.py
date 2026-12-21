"""Build 3D WebUI mission data packages and download real NASA Earth/Moon textures.

Usage (from hpop/ directory):
    uv run python ../webui/build_data.py
"""

from __future__ import annotations

import csv
from datetime import datetime, timedelta
import json
import math
import pathlib
import re
import sys
import urllib.request
from typing import Any

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
HPOP_ROOT = ROOT / "hpop"
HPOP_SRC = HPOP_ROOT / "src"
if str(HPOP_SRC) not in sys.path:
    sys.path.insert(0, str(HPOP_SRC))
_VENV_SP = HPOP_ROOT / ".venv" / "Lib" / "site-packages"
if _VENV_SP.exists() and str(_VENV_SP) not in sys.path:
    sys.path.insert(1, str(_VENV_SP))

from lunar_hpop.constants import (
    GM_EARTH, GM_MARS, GM_MOON, R_EARTH, R_MARS, R_MERCURY, R_MOON, R_VENUS, SECONDS_PER_DAY,
)
from lunar_hpop.elements import rv_to_coe
from lunar_hpop.ephemeris import DE440Ephemeris

WEBUI_DIR = ROOT / "webui"
DATA_OUT = WEBUI_DIR / "data"
MISSIONS_OUT = DATA_OUT / "missions"
TEX_OUT = WEBUI_DIR / "assets" / "textures"
SPACECRAFT_OUT = WEBUI_DIR / "assets" / "spacecraft"

# Authoritative spacecraft images for the Mission Data Dossier page
SPACECRAFT_IMAGES: dict[str, dict[str, str]] = {
    "01_CE1": {
        "file": "01_CE1.jpg",
        "tag_cn": "1:1 模型",
        "caption_cn": "嫦娥一号卫星 1:1 工程展示模型（北京航天城）",
        "caption_en": "Chang'e-1 Spacecraft 1:1 Mockup (BASM)",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Chang%27e-1_mockup_at_BASM.jpg",
    },
    "02_CE2": {
        "file": "02_CE2.jpg",
        "tag_cn": "1:1 模型",
        "caption_cn": "嫦娥二号探测器 1:1 工程展示模型（东方红二号平台）",
        "caption_en": "Chang'e-2 Spacecraft 1:1 Mockup",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Chang%27e-2_mockup_at_BASM.jpg",
    },
    "03_CE3": {
        "file": "03_CE3.jpg",
        "tag_cn": "月面实拍",
        "caption_cn": "玉兔号月球车在虹湾月面行驶实拍（嫦娥三号着陆器拍摄）",
        "caption_en": "Yutu Lunar Rover on Sinus Iridum (Imaged by Chang'e-3 Lander)",
        "credit": "CNSA / Wikimedia Commons · CC BY 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Yutu_rover.jpg",
    },
    "04_CE5T1": {
        "file": "04_CE5T1.jpg",
        "tag_cn": "构型渲染",
        "caption_cn": "嫦娥五号 T1 服务舱（DFH-3A）与“小飞”再入返回试验器构型",
        "caption_en": "Chang'e-5T1 Service Module & Xiaofei Return Capsule Render",
        "credit": "ASTRAEA (星轨志) Technical Render",
        "source_url": "",
    },
    "05_Queqiao": {
        "file": "05_Queqiao.jpg",
        "tag_cn": "在轨实拍",
        "caption_cn": "鹊桥号中继星轨返分离监视相机实拍（金色隔热层与展开前构型）",
        "caption_en": "Queqiao Relay Satellite Post-Separation Flight Imagery",
        "credit": "CNSA / Wikimedia Commons · CC BY 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Separation_of_Queqiao.jpg",
    },
    "06_CE4": {
        "file": "06_CE4.jpg",
        "tag_cn": "月背实拍",
        "caption_cn": "玉兔二号巡视器驶离嫦娥四号着陆器实拍（冯·卡门撞击坑）",
        "caption_en": "Yutu-2 Rover Leaving Chang'e-4 Lander in Von Kármán Crater",
        "credit": "CNSA / CLEP · CC BY 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Yutu-2_leaving_Chang_e-4-iau1901a.jpg",
    },
    "07_CE5": {
        "file": "07_CE5.jpg",
        "tag_cn": "1:1 模型",
        "caption_cn": "嫦娥五号四器组合体 1:1 全尺寸模型（轨/返/着/上串联构型）",
        "caption_en": "Chang'e-5 Four-Module Stack 1:1 Mockup (Zhuhai Airshow)",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Chang%27e-5_mockup_at_ZHAL_01.jpg",
    },
    "08_DRO_AB": {
        "file": "08_DRO_AB.jpg",
        "tag_cn": "构型渲染",
        "caption_cn": "中科院 DRO-A / DRO-B 远距离逆行轨道双星编队构型",
        "caption_en": "CAS DRO-A & DRO-B Twin Spacecraft Formation Render",
        "credit": "ASTRAEA (星轨志) Technical Render",
        "source_url": "",
    },
    "09_Queqiao2": {
        "file": "09_Queqiao2.png",
        "tag_cn": "1:1 模型",
        "caption_cn": "鹊桥二号中继星模型（4.2 米镀金钼丝网状抛物面天线）",
        "caption_en": "Queqiao-2 Relay Satellite Model (4.2 m Mesh Parabolic Antenna)",
        "credit": "Wikimedia Commons · CC BY 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Queqiao_2_relay_satellite_model.png",
    },
    "10_CE6": {
        "file": "10_CE6.jpg",
        "tag_cn": "工程模型",
        "caption_cn": "嫦娥六号月球背面采样返回四器组合体模型（IAC 2024 展陈）",
        "caption_en": "Chang'e-6 Lunar Far-Side Sample Return Stack Model (IAC 2024)",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Chang%27e_6_mockup_at_IAC_2024_02.jpg",
    },
    "APOLLO_08": {
        "file": "APOLLO_08.jpg",
        "tag_cn": "NASA 档案",
        "caption_cn": "阿波罗8号指令/服务舱 (CSM-103) 与 S-IVB 第三级轨道构型 (S68-51304)",
        "caption_en": "Apollo 8 CSM-103 & S-IVB Configuration Artwork (S68-51304)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/S68-51304",
    },
    "APOLLO_10": {
        "file": "APOLLO_10.jpg",
        "tag_cn": "环月实拍",
        "caption_cn": "阿波罗10号登月舱“史努比”(LM-4 Snoopy) 环月分离实拍 (AS10-34-5112)",
        "caption_en": "Apollo 10 Lunar Module \"Snoopy\" in Lunar Orbit (AS10-34-5112)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as10-34-5112",
    },
    "APOLLO_11": {
        "file": "APOLLO_11.jpg",
        "tag_cn": "环月实拍",
        "caption_cn": "阿波罗11号登月舱“鹰号”(LM-5 Eagle) 月面起飞与地出实拍 (AS11-44-6642)",
        "caption_en": "Apollo 11 LM \"Eagle\" Ascent Stage & Earthrise (AS11-44-6642)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as11-44-6642",
    },
    "APOLLO_12": {
        "file": "APOLLO_12.jpg",
        "tag_cn": "环月实拍",
        "caption_cn": "阿波罗12号登月舱“无畏号”(LM-6 Intrepid) 环月飞行实拍 (AS12-51-7507)",
        "caption_en": "Apollo 12 LM \"Intrepid\" in Lunar Orbit (AS12-51-7507)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as12-51-7507",
    },
    "APOLLO_13": {
        "file": "APOLLO_13.jpg",
        "tag_cn": "在轨实拍",
        "caption_cn": "阿波罗13号受损服务舱“奥德赛”(SM-109) 抛离后实拍（4 号面板炸裂）",
        "caption_en": "Damaged Apollo 13 Service Module (SM-109) After Jettison",
        "credit": "NASA / Wikimedia Commons · Public Domain",
        "source_url": "https://images.nasa.gov/details/as13-59-8500",
    },
    "APOLLO_14": {
        "file": "APOLLO_14.jpg",
        "tag_cn": "月面实拍",
        "caption_cn": "阿波罗14号登月舱“心宿二”(LM-8 Antares) 弗拉·毛罗月面实拍 (AS14-66-9306)",
        "caption_en": "Apollo 14 LM \"Antares\" at Fra Mauro Highlands (AS14-66-9306)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as14-66-9306",
    },
    "APOLLO_15": {
        "file": "APOLLO_15.jpg",
        "tag_cn": "环月实拍",
        "caption_cn": "阿波罗15号指令/服务舱“奋进号”(CSM-112) 环月实拍（含 SIM 科学舱）",
        "caption_en": "Apollo 15 CSM \"Endeavour\" with SIM Bay in Lunar Orbit (AS15-88-11974)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as15-88-11974",
    },
    "APOLLO_16": {
        "file": "APOLLO_16.jpg",
        "tag_cn": "环月实拍",
        "caption_cn": "阿波罗16号指令/服务舱“卡斯珀号”(CSM-113) 环月对接视角实拍 (AS16-113-18282)",
        "caption_en": "Apollo 16 CSM \"Casper\" in Lunar Orbit (AS16-113-18282)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as16-113-18282",
    },
    "APOLLO_17": {
        "file": "APOLLO_17.jpg",
        "tag_cn": "环月实拍",
        "caption_cn": "阿波罗17号登月舱“挑战者号”(LM-12 Challenger) 环月实拍 (AS17-149-22857)",
        "caption_en": "Apollo 17 LM \"Challenger\" in Lunar Orbit (AS17-149-22857)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/as17-149-22857",
    },
    "CAPSTONE": {
        "file": "CAPSTONE.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "CAPSTONE 12U 深空立方星在 9:2 近直线晕轨道 (NRHO) 官方概念图",
        "caption_en": "CAPSTONE 12U CubeSat in Near-Rectilinear Halo Orbit (ACD22-0003-003)",
        "credit": "NASA Ames · Public Domain",
        "source_url": "https://images.nasa.gov/details/ACD22-0003-003",
    },
    "ARTEMIS_1": {
        "file": "ARTEMIS_1.jpg",
        "tag_cn": "绕月实拍",
        "caption_cn": "阿尔忒弥斯一号“猎户座”飞船与欧洲服务舱 (ESM-1) 绕月实拍",
        "caption_en": "Artemis I Orion Spacecraft & ESM-1 with Crescent Moon (art001e000670)",
        "credit": "NASA · Public Domain",
        "source_url": "https://images.nasa.gov/details/art001e000670",
    },
    "ARTEMIS_2": {
        "file": "ARTEMIS_2.jpg",
        "tag_cn": "总装实拍",
        "caption_cn": "阿尔忒弥斯二号“猎户座”飞船 (CM-003 Integrity / ESM-2) 太阳翼总装实拍",
        "caption_en": "Artemis II Orion (CM-003 Integrity / ESM-2) Solar Array Wings Installed",
        "credit": "NASA JSC · Public Domain",
        "source_url": "https://images.nasa.gov/details/jsc2025e016293",
    },
    "LRO": {
        "file": "LRO.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "月球勘测轨道器 (LRO) 环月极轨测绘官方概念图 (NASA PIA18163)",
        "caption_en": "Lunar Reconnaissance Orbiter (LRO) Polar Mapping Concept (PIA18163)",
        "credit": "NASA GSFC · Public Domain",
        "source_url": "https://images.nasa.gov/details/PIA18163",
    },
    "LCROSS": {
        "file": "LCROSS.jpg",
        "tag_cn": "总装实拍",
        "caption_cn": "LCROSS“牧羊犬”航天器（基于 ESPA 次级载荷适配器）总装实拍",
        "caption_en": "LCROSS Shepherding Spacecraft (S-S/C) During Assembly",
        "credit": "NASA Ames · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:LCROSS_-_Shepherding_Spacecraft.jpg",
    },
    "CLEMENTINE": {
        "file": "CLEMENTINE.jpg",
        "tag_cn": "深空成像",
        "caption_cn": "克莱门汀号 (Clementine / DSPSE) 环月极轨任务官方影像 (NASA PIA00304)",
        "caption_en": "Clementine (DSPSE) Lunar Polar Mapping Mission Imagery (PIA00304)",
        "credit": "NASA / BMDO / NRL · Public Domain",
        "source_url": "https://images.nasa.gov/details/PIA00304",
    },
    "LUNAR_PROSPECTOR": {
        "file": "LUNAR_PROSPECTOR.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "月球勘探者号 (Lunar Prospector) 100 km 极轨自旋稳定探测概念图 (NASA PIA18162)",
        "caption_en": "Lunar Prospector Spin-Stabilized Polar Orbiter Concept (PIA18162)",
        "credit": "NASA Ames · Public Domain",
        "source_url": "https://images.nasa.gov/details/PIA18162",
    },
    "GRAIL": {
        "file": "GRAIL.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "圣杯号双星 (GRAIL Ebb & Flow) 55 km 编队重力场测绘概念图 (NASA PIA13966)",
        "caption_en": "GRAIL Twin Spacecraft (Ebb & Flow) Science Formation Concept (PIA13966)",
        "credit": "NASA / JPL-Caltech · Public Domain",
        "source_url": "https://images.nasa.gov/details/PIA13966",
    },
    "LADEE": {
        "file": "LADEE.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "月球大气与尘埃环境探测器 (LADEE) 环月逆行超低轨官方概念图",
        "caption_en": "Lunar Atmosphere and Dust Environment Explorer (LADEE) in Lunar Orbit",
        "credit": "NASA Ames · Public Domain",
        "source_url": "https://images.nasa.gov/details/GSFC_20171208_Archive_e001394",
    },
    "ARTEMIS_P1": {
        "file": "ARTEMIS_P1.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "THEMIS / ARTEMIS P1·P2 双星在轨探测构型（长伸杆磁强计与电场探针）",
        "caption_en": "THEMIS / ARTEMIS P1 & P2 Spacecraft Orbital Concept",
        "credit": "NASA · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:THEMIS.jpg",
    },
    "HITEN": {
        "file": "HITEN.jpg",
        "tag_cn": "工程模型",
        "caption_cn": "日本飞天号 (Hiten / MUSES-A) 工学试验卫星 1/5 比例展示模型",
        "caption_en": "Hiten (MUSES-A, 1990-007A) 1/5 Scale Spacecraft Model",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Scale_model_of_the_Hiten_(MUSES-A,_1990-007A)_exhibited_at_Noshiro_City_Children%27s_Center.jpg",
    },
    "KAGUYA": {
        "file": "KAGUYA.jpg",
        "tag_cn": "发射实拍",
        "caption_cn": "日本 H-IIA F13 运载火箭发射“辉夜姬”(Kaguya / SELENE) 绕月探测器实拍",
        "caption_en": "H-IIA F13 Launching KAGUYA (SELENE) Lunar Orbiter",
        "credit": "Naritama / Wikimedia Commons · CC BY 2.1 JP",
        "source_url": "https://commons.wikimedia.org/wiki/File:H-IIA_F13_launching_KAGUYA.jpg",
    },
    "CHANDRAYAAN_3": {
        "file": "CHANDRAYAAN_3.jpg",
        "tag_cn": "官方构型",
        "caption_cn": "印度月船三号 (Chandrayaan-3) “智慧号”(Pragyan) 月球南极巡视器官方构型",
        "caption_en": "Chandrayaan-3 Pragyan Lunar Rover Official Configuration",
        "credit": "ISRO · GODL-India",
        "source_url": "https://commons.wikimedia.org/wiki/File:Chandrayaan-3_Pragyan_rover.png",
    },
    "SLIM": {
        "file": "SLIM.jpg",
        "tag_cn": "1:1 模型",
        "caption_cn": "日本 SLIM 精准着陆器与 LEV-1 / LEV-2 微型月球车全尺寸模型（JAXA 相模原园区）",
        "caption_en": "SLIM Lander, LEV-1 & LEV-2 Life-Size Models (JAXA Sagamihara)",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:SLIM-LEV1-LEV2-JAXA-SagamiharaCampus-AdvancedFacilityForSpaceExploration-SpaceExplorationField.jpg",
    },
    "SMART_1": {
        "file": "SMART_1.jpg",
        "tag_cn": "官方概念图",
        "caption_cn": "欧空局 SMART-1 太阳能电推（68 mN 霍尔推力器）绕月探测器概念图 (ESA231855)",
        "caption_en": "ESA SMART-1 Solar-Electric Propulsion Mission at the Moon (ESA231855)",
        "credit": "ESA · CC BY-SA 3.0 IGO",
        "source_url": "https://commons.wikimedia.org/wiki/File:SMART-1_mission_at_the_Moon_ESA231855.jpg",
    },
    "TIANWEN_1": {
        "file": "TIANWEN_1.jpg",
        "tag_cn": "火面实拍",
        "tag_en": "Mars Surface Photo",
        "caption_cn": "天问一号着陆平台与“祝融号”火星车在乌托邦平原南部合影实拍（分离式相机）",
        "caption_en": "Tianwen-1 Lander & Zhurong Rover Group Selfie on Mars (Utopia Planitia)",
        "credit": "CNSA / Wikimedia Commons · CC BY 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Zhurong-with-lander-selfie-flat.jpg",
    },
    "MAVEN": {
        "file": "MAVEN.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "NASA MAVEN 火星大气与挥发物演化探测器环绕火星高层大气概念图",
        "caption_en": "NASA MAVEN Spacecraft Above the Limb of Mars (Artist's Concept)",
        "credit": "NASA · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:The_MAVEN_spacecraft_and_the_limb_of_Mars.jpg",
    },
    "HOPE": {
        "file": "HOPE.jpg",
        "tag_cn": "模型实拍",
        "tag_en": "Spacecraft Mockup",
        "caption_cn": "阿联酋希望号火星探测器（Emirates Mars Mission / Al-Amal）全尺寸展示模型（IAC 2021）",
        "caption_en": "Emirates Mars Mission (Hope / Al-Amal) Spacecraft Mockup at IAC 2021",
        "credit": "BugWarp / Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Emirates_Mars_Mission_mockup_at_IAC_2021_01_(cropped).jpg",
    },
    "MARS_EXPRESS": {
        "file": "MARS_EXPRESS.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "欧空局火星快车（Mars Express）环绕火星运行官方概念图（ESA392355）",
        "caption_en": "ESA Mars Express Spacecraft Orbiting Mars (Artist's Impression, ESA392355)",
        "credit": "ESA · CC BY-SA 3.0 IGO",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mars_Express_ESA392355.jpg",
    },
    "MOM": {
        "file": "MOM.jpg",
        "tag_cn": "官方图件",
        "tag_en": "Official Spacecraft",
        "caption_cn": "印度 ISRO 曼加里安号火星轨道探测器（Mars Orbiter Mission / MOM）官方构型图",
        "caption_en": "ISRO Mars Orbiter Mission (Mangalyaan / MOM) Spacecraft",
        "credit": "ISRO · GODL-India",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mars_Orbiter_Mission_Spacecraft.jpg",
    },
    "MRO": {
        "file": "MRO.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "NASA 火星勘测轨道飞行器（MRO / HiRISE）环绕火星官方概念图（PIA04916）",
        "caption_en": "NASA Mars Reconnaissance Orbiter (MRO) Above Mars (PIA04916)",
        "credit": "NASA / JPL / Corby Waste · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mars_Reconnaissance_Orbiter.jpg",
    },
    "MARS_ODYSSEY": {
        "file": "MARS_ODYSSEY.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "NASA 2001 火星奥德赛号探测器飞越火星南极上空官方概念图（PIA04816）",
        "caption_en": "NASA 2001 Mars Odyssey Passing Over Mars's South Pole (PIA04816)",
        "credit": "NASA / JPL / Corby Waste · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mars_Odyssey_over_South_Pole_artist_concept_(PIA04816).jpg",
    },
    "EXOMARS_TGO": {
        "file": "EXOMARS_TGO.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "欧空局 ExoMars 痕量气体轨道器（TGO）火星大气制动与科学探测官方概念图",
        "caption_en": "ESA ExoMars Trace Gas Orbiter (TGO) in Mars Orbit (Artist's Impression)",
        "credit": "ESA / ATG medialab · CC BY-SA 3.0 IGO",
        "source_url": "https://commons.wikimedia.org/wiki/File:ExoMars_Trace_Gas_Orbiter.jpg",
    },
    "MARS_2020": {
        "file": "MARS_2020.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "NASA 火星 2020 毅力号火星车（Perseverance）在杰泽罗陨石坑探测官方图",
        "caption_en": "NASA Mars 2020 Perseverance Rover on the Martian Surface",
        "credit": "NASA / JPL-Caltech · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:NASA%27s_Mars_2020_Perseverance_rover.jpg",
    },
    "VOYAGER_1": {
        "file": "VOYAGER_1.jpg",
        "tag_cn": "官方实拍图",
        "tag_en": "Official NASA Photo",
        "caption_cn": "NASA/JPL 旅行者号深空探测器构型实拍（3.7 m 高增益抛物面天线与十边形本体）",
        "caption_en": "NASA/JPL Voyager Deep-Space Probe Showing 3.7 m High-Gain Antenna and Decagonal Bus",
        "credit": "NASA / JPL · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Voyager.jpg",
    },
    "VOYAGER_2": {
        "file": "VOYAGER_2.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "NASA/JPL 旅行者号深空探测器飞行姿态官方概念图（PIA04495）",
        "caption_en": "NASA/JPL Artist's Concept of Voyager Spacecraft in Deep-Space Flight (PIA04495)",
        "credit": "NASA / JPL · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Voyager_spacecraft.jpg",
    },
    "PIONEER_10": {
        "file": "PIONEER_10.jpg",
        "tag_cn": "官方实拍图",
        "tag_en": "Official NASA Photo",
        "caption_cn": "NASA/Ames 先驱者 10 号深空探测器总装测试实拍（2.74 m 抛物面天线与 SNAP-19 核电池桁架）",
        "caption_en": "NASA/Ames Pioneer 10 Spacecraft During Final Integration Checkout (2.74 m HGA & SNAP-19 RTG Booms)",
        "credit": "NASA / Ames · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Pioneer_10_(18427352949).jpg",
    },
    "PIONEER_11": {
        "file": "PIONEER_11.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official Concept",
        "caption_cn": "NASA/Ames 先驱者 11 号星际飞行官方概念图（穿越木星极区与土星环面飞往星际空间）",
        "caption_en": "NASA/Ames Artist's Concept of Pioneer 11 on Its Trajectory to Interstellar Space",
        "credit": "NASA / Ames · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:An_artist%27s_impression_of_a_Pioneer_spacecraft_on_its_way_to_interstellar_space.jpg",
    },
    "MARINER_10": {
        "file": "MARINER_10.jpg",
        "tag_cn": "官方工程图",
        "tag_en": "Official NASA Photo",
        "caption_cn": "NASA/JPL 水手 10 号探测器飞行构型（八角形机身、双倾斜太阳翼、1.37 m 抛物面天线与 6 m 磁强计伸杆）",
        "caption_en": "NASA/JPL Mariner 10 Spacecraft Flight Configuration (Octagonal Bus, Dual Solar Wings & Magnetometer Boom)",
        "credit": "NASA / JPL · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mariner_10.jpg",
    },
    "MESSENGER": {
        "file": "MESSENGER.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official NASA/APL",
        "caption_cn": "NASA/JHU-APL 信使号水星探测器在轨构型（标志性陶瓷纤维遮阳罩、双翼光学反射太阳帆板与磁强计长杆）",
        "caption_en": "NASA/JHU-APL MESSENGER Spacecraft in Mercury Orbit (Ceramic Sunshade, Mirrored Solar Arrays & Magnetometer Boom)",
        "credit": "NASA / JHU-APL / CIW · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:MESSENGER_-_spacecraft_at_mercury_-_atmercury_lg.jpg",
    },
    "BEPICOLOMBO": {
        "file": "BEPICOLOMBO.jpg",
        "tag_cn": "总装实拍",
        "tag_en": "ESA ESTEC Photo",
        "caption_cn": "ESA/JAXA 贝皮可伦坡号三舱堆叠组合体（MTM 电推转移舱 + MPO 行星轨道器 + MOSIF/Mio 磁层轨道器）",
        "caption_en": "ESA/JAXA BepiColombo Stacked Cruise Composite at ESTEC (MTM + MPO + MOSIF/Mio)",
        "credit": "ESA – C. Carreau · CC BY-SA 3.0 IGO",
        "source_url": "https://commons.wikimedia.org/wiki/File:BepiColombo_spacecraft_stack_ESA380846.jpg",
    },
    "MAGELLAN": {
        "file": "MAGELLAN.jpg",
        "tag_cn": "在轨实拍",
        "tag_en": "STS-30 Deployment",
        "caption_cn": "亚特兰蒂斯号航天飞机（STS-30）货舱释放麦哲伦号金星雷达测绘器与 IUS 上面级实拍（3.7 m SAR 主天线）",
        "caption_en": "Magellan Venus Radar Mapper & IUS Upper Stage Deployed from Space Shuttle Atlantis (STS-30)",
        "credit": "NASA · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Magellan_deploy.jpg",
    },
    "VENUS_EXPRESS": {
        "file": "VENUS_EXPRESS.jpg",
        "tag_cn": "官方概念图",
        "tag_en": "Official ESA Concept",
        "caption_cn": "ESA 金星快车号在轨构型（火星快车继承型立方机身、1.3 m 高增益天线与耐高温双面反射太阳翼）",
        "caption_en": "ESA Venus Express Spacecraft in Polar Venus Orbit (1.3 m HGA & High-Flux Reflective Solar Arrays)",
        "credit": "ESA / AOES Medialab · CC BY-SA 3.0 IGO",
        "source_url": "https://commons.wikimedia.org/wiki/File:Venus_Express_in_orbit.jpg",
    },
    "AKATSUKI": {
        "file": "AKATSUKI.jpg",
        "tag_cn": "官方模型/实拍",
        "tag_en": "JAXA Spacecraft",
        "caption_cn": "JAXA 破晓号（PLANET-C）金星气候轨道器（1.6 m 平板径向波导高增益天线与五波段金星大气相机）",
        "caption_en": "JAXA Akatsuki (PLANET-C) Venus Climate Orbiter with 1.6 m Flat Radial-Line Slotted Waveguide HGA",
        "credit": "JAXA / Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Akatsuki-1.jpg",
    },
    "MARINER_2": {
        "file": "MARINER_2.jpg",
        "tag_cn": "NASA 官方实拍",
        "tag_en": "NASA Archival Photo",
        "caption_cn": "NASA/JPL 水手 2 号（Mariner R-2）工程飞行件（六边形机身、5.05 m 太阳翼与底部抛物面高增益天线）",
        "caption_en": "NASA/JPL Mariner 2 Spacecraft — Humanity's First Successful Interplanetary Venus Flyby (1962)",
        "credit": "NASA / JPL · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mariner_2.jpg",
    },
    "MARINER_5": {
        "file": "MARINER_5.jpg",
        "tag_cn": "NASA 官方实拍",
        "tag_en": "NASA Archival Photo",
        "caption_cn": "NASA/JPL 水手 5 号（Mariner 67E）金星近距飞越探测器（八边形机身、十字四翼与无线电掩星天线）",
        "caption_en": "NASA/JPL Mariner 5 Spacecraft — Close Venus S-Band Radio Occultation Flyby (1967)",
        "credit": "NASA / JPL · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Mariner_5.jpg",
    },
    "PIONEER_VENUS_1": {
        "file": "PIONEER_VENUS_1.jpg",
        "tag_cn": "KSC 装调实拍",
        "tag_en": "NASA KSC Photo",
        "caption_cn": "NASA 先驱者金星 1 号（Pioneer Venus Orbiter / Pioneer 12）肯尼迪航天中心装调实拍（2.5 m 圆柱自旋体与 1.09 m 消旋天线）",
        "caption_en": "NASA Pioneer Venus 1 Orbiter (Pioneer 12) during pre-launch integration at Kennedy Space Center (1978)",
        "credit": "NASA / KSC · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Pioneer_Venus_1_at_KSC.jpg",
    },
    "IKAROS": {
        "file": "IKAROS.jpg",
        "tag_cn": "JAXA 官方构型图",
        "tag_en": "JAXA Official Depiction",
        "caption_cn": "JAXA 伊卡洛斯号（IKAROS）人类首个星际太阳帆（14×14 m 聚酰亚胺超薄光压帆面与中心圆柱本体）",
        "caption_en": "JAXA IKAROS — World's First Interplanetary Solar Sail Demonstrator (14×14 m Polyimide Membrane, 2010)",
        "credit": "JAXA / Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:IKAROS_solar_sail.jpg",
    },
    "VENERA_7": {
        "file": "VENERA_7.jpg",
        "tag_cn": "全尺寸展品实拍",
        "tag_en": "Full-Scale Model",
        "caption_cn": "苏联金星 7 号（Venera 7 / 3V No. 630）探测器与钛合金耐压着陆球全尺寸展品（人类首次地外行星软着陆）",
        "caption_en": "Soviet Venera 7 (3V No. 630) spacecraft and titanium pressure-hull lander — first soft landing on another planet (1970)",
        "credit": "Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Venera-7.jpg",
    },
    "VENERA_9": {
        "file": "VENERA_9.jpg",
        "tag_cn": "全尺寸展品实拍",
        "tag_en": "Museum Model",
        "caption_cn": "苏联金星 9 号（Venera 9 / 4V-1 No. 660）轨道器与球形着陆舱全尺寸展品（首颗金星轨道器与首张金星表面全景）",
        "caption_en": "Soviet Venera 9 (4V-1 No. 660) orbiter and spherical descent module — first Venus orbiter and surface panorama (1975)",
        "credit": "Wikimedia Commons · CC BY-SA 4.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Venera_9_Space_Probe_01.jpg",
    },
    "VENERA_15": {
        "file": "VENERA_15.jpg",
        "tag_cn": "官方纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联金星 15 号（Venera 15 / 4V-2 No. 860）Polyus-V 合成孔径雷达极轨测绘器（1983–1985）",
        "caption_en": "Soviet Venera 15 (4V-2 No. 860) Polyus-V Synthetic Aperture Radar polar mapping orbiter (1983–1985)",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:1984_CPA_5560.jpg",
    },
    "VEGA_1": {
        "file": "VEGA_1.jpg",
        "tag_cn": "博物馆实拍",
        "tag_en": "NASM Udvar-Hazy",
        "caption_cn": "苏联维加 1 号（Vega 1 / 5VK No. 901）金星着陆/气球母船与哈雷彗星飞越探测器模型（美国国家航空航天博物馆）",
        "caption_en": "Soviet Vega 1 (5VK No. 901) Venus lander/balloon carrier & 1P/Halley flyby spacecraft model at Udvar-Hazy Center",
        "credit": "Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Vega_model_-_Udvar-Hazy_Center.JPG",
    },
    "PIONEER_VENUS_2": {
        "file": "PIONEER_VENUS_2.jpg",
        "tag_cn": "NASA 档案",
        "tag_en": "NASA Ames",
        "caption_cn": "美国先驱者金星 2 号（Pioneer Venus Multiprobe）运载母船与 4 路大气探头总装照（1978）",
        "caption_en": "NASA Pioneer Venus 2 Multiprobe Bus carrying the Large Probe and three Small Probes (1978)",
        "credit": "NASA Ames Research Center / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Pioneer_Venus_Multiprobe_(ARC-1978-AC78-9245).jpg",
    },
    "SHIN_EN": {
        "file": "SHIN_EN.jpg",
        "tag_cn": "发射现场",
        "tag_en": "JAXA H-IIA F17",
        "caption_cn": "日本 H-IIA F17 运载火箭搭载晓号、伊卡洛斯号及高校深空微小卫星“深渊号”（UNITEC-1 / Shin'en）发射升空（2010）",
        "caption_en": "JAXA H-IIA F17 launching Akatsuki, IKAROS, and university deep-space probe SHIN'EN (UNITEC-1) on 20 May 2010",
        "credit": "JAXA / Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:H-IIA_F17_launching_AKATSUKI.jpg",
    },
    "VENERA_13": {
        "file": "VENERA_13.jpg",
        "tag_cn": "实拍全景",
        "tag_en": "Venera 13 Surface",
        "caption_cn": "苏联金星 13 号（Venera 13 / 4V-1M No. 760）着陆器于 1982 年 3 月 1 日拍摄的人类首张金星表面彩色全景图",
        "caption_en": "First color panorama of the Venusian surface returned by Soviet Venera 13 lander on 1 March 1982",
        "credit": "USSR Academy of Sciences / LPI / Wikimedia Commons · CC BY 2.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Surface_of_Venus_from_Venera_13.jpg",
    },
    "VEGA_2": {
        "file": "VEGA_2.jpg",
        "tag_cn": "博物馆实拍",
        "tag_en": "NASM Archive",
        "caption_cn": "苏联维加 2 号（Vega 2 / 5VK No. 902）金星着陆/气球组合体与 1P/哈雷彗星飞越母船结构展示",
        "caption_en": "Soviet Vega 2 (5VK No. 902) Venus descent apparatus and 1P/Halley flyby probe bus assembly",
        "credit": "Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Vega_Solar_System_Probe_Bus_and_Landing_Apparatus.jpg",
    },
    "VENERA_10": {
        "file": "VENERA_10.jpg",
        "tag_cn": "实拍全景",
        "tag_en": "Venera 10 Archive",
        "caption_cn": "苏联金星 10 号（Venera 10 / 4V-1 No. 661）轨道器与表面全景着陆器纪念档案（1975）",
        "caption_en": "Soviet Venera 10 (4V-1 No. 661) Venus orbiter and surface panorama lander archive (1975)",
        "credit": "Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:%22%D0%92%D0%B5%D0%BD%D0%B5%D1%80%D0%B0-10%22.jpg",
    },
    "VENERA_11": {
        "file": "VENERA_11.jpg",
        "tag_cn": "官方纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联金星 11 号与 12 号（4V-1 No. 360/361）飞越中继母船与着陆器官方纪念档案（1978）",
        "caption_en": "Soviet Venera 11 & 12 (4V-1 No. 360/361) flyby relay bus and lander commemorative archive (1978)",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Venus_12.jpg",
    },
    "VENERA_12": {
        "file": "VENERA_12.jpg",
        "tag_cn": "剖面展品实拍",
        "tag_en": "Museum Cutaway",
        "caption_cn": "苏联金星 12 号（Venera 12 / 4V-1 No. 361）耐高温高压钛合金着陆舱结构剖面展品（1978）",
        "caption_en": "Cut-away museum model of the Soviet Venera 12 (4V-1 No. 361) Venus descent lander (1978)",
        "credit": "Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Cut-away_model_of_a_Soviet_Venera_12_lander.jpg",
    },
    "VENERA_14": {
        "file": "VENERA_14.jpg",
        "tag_cn": "官方纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联金星 14 号（Venera 14 / 4V-1M No. 761）飞越中继母船与彩色玄武岩钻探着陆器纪念档案（1982）",
        "caption_en": "Soviet Venera 14 (4V-1M No. 761) flyby bus and basalt-drilling surface lander archive (1982)",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:1982_CPA_5278.jpg",
    },
    "VENERA_16": {
        "file": "VENERA_16.jpg",
        "tag_cn": "雷达测绘成果",
        "tag_en": "Polyus-V SAR Map",
        "caption_cn": "苏联金星 15/16 号（4V-2 No. 860/861）Polyus-V 合成孔径雷达极轨测绘获得的金星北半球地形图（1983–1985）",
        "caption_en": "Northern hemisphere Venus radar topography mapped by Soviet Venera 15 & 16 (4V-2) Polyus-V SAR orbiters",
        "credit": "IKI / USSR Academy of Sciences / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:VenusTopoVenera.jpg",
    },
    "VENERA_4": {
        "file": "VENERA_4.jpg",
        "tag_cn": "博物馆原型",
        "tag_en": "Museum Model",
        "caption_cn": "苏联金星 4 号（Venera 4 / 1V No. 310）博物馆全尺寸模型，人类首个回传地外行星大气原位数据的探测器（1967）",
        "caption_en": "Full-scale museum model of Soviet Venera 4 (1V No. 310), humanity's first in-situ Venus atmospheric probe (1967)",
        "credit": "Wikimedia Commons · CC / Public Archive",
        "source_url": "https://commons.wikimedia.org/wiki/File:Venera-4_model_in_museum.JPG",
    },
    "VENERA_5": {
        "file": "VENERA_5.jpg",
        "tag_cn": "苏联纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联金星 5 号（Venera 5 / 2V No. 330）强化耐压着陆舱与轨道示意纪念邮票档案（1969）",
        "caption_en": "Soviet 1969 commemorative archive depicting Venera 5 (2V No. 330) reinforced atmospheric probe and transfer orbit",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:The_Soviet_Union_1969_CPA_3821_stamp_(Space_Probe,_Space_Capsule_and_Orbits).jpg",
    },
    "VENERA_6": {
        "file": "VENERA_6.jpg",
        "tag_cn": "苏联纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联金星 6 号（Venera 6 / 2V No. 331）双星夜面大气探测与深空测控纪念档案（1969）",
        "caption_en": "Soviet 1969 commemorative archive depicting Venera 5/6 deep-space communication and Venus emblem capsules",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:The_Soviet_Union_1969_CPA_3820_stamp_(USSR_Emblems_Dropped_on_Venus,_Radiotelescope_and_Orbits).jpg",
    },
    "VENERA_8": {
        "file": "VENERA_8.jpg",
        "tag_cn": "苏联纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联金星 8 号（Venera 8 / 3V No. 670）人类首次金星昼面软着陆与光度探测纪念档案（1972）",
        "caption_en": "Soviet 1972 commemorative archive celebrating Venera 8 (3V No. 670), the first dayside soft landing on Venus",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Soviet_Union-1972-Stamp-0.06._Venera-8.jpg",
    },
    "VENERA_1": {
        "file": "VENERA_1.jpg",
        "tag_cn": "博物馆实物模型",
        "tag_en": "Museum Replica",
        "caption_cn": "莫斯科宇航博物馆展出的苏联金星 1 号（Venera 1 / 1VA No. 2）1:1 模型，人类首个行星际飞越探测器（1961）",
        "caption_en": "Full-scale replica of Soviet Venera 1 (1VA No. 2) at the Memorial Museum of Astronautics, Moscow",
        "credit": "Wikimedia Commons · CC BY-SA 3.0",
        "source_url": "https://commons.wikimedia.org/wiki/File:Venera_1_(a)_(Memorial_Museum_of_Astronautics).JPG",
    },
    "ZOND_1": {
        "file": "ZOND_1.jpg",
        "tag_cn": "同系列构型参考",
        "tag_en": "Sister-Bus Ref",
        "caption_cn": "苏联 3MV 系列姐妹型探测器档案照（Zond 2 替代图；Wikimedia Commons 暂无 Zond 1 独立实拍）",
        "caption_en": "Soviet 3MV sister-series probe reference (Zond 2 stand-in; no dedicated Zond 1 photo on Commons)",
        "credit": "Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Zond_2.jpg",
    },
    "VENERA_2": {
        "file": "VENERA_2.jpg",
        "tag_cn": "同系列构型参考",
        "tag_en": "Sister-Bus Ref",
        "caption_cn": "苏联 3MV-4 系列构型参考照（Zond 2 替代图，与俄语维基 Venera 2 词条采用同源 3MV 档案图）",
        "caption_en": "Soviet 3MV-4 bus configuration reference (Zond 2 stand-in, matching the RU Wikipedia Venera 2 image)",
        "credit": "Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Zond_2.jpg",
    },
    "VENERA_3": {
        "file": "VENERA_3.jpg",
        "tag_cn": "苏联纪念档案",
        "tag_en": "Soviet Archive",
        "caption_cn": "苏联 1966 年纪念金星 3 号（Venera 3 / 3MV-3 No. 1）人类首次撞击另一颗行星的历史邮票档案",
        "caption_en": "Soviet 1966 commemorative stamp archive honoring Venera 3 (3MV-3 No. 1), the first spacecraft to impact another planet",
        "credit": "Soviet Postal Archive / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:1966_CPA_3379.jpg",
    },
    "ICE_ISEE3": {
        "file": "ICE_ISEE3.jpg",
        "tag_cn": "官方档案照",
        "tag_en": "Archival Photo",
        "caption_cn": "NASA 国际彗星探测器（ICE / ISEE-3）动态测试舱实拍，1985 年完成人类首次彗星飞越（21P）",
        "caption_en": "NASA ICE / ISEE-3 in the dynamic test chamber prior to its historic 1985 flyby of 21P/Giacobini-Zinner",
        "credit": "NASA / Wikimedia Commons · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:ISEE-C_(ISEE_3)_in_dynamic_test_chamber.jpg",
    },
    "SAKIGAKE": {
        "file": "SAKIGAKE.jpg",
        "tag_cn": "官方档案图",
        "tag_en": "Official Archive",
        "caption_cn": "日本 ISAS 先驱号（Sakigake / MS-T5），日本首个深空探测器，1986 年远距飞越哈雷彗星",
        "caption_en": "ISAS Sakigake (MS-T5), Japan's first deep-space probe, which made a sunward 6.99M km flyby of 1P/Halley",
        "credit": "ISAS / JAXA · Wikimedia Commons",
        "source_url": "https://commons.wikimedia.org/wiki/File:Sakigake.gif",
    },
    "SUISEI": {
        "file": "SUISEI.jpg",
        "tag_cn": "官方档案图",
        "tag_en": "Official Archive",
        "caption_cn": "日本 ISAS 彗星号（Suisei / PLANET-A），1986 年在向阳侧 151,000 km 飞越哈雷彗星",
        "caption_en": "ISAS Suisei (PLANET-A), twin to Sakigake, which flew 151,000 km past 1P/Halley on 8 March 1986",
        "credit": "ISAS / JAXA · Wikimedia Commons",
        "source_url": "https://commons.wikimedia.org/wiki/File:Suisei.gif",
    },
    "CONTOUR": {
        "file": "CONTOUR.jpg",
        "tag_cn": "官方档案照",
        "tag_en": "Archival Photo",
        "caption_cn": "NASA 彗星核巡游者（CONTOUR）发射前实拍，2002-08-15 点火 Star 30BP 时解体",
        "caption_en": "NASA CONTOUR pre-launch; fragmented during its 15 August 2002 Star 30BP Earth-escape burn",
        "credit": "NASA / JHU APL · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:CONTOUR_pre-launch.jpg",
    },
    "PROCYON": {
        "file": "PROCYON.jpg",
        "tag_cn": "发射箭参考",
        "tag_en": "Launch Ref",
        "caption_cn": "H-IIA 运载火箭发射参考照（PROCYON 于 2014-12-03 搭乘 H-IIA F26 与隼鸟二号同箭发射，无独立公有照片）",
        "caption_en": "H-IIA launch vehicle reference (PROCYON co-launched on H-IIA F26 with Hayabusa2; no dedicated public photo)",
        "credit": "JAXA / Wikimedia Commons",
        "source_url": "https://commons.wikimedia.org/wiki/File:H-IIA_F12_launching_IGS-R2.jpg",
    },
    "NEA_SCOUT": {
        "file": "NEA_SCOUT.jpg",
        "tag_cn": "官方渲染图",
        "tag_en": "Official Render",
        "caption_cn": "NASA 近地小行星侦察兵（NEA Scout）6U 太阳帆概念图，2022 年随 Artemis I 发射后未建立通信",
        "caption_en": "NASA NEA Scout 6U solar-sail spacecraft concept; deployed from Artemis I in November 2022 with no comms",
        "credit": "NASA · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:Near_Earth_Asteroid_Scout.jpg",
    },
    "ODIN": {
        "file": "CAPSTONE.jpg",
        "tag_cn": "同类构型参考",
        "tag_en": "Class Ref",
        "caption_cn": "小型商业深空搭车探测器构型参考（CAPSTONE 替代图；AstroForge Odin 于 2025-03-06 失联，无公开实拍图）",
        "caption_en": "Small deep-space rideshare spacecraft reference (CAPSTONE stand-in; no public photo of AstroForge Odin)",
        "credit": "NASA / Terran Orbital · Public Domain",
        "source_url": "https://commons.wikimedia.org/wiki/File:CAPSTONE_spacecraft.png",
    },
}

# Reliable public NASA / Three.js planetary texture mirrors
TEXTURE_SOURCES: dict[str, list[str]] = {
    "earth_day.jpg": [
        "https://raw.githubusercontent.com/mrdoob/three.js/dev/examples/textures/planets/earth_atmos_2048.jpg",
        "https://unpkg.com/three-globe/example/img/earth-blue-marble.jpg",
        "https://cdn.jsdelivr.net/gh/mrdoob/three.js@dev/examples/textures/planets/earth_atmos_2048.jpg",
    ],
    "earth_specular.jpg": [
        "https://raw.githubusercontent.com/mrdoob/three.js/dev/examples/textures/planets/earth_specular_2048.jpg",
        "https://cdn.jsdelivr.net/gh/mrdoob/three.js@dev/examples/textures/planets/earth_specular_2048.jpg",
    ],
    "earth_clouds.png": [
        "https://raw.githubusercontent.com/mrdoob/three.js/dev/examples/textures/planets/earth_clouds_1024.png",
        "https://cdn.jsdelivr.net/gh/mrdoob/three.js@dev/examples/textures/planets/earth_clouds_1024.png",
    ],
    "moon_color.jpg": [
        "https://raw.githubusercontent.com/mrdoob/three.js/dev/examples/textures/planets/moon_1024.jpg",
        "https://cdn.jsdelivr.net/gh/mrdoob/three.js@dev/examples/textures/planets/moon_1024.jpg",
    ],
    "starfield_j2000.jpg": [
        "https://svs.gsfc.nasa.gov/vis/a000000/a003800/a003895/starmap_4k.jpg",
        "https://svs.gsfc.nasa.gov/vis/a000000/a004800/a004851/starmap_2020_4k_print.jpg",
    ],
}

# Human-readable phase labels and colors
PHASE_STYLE_RULES: list[tuple[str, str, str, str]] = [
    # Outer Planet & Interstellar Phases (Voyager 1/2)
    ("earth_departure", "地球双曲线逃逸", "Earth Hyperbolic Departure", "#38bdf8"),
    ("finite_burn_tcm_jupiter", "赴木中途修正 (TCM-1)", "Jupiter Targeting Burn (TCM-1)", "#ef4444"),
    ("cruise_to_jupiter", "赴木星巡航", "Cruise to Jupiter", "#60a5fa"),
    ("jupiter_flyby", "木星引力助推飞越", "Jupiter Gravity-Assist Flyby", "#f59e0b"),
    ("finite_burn_tcm_saturn", "木后赴土修正 (TCM-2)", "Post-Jupiter Saturn Trim (TCM-2)", "#ef4444"),
    ("cruise_to_saturn", "赴土星巡航", "Cruise to Saturn", "#a78bfa"),
    ("saturn_flyby", "土星引力助推飞越", "Saturn Gravity-Assist Flyby", "#eab308"),
    ("finite_burn_tcm_uranus", "土后赴天修正 (TCM-3)", "Post-Saturn Uranus Trim (TCM-3)", "#ef4444"),
    ("cruise_to_uranus", "赴天王星巡航", "Cruise to Uranus", "#22d3ee"),
    ("uranus_flyby", "天王星引力助推飞越", "Uranus Gravity-Assist Flyby", "#06b6d4"),
    ("finite_burn_tcm_neptune", "天后赴海修正 (TCM-4)", "Post-Uranus Neptune Trim (TCM-4)", "#ef4444"),
    ("cruise_to_neptune", "赴海王星巡航", "Cruise to Neptune", "#3b82f6"),
    ("neptune_flyby", "海王星与海卫一飞越", "Neptune & Triton Flyby", "#2563eb"),
    ("finite_burn_tcm_interstellar", "星际航向修正", "Interstellar Trim Burn", "#ef4444"),
    ("heliosphere_cruise", "外日球层巡航", "Outer Heliosphere Cruise", "#10b981"),
    ("interstellar_space", "星际空间巡航 (日球层顶外)", "Interstellar Space Cruise", "#c084fc"),
    # Outer Planet & Kuiper Belt Phases (New Horizons)
    ("tcm1_jupiter_targeting", "赴木中途修正 (TCM-1)", "Jupiter Targeting Burn (TCM-1)", "#ef4444"),
    ("tcm_post_jupiter", "木后赴冥修正 (TCM-2)", "Post-Jupiter Pluto Targeting", "#ef4444"),
    ("cruise_to_pluto", "赴冥王星巡航", "Cruise to Pluto-Charon", "#a78bfa"),
    ("pluto_flyby", "冥王星-卡戎系统飞越", "Pluto-Charon System Flyby", "#f59e0b"),
    ("tcm_arrokoth_targeting", "赴 Arrokoth 改道机动", "Arrokoth Retargeting Maneuvers", "#ef4444"),
    ("cruise_to_arrokoth", "赴柯伊伯带天体巡航", "Cruise to 486958 Arrokoth", "#22d3ee"),
    ("arrokoth_flyby", "柯伊伯带天体 Arrokoth 飞越", "486958 Arrokoth Flyby", "#06b6d4"),
    ("tcm_kuiper_trim", "柯伊伯带航向微调", "Kuiper Belt Trim Burn", "#ef4444"),
    ("kuiper_belt_cruise", "柯伊伯带深空巡航", "Kuiper Belt Deep-Space Cruise", "#10b981"),
    # Juno (ΔV-EGA + Jupiter Polar Orbit) Phases
    ("inner_cruise_pre_dsm", "内太阳系巡航 (DSM 前)", "Inner Cruise (Pre-DSM)", "#38bdf8"),
    ("dsm1_burn", "深空机动 1 (DSM-1)", "Deep Space Maneuver 1 (DSM-1)", "#ef4444"),
    ("dsm_interburn_coast", "DSM 双次点火间隔滑行", "Inter-DSM Coast", "#60a5fa"),
    ("dsm2_burn", "深空机动 2 (DSM-2)", "Deep Space Maneuver 2 (DSM-2)", "#ef4444"),
    ("ega_return_cruise", "返地引力借力巡航", "Earth Return Cruise", "#818cf8"),
    ("tcm9_ega_targeting", "借力前瞄准修正 (TCM-9)", "Pre-EGA Targeting (TCM-9)", "#f59e0b"),
    ("earth_gravity_assist", "地球近地引力借力 (556 km)", "Earth Gravity Assist (556 km)", "#fb7185"),
    ("outer_cruise_post_ega", "借力后外太阳系巡航", "Post-EGA Outer Cruise", "#60a5fa"),
    ("post_ega_tcm", "木星瞄准修正 (Post-EGA TCM)", "Post-EGA Jupiter TCM", "#f59e0b"),
    ("jupiter_approach_cruise", "木星捕获进近段", "Jupiter Approach Cruise", "#a78bfa"),
    ("joi_burn", "木星入轨制动 (JOI, 37 min)", "Jupiter Orbit Insertion (JOI)", "#ef4444"),
    ("jupiter_polar_orbit", "木星 53.5 天极轨科学驻留", "Jupiter 53.5-Day Polar Science Orbit", "#10b981"),
    # Cassini-Huygens (VVEJGA + Saturn Orbit Insertion) Phases
    ("cruise_to_venus1", "地-金巡航段 (V1GA 前)", "Earth–Venus 1 Cruise", "#38bdf8"),
    ("tcm_pre_v1", "金星 1 号瞄准修正 (TCM-1)", "Venus-1 Targeting (TCM-1)", "#f59e0b"),
    ("tcm_v1_trim", "金星 1 号 B 平面微调 (TCM-2)", "Pre-Venus-1 B-Plane Trim", "#f59e0b"),
    ("venus1_flyby", "金星 1 号引力借力 (284 km)", "Venus-1 Gravity Assist (284 km)", "#fde047"),
    ("v1_to_dsm_cruise", "金星 1 号→远日点巡航", "Venus-1 to Aphelion Cruise", "#60a5fa"),
    ("dsm_burn", "远日点深空机动 (DSM, 89 min)", "Aphelion Deep Space Maneuver (DSM)", "#ef4444"),
    ("dsm_to_venus2", "DSM→金星 2 号巡航", "DSM to Venus-2 Cruise", "#818cf8"),
    ("tcm_pre_v2", "金星 2 号 B 平面微调 (TCM-7)", "Pre-Venus-2 B-Plane Trim (TCM-7)", "#f59e0b"),
    ("venus2_flyby", "金星 2 号引力借力 (600 km)", "Venus-2 Gravity Assist (600 km)", "#fde047"),
    ("venus2_to_earth", "金星 2 号→地球借力巡航", "Venus-2 to Earth Cruise", "#38bdf8"),
    ("tcm_pre_ega", "地球偏置消除修正 (TCM-9)", "Earth Bias-Removal (TCM-9)", "#f59e0b"),
    ("tcm_ega_trim", "近地借力 B 平面微调 (TCM-11)", "Pre-EGA B-Plane Trim (TCM-11)", "#f59e0b"),
    ("earth_flyby", "地球引力借力飞越 (1,157 km)", "Earth Gravity Assist (1,157 km)", "#fb7185"),
    ("earth_to_jupiter", "地球→木星外太阳系巡航", "Earth to Jupiter Cruise", "#60a5fa"),
    ("tcm_post_ega", "借力后木星瞄准修正 (TCM-13)", "Post-EGA Jupiter TCM (TCM-13)", "#f59e0b"),
    ("jupiter_flyby", "木星引力借力飞越 (137 R_J)", "Jupiter Gravity Assist (137 R_J)", "#f97316"),
    ("jupiter_to_saturn", "木星→土星深空巡航", "Jupiter to Saturn Cruise", "#a78bfa"),
    ("tcm_post_jga", "借力后土星瞄准修正 (TCM-17)", "Post-JGA Saturn TCM (TCM-17)", "#f59e0b"),
    ("saturn_approach", "土星系统捕获进近段", "Saturn System Approach", "#c084fc"),
    ("soi_burn", "土星入轨制动 (SOI, 96 min)", "Saturn Orbit Insertion (SOI)", "#ef4444"),
    ("saturn_capture_orbit_1", "环土星初始捕获轨 (Rev 0, 117 天)", "Saturn Capture Orbit Rev 0 (117 d)", "#10b981"),
    ("saturn_capture_orbit_2", "环土星捕获轨 (Rev 1, 惠更斯期)", "Saturn Capture Orbit Rev 1", "#34d399"),
    # Galileo (VEEGA + JOI + PRM), ESA JUICE (LEGA + V + E2 + E3 + JOI), Europa Clipper (MEGA + JOI) Phases
    ("cruise_to_venus", "地-金巡航段 (VGA 前)", "Earth–Venus Cruise", "#38bdf8"),
    ("tcm_pre_vga", "金星借力瞄准修正 (TCM-VGA)", "Venus GA Targeting TCM", "#f59e0b"),
    ("tcm_vga_trim", "金星借力 B 平面微调", "Pre-Venus B-Plane Trim", "#f59e0b"),
    ("venus_flyby", "金星近距飞越 / 引力借力", "Venus Flyby / Gravity Assist", "#fde047"),
    ("heliocentric_post_flyby", "金星飞越后日心巡航段", "Post-Flyby Heliocentric Cruise", "#a78bfa"),
    ("finite_burn_post_flyby", "飞越后日心变轨机动 (Signe-2MZ1)", "Post-Flyby Heliocentric Trim Burn", "#f97316"),
    ("heliocentric_extended_cruise", "日心拓展巡航段", "Extended Heliocentric Cruise", "#c084fc"),
    ("stowed_cruise", "发射后折叠巡航段", "Stowed Early Cruise", "#38bdf8"),
    ("sail_deployment", "14×14 m 太阳帆离心展开段", "14×14 m Solar Sail Deployment", "#facc15"),
    ("solar_sail_cruise", "太阳帆光子推进日心巡航", "Photonic Solar-Sail Cruise", "#fbbf24"),
    ("solar_sail_extended", "金星飞越后太阳帆拓展巡航", "Extended Solar-Sail Cruise", "#a78bfa"),
    ("finite_burn_pe_trim", "远金点降近金点精修 (Pe-Trim)", "Periapsis Trim Burn", "#f97316"),
    ("venus_approach_sun", "金星引力球进近段 (日心系)", "Venus SOI Approach (Heliocentric)", "#38bdf8"),
    ("venus_capture_orbit", "环金星初始捕获轨", "Venus Initial Capture Orbit", "#fbbf24"),
    ("heliocentric_cruise_1", "日心巡航段 1 (TCM-1 前)", "Heliocentric Cruise 1 (Pre-TCM-1)", "#38bdf8"),
    ("heliocentric_cruise_2", "日心巡航段 2 (金星进近)", "Heliocentric Cruise 2 (Venus Transfer)", "#60a5fa"),
    ("heliocentric_cruise_post", "飞越后日心巡航段", "Post-Flyby Heliocentric Cruise", "#94a3b8"),
    ("comet_approach", "彗星近距进近段", "Comet Encounter Approach", "#c084fc"),
    ("sep_cruise_1", "I-COUPS 离子电推试验弧段", "I-COUPS Ion Propulsion Test Arc", "#22d3ee"),
    ("venus_entry_approach", "金星大气直接再入进近段 (135 km 界面)", "Venus Direct Atmospheric Entry Approach", "#ef4444"),
    ("probe_release_sequence", "多路大气探头依次释放段 (1 大 3 小)", "Multiprobe Release Sequence (1 Large + 3 Small)", "#fb923c"),
    ("ballistic_venus_transfer", "无动力纯弹道赴金星日心转移", "Unpowered Ballistic Venus Transfer", "#38bdf8"),
    ("lander_release_approach", "着陆舱分离前金星进近段", "Pre-Separation Lander Approach", "#fb923c"),
    ("finite_burn_deflection", "分离后轨道器/母船偏转机动", "Post-Separation Deflection Burn", "#f97316"),
    ("venus_to_halley_cruise", "金星借力后赴哈雷彗星日心巡航", "Venus-to-Halley Heliocentric Cruise", "#38bdf8"),
    ("finite_burn_halley_tcm1", "哈雷巡航中途修正 (TCM-1)", "Halley Cruise Trim (TCM-1)", "#f59e0b"),
    ("finite_burn_halley_tcm2", "哈雷探路者终末修正 (E-24d TCM)", "Halley Pathfinder Final Trim (E-24d)", "#f97316"),
    ("halley_approach", "1P/哈雷彗星近距进近段", "1P/Halley Encounter Approach", "#c084fc"),
    ("halley_flyby", "1P/哈雷彗星近距高速飞越", "1P/Halley High-Speed Flyby", "#fde047"),
    ("post_halley_cruise", "哈雷飞越后日心拓展巡航", "Post-Halley Heliocentric Cruise", "#a78bfa"),
    ("venus_to_earth1", "金星→地球 1 号借力巡航", "Venus to Earth-1 Cruise", "#60a5fa"),
    ("tcm_pre_ega1", "地球 1 号借力瞄准修正 (TCM-4)", "Earth-1 GA Targeting (TCM-4)", "#f59e0b"),
    ("tcm_ega1_trim", "地球 1 号 B 平面微调 (TCM-8)", "Pre-EGA-1 B-Plane Trim", "#f59e0b"),
    ("earth_flyby_1", "地球 1 号引力借力 (971 km)", "Earth-1 Gravity Assist", "#fb7185"),
    ("earth1_to_earth2_loop", "地-地 2 年共振回路 (含 951 Gaspra 飞越)", "2-Yr Earth–Earth Resonant Loop", "#818cf8"),
    ("tcm_pre_ega2", "地球 2 号借力瞄准修正", "Earth-2 GA Targeting TCM", "#f59e0b"),
    ("tcm_ega2_trim", "地球 2 号 B 平面微调", "Pre-EGA-2 B-Plane Trim", "#f59e0b"),
    ("earth_flyby_2", "地球 2 号引力借力 (EGA-2)", "Earth-2 Gravity Assist", "#fb7185"),
    ("earth2_to_jupiter", "地球 2 号→木星深空巡航", "Earth-2 to Jupiter Cruise", "#60a5fa"),
    ("tcm_post_ega2", "EGA-2 后木星瞄准修正 (TCM-19)", "Post-EGA-2 Jupiter TCM", "#f59e0b"),
    ("jupiter_approach", "木星系统捕获进近段", "Jupiter System Approach", "#c084fc"),
    ("odm_burn", "大气探头分离后偏转机动 (ODM)", "Orbiter Deflection Maneuver (ODM)", "#f97316"),
    ("jupiter_capture_orbit_1", "环木星初始捕获大椭圆轨", "Initial Jupiter Capture Orbit", "#10b981"),
    ("prm_burn", "远木点抬升近木点机动 (PRM, 10.7 R_J)", "Perijove Raise Maneuver (PRM)", "#ef4444"),
    ("cruise_to_lega", "月-地双重借力前巡航段", "Pre-LEGA Cruise", "#38bdf8"),
    ("dsm_pre_lega", "大型巡航深空机动 (DSM-1, 207 m/s)", "Big Cruise Maneuver (DSM-1)", "#ef4444"),
    ("tcm_lega_trim", "月-地双重借力 B 平面微调", "Pre-LEGA B-Plane Trim", "#f59e0b"),
    ("lega_moon_earth_flyby", "人类首次月-地双重引力借力 (LEGA)", "Lunar-Earth Gravity Assist (LEGA)", "#fb7185"),
    ("lega_to_venus", "LEGA→金星巡航段", "LEGA to Venus Cruise", "#60a5fa"),
    ("venus_to_earth2", "金星→地球 2 号借力巡航", "Venus to Earth-2 Cruise", "#818cf8"),
    ("earth2_to_earth3", "地球 2 号→地球 3 号共振巡航", "Earth-2 to Earth-3 Cruise", "#60a5fa"),
    ("tcm_pre_ega3", "地球 3 号借力瞄准修正", "Earth-3 GA Targeting TCM", "#f59e0b"),
    ("tcm_ega3_trim", "地球 3 号 B 平面微调", "Pre-EGA-3 B-Plane Trim", "#f59e0b"),
    ("earth_flyby_3", "地球 3 号引力借力 (EGA-3)", "Earth-3 Gravity Assist", "#fb7185"),
    ("earth3_to_jupiter", "地球 3 号→木星深空巡航", "Earth-3 to Jupiter Cruise", "#a78bfa"),
    ("tcm_post_ega3", "EGA-3 后木星瞄准修正", "Post-EGA-3 Jupiter TCM", "#f59e0b"),
    ("cruise_to_mars", "地-火巡航段 (MGA 前)", "Earth–Mars Cruise", "#38bdf8"),
    ("tcm_pre_mga", "火星借力瞄准修正 (TCM-1)", "Mars GA Targeting (TCM-1)", "#f59e0b"),
    ("tcm_mga_trim", "火星借力 B 平面微调 (TCM-2)", "Pre-Mars B-Plane Trim", "#f59e0b"),
    ("mars_flyby", "火星引力借力飞越 (MGA)", "Mars Gravity Assist (MGA)", "#f97316"),
    ("mars_to_earth", "火星→地球借力深空巡航", "Mars to Earth Cruise", "#60a5fa"),
    # Chandrayaan-1 (ISRO Multi-Apogee Raising + Polar LLO) Phases
    ("gto_initial", "初始地球同步转移轨 (GTO)", "Initial GTO (254×22,934 km)", "#38bdf8"),
    ("ebn1_burn", "近地点变轨 1 (EBN-1)", "Earth-Bound Burn 1 (EBN-1)", "#f97316"),
    ("orbit_raise_1", "调相轨道 1 (37,908 km)", "Phasing Orbit 1 (37,908 km)", "#60a5fa"),
    ("ebn2_burn", "近地点变轨 2 (EBN-2)", "Earth-Bound Burn 2 (EBN-2)", "#f97316"),
    ("orbit_raise_2", "调相轨道 2 (74,716 km)", "Phasing Orbit 2 (74,716 km)", "#60a5fa"),
    ("ebn3_burn", "近地点变轨 3 (EBN-3)", "Earth-Bound Burn 3 (EBN-3)", "#f97316"),
    ("orbit_raise_3", "调相轨道 3 (165,017 km)", "Phasing Orbit 3 (165,017 km)", "#818cf8"),
    ("ebn4_burn", "近地点变轨 4 (EBN-4)", "Earth-Bound Burn 4 (EBN-4)", "#f97316"),
    ("orbit_raise_4", "调相轨道 4 (266,620 km)", "Phasing Orbit 4 (266,620 km)", "#818cf8"),
    ("ebn5_tli_burn", "地月转移入射 (EBN-5/TLI)", "Trans-Lunar Injection (EBN-5)", "#ef4444"),
    ("loi_burn", "近月制动捕获 (LOI)", "Lunar Orbit Insertion (LOI)", "#ef4444"),
    ("lbn1_burn", "环月降轨 1 (LBN-1)", "Lunar Bound Burn 1 (LBN-1)", "#f59e0b"),
    ("lunar_intermediate_orbit_1", "环月过渡轨 1 (200×7,502 km)", "Intermediate Lunar Orbit 1", "#a78bfa"),
    ("lbn2_burn", "环月降轨 2 (LBN-2)", "Lunar Bound Burn 2 (LBN-2)", "#ef4444"),
    ("lunar_intermediate_orbit_2", "环月过渡轨 2 (182×255 km)", "Intermediate Lunar Orbit 2", "#c084fc"),
    ("lbn3_burn", "环月降轨 3 (LBN-3)", "Lunar Bound Burn 3 (LBN-3)", "#f59e0b"),
    ("lunar_intermediate_orbit_3", "环月过渡轨 3 (102×255 km)", "Intermediate Lunar Orbit 3", "#c084fc"),
    ("lbn4_burn", "100 km 极轨圆化 (LBN-4)", "100 km Polar Circularization (LBN-4)", "#f59e0b"),
    ("lunar_science_100km", "100 km 环月极轨科学轨", "100 km Polar Science Orbit", "#10b981"),
    ("lunar_science_post_mip", "MIP 撞击器分离后极轨驻留", "Post-MIP 100 km Polar Orbit", "#34d399"),
    ("orbit_raise_burn_1", "抬轨机动 1 (100→200 km)", "Orbit Raise Burn 1 (100→200 km)", "#f97316"),
    ("orbit_raise_transfer", "100→200 km 霍曼抬轨转移", "100→200 km Raise Transfer", "#2dd4bf"),
    ("orbit_raise_burn_2", "200 km 极轨圆化机动", "200 km Polar Circularization", "#f97316"),
    ("lunar_science_200km", "200 km 环月极轨科学轨 (2009 拓展)", "200 km Polar Science Orbit", "#059669"),
    # Danuri (KPLO) BLT & Polar Lunar Phases
    ("blt_departure", "弹道月球转移离地段", "BLT Earth Departure", "#38bdf8"),
    ("tcm1_blt_correction", "首次中途修正 (TCM-1)", "TCM-1 WSB Targeting", "#f59e0b"),
    ("blt_wsb_outbound", "日地 L1 弱稳定边界巡航 (155 万 km)", "Sun-Earth L1 WSB Loop", "#60a5fa"),
    ("tcm2_return_correction", "返月段中途修正 (TCM-2)", "TCM-2 Return Targeting", "#f59e0b"),
    ("tcm3_lunar_targeting", "近月极轨瞄准修正 (TCM-3)", "TCM-3 Perilune Targeting", "#f97316"),
    ("blt_lunar_approach", "低能弹道返月进近", "BLT Lunar Approach", "#818cf8"),
    ("lunar_capture_12h", "12 小时环月极轨捕获轨", "12-hr Polar Capture Orbit", "#a78bfa"),
    ("lunar_intermediate_3h", "3.5 小时环月极轨过渡轨", "3.5-hr Intermediate Polar Orbit", "#c084fc"),
    ("lunar_polar_science_100km", "100 km 环月极轨科学轨", "100 km Polar Science Orbit", "#10b981"),
    # Inner Planet (Mercury & Venus) Wave 1 Phases
    ("cruise_earth_to_venus", "地-金星际巡航段", "Earth–Venus Cruise", "#60a5fa"),
    ("cruise_venus_to_m1", "金星→水星1号巡航段", "Venus to Mercury-1 Cruise", "#818cf8"),
    ("cruise_earth_to_ega", "发射→地球借力巡航", "Launch to Earth GA Cruise", "#60a5fa"),
    ("cruise_ega_to_v1", "地球→金星1号巡航", "Earth to Venus-1 GA Cruise", "#38bdf8"),
    ("cruise_v1_to_v2", "金星1号→金星2号巡航", "Venus-1 to Venus-2 Cruise", "#f59e0b"),
    ("cruise_v2_to_m1", "金星2号→水星1号巡航", "Venus-2 to Mercury-1 Cruise", "#818cf8"),
    ("cruise_m1_to_m2", "水星1号→水星2号共振巡航", "Mercury-1 to Mercury-2 Cruise", "#a78bfa"),
    ("cruise_m2_to_m3", "水星2号→水星3号共振巡航", "Mercury-2 to Mercury-3 Cruise", "#c084fc"),
    ("cruise_m3_to_moi", "水星3号→水星捕获巡航", "Mercury-3 to MOI Cruise", "#2dd4bf"),
    ("sep_commissioning", "SEP 电推在轨调试段", "SEP Commissioning Phase", "#38bdf8"),
    ("cruise_to_v1ga", "赴金星1号借力巡航", "Cruise to Venus-1 GA", "#60a5fa"),
    ("cruise_to_v2ga", "赴金星2号借力巡航", "Cruise to Venus-2 GA", "#38bdf8"),
    ("cruise_to_m1ga", "赴水星1号借力巡航", "Cruise to Mercury-1 GA", "#818cf8"),
    ("cruise_to_m2ga", "赴水星2号借力巡航", "Cruise to Mercury-2 GA", "#a78bfa"),
    ("cruise_to_m3ga", "赴水星3号借力巡航", "Cruise to Mercury-3 GA", "#818cf8"),
    ("cruise_to_m4ga", "赴水星4号借力巡航", "Cruise to Mercury-4 GA", "#a78bfa"),
    ("cruise_to_m5ga", "赴水星5号借力巡航", "Cruise to Mercury-5 GA", "#818cf8"),
    ("cruise_to_m6ga", "赴水星6号借力巡航", "Cruise to Mercury-6 GA", "#c084fc"),
    ("cruise_to_moi", "末段赴水星捕获巡航", "Final Cruise to Mercury MOI", "#2dd4bf"),
    ("heliocentric_cruise_leg1", "1.5 圈地-金日心巡航 (第一段)", "1.5-Rev Earth–Venus Cruise (Leg 1)", "#60a5fa"),
    ("heliocentric_cruise_leg2", "1.5 圈地-金日心巡航 (第二段)", "1.5-Rev Earth–Venus Cruise (Leg 2)", "#818cf8"),
    ("heliocentric_cruise_leg3", "1.5 圈地-金日心巡航 (进近段)", "1.5-Rev Earth–Venus Cruise (Leg 3)", "#a78bfa"),
    ("interplanetary_cruise_2010_pre_tcm1", "2010 地-金巡航 (TCM-1 前)", "2010 Earth–Venus Cruise (Pre-TCM-1)", "#38bdf8"),
    ("interplanetary_cruise_2010_leg1", "2010 地-金巡航 (第一段)", "2010 Earth–Venus Cruise (Leg 1)", "#60a5fa"),
    ("interplanetary_cruise_2010_leg2", "2010 地-金巡航 (第二段)", "2010 Earth–Venus Cruise (Leg 2)", "#818cf8"),
    ("interplanetary_cruise_pre_tcm1", "地-金巡航段 (TCM-1 前)", "Earth–Venus Cruise (Pre-TCM-1)", "#38bdf8"),
    ("interplanetary_cruise_leg1", "地-金日心巡航段 (第一段)", "Earth–Venus Cruise (Leg 1)", "#60a5fa"),
    ("interplanetary_cruise_leg2", "地-金日心巡航段 (第二段)", "Earth–Venus Cruise (Leg 2)", "#818cf8"),
    ("mercury1_flyby", "水星 1 号飞越 (M1GA)", "Mercury-1 Flyby (M1GA)", "#facc15"),
    ("mercury2_flyby", "水星 2 号飞越 (M2GA)", "Mercury-2 Flyby (M2GA)", "#fde047"),
    ("mercury3_flyby", "水星 3 号飞越 (M3GA)", "Mercury-3 Flyby (M3GA)", "#eab308"),
    ("m1ga_mercury", "水星 1 号引力借力 (M1GA)", "Mercury-1 Gravity Assist", "#facc15"),
    ("m2ga_mercury", "水星 2 号引力借力 (M2GA)", "Mercury-2 Gravity Assist", "#fde047"),
    ("m3ga_mercury", "水星 3 号引力借力 (M3GA)", "Mercury-3 Gravity Assist", "#eab308"),
    ("m4ga_mercury", "水星 4 号引力借力 (M4GA)", "Mercury-4 Gravity Assist", "#facc15"),
    ("m5ga_mercury", "水星 5 号引力借力 (M5GA)", "Mercury-5 Gravity Assist", "#fde047"),
    ("m6ga_mercury", "水星 6 号引力借力 (M6GA)", "Mercury-6 Gravity Assist", "#eab308"),
    ("v1ga_venus", "金星 1 号引力借力 (V1GA)", "Venus-1 Gravity Assist", "#fbbf24"),
    ("v2ga_venus", "金星 2 号引力借力 (V2GA)", "Venus-2 Gravity Assist", "#f59e0b"),
    ("ega_earth", "地球引力借力 (EGA)", "Earth Gravity Assist (EGA)", "#38bdf8"),
    ("sep_to_ega", "SEP 电推巡航段 (赴地球借力)", "SEP Cruise to Earth GA", "#22d3ee"),
    ("sep_to_v1ga", "SEP 电推巡航段 (赴 V1GA)", "SEP Cruise to Venus-1 GA", "#22d3ee"),
    ("sep_to_v2ga", "SEP 电推巡航段 (赴 V2GA)", "SEP Cruise to Venus-2 GA", "#06b6d4"),
    ("sep_to_m", "SEP 电推巡航段 (水星共振)", "SEP Mercury Resonance Arc", "#22d3ee"),
    ("sep_to_moi", "SEP 末段赴水星捕获", "SEP Final Mercury Approach", "#0ea5e9"),
    ("mtm_sep", "MTM 转移舱分离滑行", "MTM Separation Approach Coast", "#818cf8"),
    ("moi1_burn", "水星捕获制动 MOI-1", "Mercury Orbit Insertion 1", "#ef4444"),
    ("moi2_burn", "水星周期缩减 MOI-2", "Mercury Period Reduction MOI-2", "#f97316"),
    ("moi3_burn", "水星降轨制动 MOI-3", "Mercury Orbit Lowering MOI-3", "#fb923c"),
    ("moi4_burn", "水星降轨制动 MOI-4", "Mercury Orbit Lowering MOI-4", "#f59e0b"),
    ("moi5_burn", "Mio 分离前降轨 MOI-5", "Pre-Mio Sep Lowering MOI-5", "#f97316"),
    ("moi6_burn", "Mio 分离后降轨 MOI-6", "Post-Mio Lowering MOI-6", "#eab308"),
    ("mercury_capture_orbit", "环水星捕获大椭圆轨", "Mercury Capture Orbit", "#34d399"),
    ("mercury_arrival_descent", "水星引力阱进近段", "Mercury Arrival Descent", "#c084fc"),
    ("mercury_approach", "水星捕获进近段", "Mercury Approach", "#c084fc"),
    ("science_orbit_12h", "12h 环水星极轨科学轨", "12-h Mercury Polar Orbit", "#10b981"),
    ("science_orbit_8h", "8h 环水星拓展科学轨", "8-h Extended Mercury Science Orbit", "#34d399"),
    ("finite_burn_ocm_8h", "周期缩减机动 (OCM-7/8)", "Period Reduction (OCM-7/8)", "#f97316"),
    ("finite_burn_tcm_moi", "MOI 前 B 平面锁定修正", "Pre-MOI B-Plane Lock TCM", "#f59e0b"),
    ("finite_burn_voi1_anomaly", "VOI-1 异常提前关机点火", "VOI-1 Anomaly Aborted Burn", "#ef4444"),
    ("finite_burn_voir1", "VOI-R1 四推力器救援捕获", "VOI-R1 4×23N Rescue Capture", "#ef4444"),
    ("finite_burn_voi", "金星入轨制动 (VOI)", "Venus Orbit Insertion (VOI)", "#ef4444"),
    ("finite_burn_dv4", "2015 DV4 救援瞄准修正", "2015 DV4 Rescue Targeting", "#f97316"),
    ("finite_burn_phasing", "2011 近日点调相点火", "2011 Perihelion Phasing Burn", "#f59e0b"),
    ("finite_burn_ap_trim", "远金点周期微调点火", "Apoapsis Period Trim Burn", "#fb923c"),
    ("finite_burn_alm", "远金点降低机动 (ALM)", "Apocenter Lowering (ALM)", "#f97316"),
    ("finite_burn_pcm", "近金点控制机动 (PCM)", "Pericenter Control (PCM)", "#f59e0b"),
    ("finite_burn_peri_lower", "大气制动入轨降近点 (OBM)", "Aerobraking Entry Burn (OBM)", "#f97316"),
    ("venus_aerobraking_entry", "金星大气制动进入段", "Venus Aerobraking Entry", "#fb7185"),
    ("venus_aerobraking", "金星零推进剂大气制动螺旋", "Venus Aerobraking Spiral", "#f43f5e"),
    ("venus_mapping_orbit", "3.26h 雷达测绘极轨", "3.26-h Polar Radar Orbit", "#38bdf8"),
    ("venus_capture_orbit", "环金星大椭圆捕获轨", "Venus Capture Orbit", "#a78bfa"),
    ("venus_lowering_orbit", "环金星降轨过渡圈", "Venus Lowering Orbit", "#2dd4bf"),
    ("venus_science_orbit", "环金星科学工作轨道", "Venus Science Orbit", "#34d399"),
    ("venus_voi1_flyby_exit", "VOI-1 故障金星飞越离去", "VOI-1 Anomaly Venus Flyby", "#fde047"),
    ("venus_voi1_approach", "VOI-1 金星进近段", "VOI-1 Venus Approach", "#c084fc"),
    ("venus_voir1_approach", "VOI-R1 重返金星进近段", "VOI-R1 Venus Approach", "#c084fc"),
    ("venus_approach", "金星捕获进近段", "Venus Approach", "#c084fc"),
    ("heliocentric_rescue", "5 年 9 圈日心救援轨道", "5-Yr Heliocentric Rescue Orbit", "#818cf8"),
    ("resonance_1_m1_to_m2", "2:1 太阳共振环 (M1→M2)", "2:1 Solar Resonance (M1→M2)", "#60a5fa"),
    ("resonance_2_m2_to_m3", "2:1 太阳共振环 (M2→M3)", "2:1 Solar Resonance (M2→M3)", "#818cf8"),
    ("post_m3_coast_eom", "M3 后滑行至姿控耗尽", "Post-M3 Coast to EOM", "#94a3b8"),
    ("earth_escape", "地球双曲线逃逸段", "Earth Hyperbolic Escape", "#38bdf8"),
    # Mars & Interplanetary Phases (checked first to avoid generic lunar rule collisions)
    ("earth_departure", "地球逃逸离地段", "Earth Hyperbolic Departure", "#38bdf8"),
    ("interplanetary_cruise_pre_dsm", "地火巡航段 (DSM 前)", "Interplanetary Cruise (Pre-DSM)", "#60a5fa"),
    ("finite_burn_tcm1", "首次中途修正 (TCM-1)", "TCM-1 Calibration Burn", "#f59e0b"),
    ("finite_burn_tcm3", "火星进近中途修正 (TCM-3)", "TCM-3 Approach Correction", "#f59e0b"),
    ("finite_burn_dsm", "深空机动 (DSM)", "Deep Space Maneuver (DSM)", "#f97316"),
    ("interplanetary_cruise_post_dsm", "地火巡航段 (DSM 后)", "Interplanetary Cruise (Post-DSM)", "#818cf8"),
    ("interplanetary_cruise", "地火日心巡航段", "Heliocentric Mars Cruise", "#60a5fa"),
    ("finite_burn_tcm4", "火星进近瞄准修正 (TCM-4)", "TCM-4 Approach Targeting", "#f59e0b"),
    ("finite_burn_deflection", "分离后轨道偏置机动", "Post-Sep Orbiter Deflection", "#fb923c"),
    ("finite_burn_orm", "分离后轨道抬升机动 (ORM)", "Orbit Raising Maneuver (ORM)", "#fb923c"),
    ("mars_approach", "火星捕获进近段", "Mars Approach", "#c084fc"),
    ("finite_burn_moi", "近火制动捕获 (MOI)", "Mars Orbit Insertion (MOI)", "#ef4444"),
    ("mars_capture_orbit", "火星大椭圆捕获轨", "Mars Capture Orbit", "#a78bfa"),
    ("mars_aerobraking", "火星大气制动减速段", "Mars Aerobraking Spiral", "#fb7185"),
    ("finite_burn_ab_exit", "大气制动退出修轨机动 (ABX)", "Aerobraking Exit Trim (ABX)", "#f59e0b"),
    ("finite_burn_plane_change", "远火点极轨变倾角机动", "Apoareion Polar Plane Change", "#ec4899"),
    ("mars_polar_capture_orbit", "火星大椭圆极轨过渡段", "Mars Polar Capture Orbit", "#c084fc"),
    ("finite_burn_prm1", "周期缩减机动 PRM-1", "Period Reduction Burn PRM-1", "#f97316"),
    ("finite_burn_prm2", "周期缩减机动 PRM-2", "Period Reduction Burn PRM-2", "#fb923c"),
    ("finite_burn_prm3", "周期缩减机动 PRM-3", "Period Reduction Burn PRM-3", "#f59e0b"),
    ("finite_burn_plm", "近火点降低机动 (PLM)", "Periapsis Lowering (PLM)", "#eab308"),
    ("finite_burn_tsm", "科学轨道过渡机动 (TSM)", "Transition to Science Orbit (TSM)", "#f97316"),
    ("finite_burn_al1", "远火点降低机动 AL-1", "Apoapsis Lowering AL-1", "#f97316"),
    ("finite_burn_al2", "远火点降低机动 AL-2", "Apoapsis Lowering AL-2", "#fb923c"),
    ("finite_burn_al3", "远火点降低机动 AL-3", "Apoapsis Lowering AL-3", "#f59e0b"),
    ("mars_transition_orbit", "火星轨道过渡段", "Mars Transition Orbit", "#2dd4bf"),
    ("mars_science_orbit", "火星科学任务轨道", "Mars Science Orbit", "#34d399"),
    ("finite_burn_poi", "停泊轨道近火制动 (POI)", "2-Sol Parking Orbit Insertion", "#f97316"),
    ("mars_parking_orbit", "2 Sol 极轨停泊侦察轨", "2-Sol Polar Parking Orbit", "#2dd4bf"),
    ("edl_approach_combined", "离轨着陆进近组合段", "EDL Approach (Combined)", "#fb923c"),
    ("edl_entry_descent", "火星大气进入与下降段 (EDL)", "Mars Atmospheric Entry & Descent", "#f97316"),
    ("edl_landing_touchdown", "开伞与动力着陆火星表面", "Parachute & Powered Touchdown", "#ef4444"),
    ("orbiter_post_sep_coast", "环绕器器箭分离后滑行", "Orbiter Post-Separation Coast", "#38bdf8"),
    ("finite_burn_pullup", "环绕器安全升轨机动", "Orbiter Pull-Up Burn", "#f59e0b"),
    ("orbiter_safe_orbit", "环绕器安全过渡轨", "Orbiter Safe Orbit", "#60a5fa"),
    ("finite_burn_roi", "中继轨道制动 (ROI)", "Relay Orbit Insertion (ROI)", "#f97316"),
    ("mars_relay_orbit", "8.2 h 火星中继通信轨", "8.2-h Mars Relay Orbit", "#38bdf8"),
    ("finite_burn_rsoi", "遥感科学轨道制动 (RSOI)", "Remote Sensing Orbit Insertion", "#f97316"),
    ("mars_remote_sensing_orbit", "7.08 h 全球遥感科学轨", "7.08-h Remote Sensing Orbit", "#34d399"),
    ("earth_parking", "地球停泊轨道", "Earth Parking Orbit", "#38bdf8"),
    ("photon_phasing", "Lunar Photon 抬轨调相", "Lunar Photon Apogee Raising", "#0ea5e9"),
    ("phasing_16h", "16h 调相轨道", "16-h Phasing Orbit", "#38bdf8"),
    ("phasing_24h", "24h 调相轨道", "24-h Phasing Orbit", "#0ea5e9"),
    ("phasing_48h", "48h 调相轨道", "48-h Phasing Orbit", "#0284c7"),
    ("high_earth_orbit", "高地球停泊轨道 (HEO)", "High Earth Orbit (HEO)", "#38bdf8"),
    ("stranded", "异常停泊初始轨", "Stranded Initial Orbit", "#f43f5e"),
    ("rescue", "轨道抢救变轨段", "Orbit Rescue Transfer", "#fb7185"),
    ("tli_icps", "ICPS 地月转移点火 (TLI)", "ICPS Trans-Lunar Injection", "#f97316"),
    ("tli_orion_omse", "Orion OMS-E 地月转移点火 (TLI)", "Orion OMS-E TLI", "#f97316"),
    ("tli_centaur", "半人马座地月转移点火 (TLI)", "Centaur Trans-Lunar Injection", "#f97316"),
    ("tli", "地月转移点火 (TLI)", "Trans-Lunar Injection", "#f97316"),
    ("finite_burn_mcc1", "去程中途修正 (MCC-1)", "Mid-Course Correction 1 (MCC-1)", "#f59e0b"),
    ("commissioning_orbit_30x216", "30×216 km 准冻结调试轨", "30×216 km Commissioning Orbit", "#a78bfa"),
    ("finite_burn_moi1", "测绘轨近月点调整 (MOI-1)", "Mapping Perilune Adjust (MOI-1)", "#f59e0b"),
    ("mapping_insertion_transfer", "测绘轨过渡半圈", "Mapping Insertion Transfer", "#38bdf8"),
    ("finite_burn_moi2", "测绘轨圆化机动 (MOI-2)", "Mapping Circularization (MOI-2)", "#f97316"),
    ("mapping_orbit_50x50", "50×50 km 极轨科学测绘轨", "50×50 km Polar Mapping Orbit", "#34d399"),
    ("finite_burn_lcm1", "飞越前轨道修正 (LCM-1)", "Pre-Swingby Correction (LCM-1)", "#f59e0b"),
    ("lunar_swingby", "月球引力借力飞越段", "Lunar Gravity-Assist Swingby", "#a78bfa"),
    ("lgalro_rev1_3", "三圈高倾角 LGALRO 驻留轨", "3-Rev High-Inclination LGALRO", "#2dd4bf"),
    ("finite_burn_lcm2", "远地点南极凯布斯瞄准 (LCM-2)", "Apogee Cabeus Targeting (LCM-2)", "#f97316"),
    ("lunar_impact_approach", "月球南极撞击进近段", "Lunar South-Pole Impact Approach", "#38bdf8"),
    ("finite_burn_braking", "牧羊犬号分离制动点火", "S-S/C Post-Sep Braking Burn", "#f43f5e"),
    ("ssc_plume_impact", "牧羊犬号穿越羽流撞击段", "S-S/C Ejecta Plume Impact", "#fb7185"),
    ("centaur_ballistic_impact", "半人马座末级弹道撞击段", "Centaur Ballistic Impact", "#f97316"),
    ("finite_burn_otc1", "去程轨道修正 OTC-1", "Outbound Trajectory Correction 1", "#f59e0b"),
    ("finite_burn_otc4", "DRO 转移途中修正 OTC-4", "DRO Transit Correction (OTC-4)", "#f59e0b"),
    ("finite_burn_opf", "去程动力飞越点火 (OPF)", "Outbound Powered Flyby (OPF)", "#f97316"),
    ("dro_transfer_inbound", "OPF 至 DRO 转移段", "OPF-to-DRO Transfer", "#38bdf8"),
    ("finite_burn_dri", "DRO 入轨点火 (DRI)", "DRO Insertion (DRI)", "#f97316"),
    ("dro_lunar_orbit", "月球远距离逆行轨道 (DRO)", "Lunar Distant Retrograde Orbit", "#2dd4bf"),
    ("finite_burn_drd", "DRO 离轨点火 (DRD)", "DRO Departure (DRD)", "#fb7185"),
    ("dro_departure_transit", "DRO 离轨返月段", "DRO Departure Transit", "#a78bfa"),
    ("finite_burn_rpf", "返程动力飞越点火 (RPF)", "Return Powered Flyby (RPF)", "#e11d48"),
    ("lunar_flyby_free_return", "月背自由返回飞越段", "Far-Side Free-Return Flyby", "#a78bfa"),
    ("finite_burn_rtc", "返程轨道修正 (RTC)", "Return Trajectory Correction", "#f59e0b"),
    ("entry_approach", "再入走廊进近段", "Earth Entry Approach", "#f43f5e"),
    ("translunar", "地月转移滑行段", "Translunar Coast", "#60a5fa"),
    ("blt_outbound", "BLT 出发远地点段", "BLT Outbound to Apogee", "#60a5fa"),
    ("blt_wsb", "弱稳定边界 WSB 滑行段", "WSB Coast", "#a78bfa"),
    ("blt_inbound", "BLT 返回地月段", "BLT Inbound to Moon", "#38bdf8"),
    ("blt_final", "NRHO 近月点进近段", "NRHO Perilune Approach", "#818cf8"),
    ("nrho_post_nim", "NRHO 入轨过渡段", "NRHO Post-NIM Coast", "#2dd4bf"),
    ("nrho_9_2", "9:2 南 L2 NRHO 工作轨", "9:2 Southern L2 NRHO", "#34d399"),
    ("finite_burn_nim", "NRHO 入轨制动 (NIM)", "NRHO Insertion (NIM)", "#f97316"),
    ("finite_burn_icm", "入轨清理机动 (ICM-1)", "Insertion Cleanup (ICM-1)", "#fb923c"),
    ("finite_burn_omm", "NRHO 轨道维持 (OMM)", "NRHO Maintenance (OMM)", "#eab308"),
    ("lunar_orbit_rendezvous_wait", "环月等待与交会对接轨", "Lunar Orbit Wait & Rendezvous", "#34d399"),
    ("tei1_phasing_orbit", "月地入射调相椭圆轨", "TEI-1 Phasing Orbit", "#f472b6"),
    ("finite_burn_tei1", "首次月地入射 (TEI-1)", "Trans-Earth Injection 1 (TEI-1)", "#f43f5e"),
    ("finite_burn_tei2b", "月地离月修正 (TEI-2b)", "Transearth Departure Trim (TEI-2b)", "#e11d48"),
    ("finite_burn_tei2", "二次月地入射 (TEI-2)", "Trans-Earth Injection 2 (TEI-2)", "#e11d48"),
    ("finite_burn_ret_tcm", "月地返回中途修正 (TCM)", "Transearth Return TCM", "#f59e0b"),
    ("finite_burn_avoidance_sel1", "轨返分离规避点火", "Post-Sep Avoidance Burn", "#fb923c"),
    ("finite_burn_sel1_inj", "日地 L1 转移注入", "SEL1 Transfer Injection", "#f97316"),
    ("finite_burn_tcm_sel1", "日地 L1 转移中途修正", "SEL1 Transfer TCM", "#f59e0b"),
    ("finite_burn_sel1_hoi", "日地 L1 入轨机动 (HOI)", "SEL1 Orbit Insertion (HOI)", "#ec4899"),
    ("sel1_transfer", "日地 L1 转移滑行段", "Sun-Earth L1 Transfer", "#38bdf8"),
    ("sel1_halo_orbit", "日地 L1 周期驻留轨", "Sun-Earth L1 Periodic Orbit", "#22d3ee"),
    ("finite_burn_sel1_dep", "日地 L1 离轨返回机动", "SEL1 Departure Burn", "#fb7185"),
    ("sel1_return_transfer", "日地 L1 返回地月段", "SEL1 Return to Earth-Moon", "#818cf8"),
    ("finite_burn_flyby_trim", "月球借力飞越修正", "Lunar Flyby Trim Burn", "#c084fc"),
    ("cislunar_dro_transfer", "地月空间 DRO 转移段", "Cislunar DRO Transfer", "#60a5fa"),
    ("finite_burn_dro_tcm", "DRO 转移中途修正", "DRO Transfer TCM", "#f59e0b"),
    ("finite_burn_droi", "DRO 入轨机动 (DROI)", "DRO Insertion (DROI)", "#f97316"),
    ("dro_extended_ops", "地月 DRO 拓展工作轨", "Earth-Moon DRO Extended Ops", "#2dd4bf"),
    ("finite_burn_tcm", "中途轨道修正 (TCM)", "Trajectory Correction (TCM)", "#f59e0b"),
    ("tcm_out", "去程中途修正 (TCM)", "Outbound TCM", "#f59e0b"),
    ("tcm", "中途轨道修正 (TCM)", "Trajectory Correction", "#f59e0b"),
    ("flyby", "近月飞越段", "Lunar Flyby", "#a78bfa"),
    ("swingby", "月球借力飞越段", "Lunar Swingby", "#a78bfa"),
    ("pc2", "PC+2 应急返航点火", "PC+2 Abort Burn (LMDE)", "#ef4444"),
    ("loi1", "近月制动 LOI-1", "Lunar Orbit Insertion 1", "#f97316"),
    ("loi2", "环月圆化 LOI-2", "LOI-2 Circularization", "#fb923c"),
    ("loi3", "环月降轨 LOI-3", "LOI-3 Maneuver", "#fdba74"),
    ("loi", "近月制动捕获 (LOI)", "Lunar Orbit Insertion", "#f97316"),
    ("capture", "月球捕获过渡轨", "Lunar Capture Orbit", "#c084fc"),
    ("hoi", "Halo 入轨机动 (HOI)", "Halo Orbit Insertion", "#f97316"),
    ("halo", "地月 L2 Halo 轨道", "Earth-Moon L2 Halo", "#34d399"),
    ("dro_a_long_term_ops", "DRO-A 长期在轨驻留", "DRO-A Long-Term Ops", "#2dd4bf"),
    ("dro_b_companion_dro", "DRO-B 分离后伴飞段", "DRO-B Companion DRO", "#38bdf8"),
    ("finite_burn_drob_dep", "DRO-B 离轨转 3:2 共振点火", "DRO-B Departure Burn", "#f97316"),
    ("dro_b_3_2_resonant_patrol", "DRO-B 地月 3:2 共振巡游轨", "DRO-B 3:2 Resonant Patrol", "#a78bfa"),
    ("finite_burn_sm_avoidance", "服务舱轨返分离规避点火", "SM Avoidance Burn", "#fb923c"),
    ("sm_phasing_orbit", "服务舱地球大椭圆调相轨", "SM Earth Phasing Orbit", "#38bdf8"),
    ("sm_eml2_transfer", "服务舱赴地月 L2 转移段", "SM to EML2 Transfer", "#60a5fa"),
    ("eml2_lissajous_orbit", "地月 L2 Lissajous/Halo 轨", "EML2 Lissajous Orbit", "#22d3ee"),
    ("eml2_to_moon_return", "地月 L2 重返月球转移段", "EML2 Return to Moon", "#818cf8"),
    ("extended_lunar_orbit", "拓展 200 km 环月试验轨", "Extended Lunar Orbit", "#34d399"),
    ("dro", "远距离逆行轨道 (DRO)", "Distant Retrograde Orbit", "#2dd4bf"),
    ("elfo_ce6_relay_orbit", "24h 冻结轨中继工作段 (嫦娥六号)", "24-h ELFO CE-6 Relay Ops", "#2dd4bf"),
    ("finite_burn_elfo_trim", "24h 冻结轨定轨微调", "24-h ELFO Trim Burn", "#f59e0b"),
    ("finite_burn_om_trim", "环月轨道维持修正", "Lunar Orbit Maintenance", "#eab308"),
    ("finite_burn_deorbit", "受控离轨撞月点火", "Controlled Deorbit Burn", "#ef4444"),
    ("controlled_lunar_impact", "受控离轨撞月段", "Controlled Lunar Impact", "#f43f5e"),
    ("powered_descent_landing", "动力下降与月面软着陆", "Powered Descent & Soft Landing", "#f97316"),
    ("elfo", "24h 环月大椭圆冻结轨", "24-h Lunar ELFO", "#34d399"),
    ("lunar_orbit", "环月工作轨道", "Lunar Orbit", "#34d399"),
    ("lunar_work", "环月科学工作轨", "Lunar Working Orbit", "#34d399"),
    ("descent", "动力下降准备轨", "Descent Prep Orbit", "#eab308"),
    ("tei", "月地返回点火 (TEI)", "Trans-Earth Injection", "#f43f5e"),
    ("transearth", "月地返回滑行段", "Transearth Coast", "#818cf8"),
    ("return", "自由返回地球段", "Earth Return Leg", "#818cf8"),
    ("entry", "再入走廊段", "Earth Entry Corridor", "#f43f5e"),
    # Mars Wave 1, Solar/L1-L2 Wave 1, Solar/Helio Wave 2 & Lunar Modern Wave 1
    ("cislunar_flyby_escape", "地月飞掠逃逸段", "Cislunar Flyby & Escape", "#38bdf8"),
    ("cislunar_transfer", "地月转移飞行段", "Cislunar Transfer", "#60a5fa"),
    ("coronal_perihelion_orbit", "日冕近日点探测轨", "Coronal Perihelion Orbit", "#f59e0b"),
    ("earth_trailing_heliocentric", "尾随地球日心轨", "Earth-Trailing Heliocentric", "#22d3ee"),
    ("heliocentric_cruise", "日心巡航段", "Heliocentric Cruise", "#38bdf8"),
    ("heliocentric_leading", "前导地球日心轨 (STEREO-A)", "Earth-Leading Heliocentric", "#10b981"),
    ("heliocentric_trailing", "尾随地球日心轨 (STEREO-B)", "Earth-Trailing Heliocentric", "#06b6d4"),
    ("inclined_heliocentric", "大倾角日心探测轨", "Inclined Heliocentric Orbit", "#a78bfa"),
    ("interplanetary_cruise", "行星际巡航段", "Interplanetary Cruise", "#60a5fa"),
    ("interplanetary_flyby", "行星际飞越段", "Interplanetary Flyby", "#f97316"),
    ("l2_loiter_and_mars_cruise", "日地 L2 驻留与赴火巡航", "Sun-Earth L2 Loiter & Mars Cruise", "#fb7185"),
    ("lunar_resonant_heo", "月球共振高椭圆轨 (TESS)", "Lunar-Resonant HEO (TESS)", "#2dd4bf"),
    ("mars_cruise", "地火转移巡航段", "Earth-Mars Cruise", "#ef4444"),
    ("solar_polar_orbit", "太阳极区大倾角轨", "Solar Polar Orbit", "#eab308"),
    ("sun_earth_l1_halo", "日地 L1 Halo 轨道", "Sun-Earth L1 Halo Orbit", "#f59e0b"),
    ("sun_earth_l1_halo_return", "日地 L1 Halo 与返回段", "Sun-Earth L1 Halo & Return", "#fb923c"),
    ("sun_earth_l1_lissajous", "日地 L1 Lissajous 轨道", "Sun-Earth L1 Lissajous Orbit", "#facc15"),
    ("sun_earth_l2_halo", "日地 L2 Halo 轨道", "Sun-Earth L2 Halo Orbit", "#34d399"),
    ("sun_earth_l2_lissajous", "日地 L2 Lissajous 轨道", "Sun-Earth L2 Lissajous Orbit", "#10b981"),
    ("sun_earth_l2_transfer", "日地 L2 转移段", "Sun-Earth L2 Transfer", "#818cf8"),
]


def phase_meta(phase: str) -> dict[str, str]:
    p_low = phase.lower()
    for key, cn, en, color in PHASE_STYLE_RULES:
        if key in p_low:
            return {"id": phase, "name_cn": cn, "name_en": en, "color": color}
    return {"id": phase, "name_cn": phase, "name_en": phase, "color": "#94a3b8"}


CN_MISSION_PROFILES: dict[str, dict[str, Any]] = {
    "01_CE1": {
        "name_cn": "嫦娥一号",
        "name_en": "Chang'e-1",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2007-051A",
        "year": 2007,
        "launch_utc": "2007-10-24T10:05:05Z",
        "launch_vehicle": "长征三号甲 (LM-3A)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "三圈调相地月转移 + 200 km 极轨圆轨道",
        "orbit_type_en": "Multi-Rev Phasing Transfer + 200 km Polar Circular Orbit",
        "description_cn": (
            "中国首颗绕月人造卫星。受长征三号甲运载能力限制，嫦娥一号采用创新的 16h → 24h → 48h 地球大椭圆调相轨道，"
            "在三次近地点加速后于 2007 年 10 月 31 日进入地月转移轨道；经三次近月制动后进入 200 km 高度、90° 倾角环月极轨圆轨道，"
            "最终于 2009 年 3 月受控撞月。"
        ),
        "spacecraft": {
            "initial_mass_kg": 2350.0,
            "dry_mass_kg": 1150.0,
            "area_m2": 14.0,
            "engine_name": "490 N 双组元主发动机",
            "main_thrust_n": 490.0,
            "isp_s": 309.0,
            "tcm_thrust_n": 490.0,
            "tcm_isp_s": 309.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "地月转移入轨 (TLI)", "historical": "2007-10-31 09:28 UTC", "reconstructed": "与历史历元严格对齐"},
            {"metric": "首次近月制动 (LOI-1)", "historical": "2007-11-05 03:15 UTC", "reconstructed": "飞行 4.74 天到达近月点"},
            {"metric": "目标环月工作轨道", "historical": "200 × 200 km, i = 90°", "reconstructed": "HPOP 7D 有限推力分级制动入轨"},
        ],
        "references": [
            {"title": "Overview of Earth-Moon Transfer Trajectory Modeling and Design (CMES, 2022)", "url": "https://doi.org/10.32604/cmes.2022.022585"},
            {"title": "Real time monitoring the orbit insertion of Chang'E-1 lunar mission (CJSS, 2011)", "url": "https://doi.org/10.11728/cjss2011.03.330"},
        ],
    },
    "02_CE2": {
        "name_cn": "嫦娥二号",
        "name_en": "Chang'e-2",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2010-050A",
        "year": 2010,
        "launch_utc": "2010-10-01T10:59:57Z",
        "launch_vehicle": "长征三号丙 (LM-3C)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "直接地月转移 + 100 km 环月极轨（后续拓展日地 L2 与图塔蒂斯飞越）",
        "orbit_type_en": "Direct Lunar Transfer + 100 km Polar Orbit",
        "description_cn": (
            "中国探月工程二期技术先导星，首次由长征三号丙直接送入近地点 212.8 km、远地点 38 万 km 的直接地月转移轨道，"
            "将地月飞行时间缩短至约 4.7 天；经 12h → 3.5h → 100 km 三次近月制动进入 100 km 极轨圆轨道，为嫦娥三号虹湾着陆区开展高分辨率成像，"
            "后续拓展飞赴日地 L2 点并近距飞越 4179 号小行星图塔蒂斯。"
        ),
        "spacecraft": {
            "initial_mass_kg": 2480.0,
            "dry_mass_kg": 1180.0,
            "area_m2": 14.0,
            "engine_name": "490 N 双组元主发动机",
            "main_thrust_n": 490.0,
            "isp_s": 309.0,
            "tcm_thrust_n": 490.0,
            "tcm_isp_s": 309.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与直接 TLI", "historical": "2010-10-01 10:59:57 UTC", "reconstructed": "hp = 212.8 km, i = 28.5°"},
            {"metric": "首次近月制动 (LOI-1)", "historical": "2010-10-06 03:06 UTC", "reconstructed": "12h → 3.5h → 100 km 三级制动"},
            {"metric": "目标环月工作轨道", "historical": "100 × 100 km, i = 90°", "reconstructed": "HPOP 7D 有限推力收敛"},
        ],
        "references": [
            {"title": "嫦娥二号卫星高可靠高精度变轨控制技术 (中国科学:技术科学, 2013)", "url": "https://doi.org/10.1360/092013-478"},
            {"title": "嫦娥二号卫星非对称降轨控制技术 (中国科学:技术科学, 2011)", "url": "https://doi.org/10.1360/ze2011-41-10-1336"},
        ],
    },
    "03_CE3": {
        "name_cn": "嫦娥三号",
        "name_en": "Chang'e-3",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2013-070A",
        "year": 2013,
        "launch_utc": "2013-12-01T17:30:00Z",
        "launch_vehicle": "长征三号乙改二型 (LM-3B/G2)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "直接地月转移 + 100 km 环月 + 100×15 km 动力下降准备轨",
        "orbit_type_en": "Direct Lunar Transfer + 100×15 km Descent Prep Orbit",
        "description_cn": (
            "中国首次实现地外天体软着陆与巡视探测（玉兔号月球车）。探测器总重 3780 kg，搭载 7500 N 变推力主发动机，"
            "直飞地月转移约 4.7 天后一次大推力近月制动直接进入 100 km 环月圆轨道，随后变轨进入 100×15 km 椭圆动力下降准备轨道，"
            "最终在月球雨海西北虹湾地区平稳软着陆。"
        ),
        "spacecraft": {
            "initial_mass_kg": 3780.0,
            "dry_mass_kg": 1200.0,
            "area_m2": 18.0,
            "engine_name": "YF-36 7500 N 变推力发动机",
            "main_thrust_n": 7500.0,
            "isp_s": 300.0,
            "tcm_thrust_n": 150.0,
            "tcm_isp_s": 290.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与直接 TLI", "historical": "2013-12-01 17:30:00 UTC", "reconstructed": "hp = 210 km, i = 28.5°"},
            {"metric": "近月制动 (LOI)", "historical": "2013-12-06 09:53 UTC", "reconstructed": "7500 N 单次大推力捕获入 100 km 圆轨"},
            {"metric": "动力下降准备轨", "historical": "100 × 15 km", "reconstructed": "4.14 天后霍曼降近月点至 15 km"},
        ],
        "references": [
            {"title": "The Orbital Design and Control Strategy of Chang'e-3 Soft-landing (2015)", "url": "https://doi.org/10.2991/icsste-15.2015.212"},
            {"title": "Reconstructing the landing trajectory of the CE-3 lunar probe (RAA, 2014)", "url": "https://doi.org/10.1088/1674-4527/14/12/003"},
        ],
    },
    "04_CE5T1": {
        "name_cn": "嫦娥五号 T1",
        "name_en": "Chang'e-5T1",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2014-065A",
        "year": 2014,
        "launch_utc": "2014-10-23T18:00:04Z",
        "launch_vehicle": "长征三号丙改二型 (LM-3C/G2)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "地月自由返回轨道 + 第二宇宙速度跳跃式再入",
        "orbit_type_en": "Lunar Free-Return Trajectory + Skip Reentry",
        "description_cn": (
            "嫦娥五号再入返回飞行试验器（“小飞”）。采用经典地月 8 字形自由返回轨道，飞越月球背面近月点约 12,000 km 后无需大推力制动自动返回地球，"
            "在约 8 天总飞行后以接近第二宇宙速度验证半弹道跳跃式大气再入，服务舱随后拓展飞往地月 L2 点及环月轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 2450.0,
            "dry_mass_kg": 1100.0,
            "area_m2": 16.0,
            "engine_name": "490 N 服务舱主发动机",
            "main_thrust_n": 490.0,
            "isp_s": 309.0,
            "tcm_thrust_n": 20.0,
            "tcm_isp_s": 290.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与入轨", "historical": "2014-10-23 18:00:04 UTC", "reconstructed": "hp = 209 km, i = 28.5°"},
            {"metric": "近月飞越高度", "historical": "~12,000 km", "reconstructed": "地月旋转系典型 8 字自由返回"},
            {"metric": "返回地球再入时刻", "historical": "2014-10-31 22:18:08 UTC", "reconstructed": "约 8.18 天精准命中再入走廊"},
        ],
        "references": [
            {"title": "Scheme design of the CHANG'E-5T1 extended mission (CJA, 2018)", "url": "https://doi.org/10.1016/j.cja.2018.04.012"},
            {"title": "Chang'E-5T Orbit Determination Using Onboard GPS Observations (Sensors, 2017)", "url": "https://doi.org/10.3390/s17061260"},
        ],
    },
    "05_Queqiao": {
        "name_cn": "鹊桥号中继星",
        "name_en": "Queqiao Relay",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2018-045A",
        "year": 2018,
        "launch_utc": "2018-05-20T21:28:00Z",
        "launch_vehicle": "长征四号丙 (LM-4C)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "月球近距借力 + 地月 L2 点 Halo 使命轨道",
        "orbit_type_en": "Lunar Swingby + Earth-Moon L2 Halo Orbit",
        "description_cn": (
            "人类首颗运行于地月拉格朗日 L2 点 Halo 轨道的通信中继卫星，为嫦娥四号月球背面软着陆提供全天候地月测控与数传链路。"
            "卫星在 5 月 25 日以约 100 km 近月高度实施月球引力借力并配合制动进入地月 L2 转移流形，6 月 14 日完成 Halo 捕获机动（HOI）稳定绕飞 L2 点。"
        ),
        "spacecraft": {
            "initial_mass_kg": 448.7,
            "dry_mass_kg": 250.0,
            "area_m2": 6.0,
            "engine_name": "4×20 N 轨控推力器组 (80 N)",
            "main_thrust_n": 80.0,
            "isp_s": 295.0,
            "tcm_thrust_n": 40.0,
            "tcm_isp_s": 295.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "近月借力制动", "historical": "2018-05-25 13:32 UTC (~100 km)", "reconstructed": "近月 100 km 借力进入 L2 流形"},
            {"metric": "Halo 入轨机动 (HOI)", "historical": "2018-06-14 03:06 UTC", "reconstructed": "稳定绕飞地月 L2 点"},
            {"metric": "Halo 轨道特征", "historical": "Az ≈ 13,000 km", "reconstructed": "旋转系清晰呈现三维 Halo 轨迹"},
        ],
        "references": [
            {"title": "中国已发射月球探测任务轨道设计论文库 — 05_鹊桥号与龙江一二号", "url": "https://doi.org/10.1360/SSPMA-2019-0061"},
        ],
    },
    "06_CE4": {
        "name_cn": "嫦娥四号",
        "name_en": "Chang'e-4",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2018-103A",
        "year": 2018,
        "launch_utc": "2018-12-07T18:23:34Z",
        "launch_vehicle": "长征三号乙改三型 (LM-3B/G3)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "直接地月转移 + 100 km 环月极轨 + 100×15 km 降轨",
        "orbit_type_en": "Direct Lunar Transfer + Far-Side Descent Prep Orbit",
        "description_cn": (
            "人类首次实现月球背面软着陆与巡视探测（南极-艾特肯盆地冯·卡门撞击坑，玉兔二号月球车）。"
            "延续嫦娥三号高精度直接地月转移与 7500 N 变推力近月捕获构型，在鹊桥号地月 L2 中继支持下完成月背精准着陆。"
        ),
        "spacecraft": {
            "initial_mass_kg": 3780.0,
            "dry_mass_kg": 1200.0,
            "area_m2": 18.0,
            "engine_name": "YF-36 7500 N 变推力发动机",
            "main_thrust_n": 7500.0,
            "isp_s": 308.0,
            "tcm_thrust_n": 150.0,
            "tcm_isp_s": 290.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与直接 TLI", "historical": "2018-12-07 18:23:34 UTC", "reconstructed": "hp = 200 km, i = 28.5°"},
            {"metric": "近月制动 (LOI)", "historical": "2018-12-12 08:45 UTC", "reconstructed": "100 km 环月圆轨道捕获"},
            {"metric": "动力下降准备轨", "historical": "100 × 15 km", "reconstructed": "精准降近月点至 15 km"},
        ],
        "references": [
            {"title": "中国已发射月球探测任务轨道设计论文库 — 06_嫦娥四号", "url": "https://doi.org/10.1007/s11431-019-9514-6"},
        ],
    },
    "07_CE5": {
        "name_cn": "嫦娥五号",
        "name_en": "Chang'e-5",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2020-087A",
        "year": 2020,
        "launch_utc": "2020-11-23T20:30:00Z",
        "launch_vehicle": "长征五号遥五 (LM-5 Y5)",
        "launch_site": "文昌航天发射场",
        "orbit_type_cn": "全周期采样返回 + 日地 L1 周期轨 + 月球飞越 + 地月 DRO 拓展",
        "orbit_type_en": "Full Lunar Sample Return + Sun-Earth L1 + Lunar Flyby + DRO Extended",
        "description_cn": (
            "中国首次无人月球采样返回任务，四器组合起飞总重 8200 kg。主任务（23 天）经 3000 N 主发动机两次近月制动进入 200 km 环月轨道，"
            "完成着陆采样与首次无人月球轨道交会对接后，由 4×150 N 推力器分两次月地入射（TEI-1/2）携 1731 g 月壤返回地球 5000 km 高度轨返分离。"
            "轨返分离后，轨道器开展约 420 天拓展任务：实施规避机动飞赴约 150 万公里外的日地 L1 点驻留，随后离轨飞越月球并进入人类首个地月空间远距离逆行轨道（DRO）。"
        ),
        "spacecraft": {
            "initial_mass_kg": 8200.0,
            "dry_mass_kg": 2400.0,
            "area_m2": 24.0,
            "engine_name": "3000 N 轨道器主发动机",
            "main_thrust_n": 3000.0,
            "isp_s": 310.0,
            "tcm_thrust_n": 150.0,
            "tcm_isp_s": 295.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与 TLI", "historical": "2020-11-23 20:30:00 UTC", "reconstructed": "hp = 200 km, i = 28.5°"},
            {"metric": "近月制动 LOI-1 / LOI-2", "historical": "2020-11-28 12:58 / 11-29 12:23 UTC", "reconstructed": "7.8h 过渡轨 → 200 km 圆轨"},
            {"metric": "环月工作轨道", "historical": "200 × 200 km, i = 43.7°", "reconstructed": "3000 N 有限推力精准入轨"},
        ],
        "references": [
            {"title": "中国已发射月球探测任务轨道设计论文库 — 07_嫦娥五号", "url": "https://doi.org/10.1093/nsr/nwab188"},
        ],
    },
    "08_DRO_AB": {
        "name_cn": "DRO-A / B 双星",
        "name_en": "DRO-A / B",
        "country": "中国",
        "agency": "CAS (中科院)",
        "cospar_id": "2024-048A",
        "year": 2024,
        "launch_utc": "2024-03-13T12:51:00Z",
        "launch_vehicle": "长征二号丙 / 远征一号 S (LM-2C/YZ-1S)",
        "launch_site": "西昌卫星发射中心",
        "orbit_type_cn": "异常初始轨多圈抢救变轨 + 地月远距离逆行轨道 (DRO)",
        "orbit_type_en": "Anomaly Rescue Transfer + Distant Retrograde Orbit (DRO)",
        "description_cn": (
            "中国科学院地月空间远距离逆行轨道（DRO）先导试验双星。发射时因远征一号 S 上面级飞行异常，双星滞留于 525 × 134,000 km 异常大椭圆轨道；"
            "飞控团队历经 123 天，利用星载 80 N 推力器组实施多圈近地点抢救加速与月球借力，奇迹般将双星送入稳定的地月空间 DRO 轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 550.0,
            "dry_mass_kg": 220.0,
            "area_m2": 6.0,
            "engine_name": "80 N 轨道抢救推力器组",
            "main_thrust_n": 80.0,
            "isp_s": 295.0,
            "tcm_thrust_n": 40.0,
            "tcm_isp_s": 295.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "异常滞留初始轨道", "historical": "525 × 134,000 km", "reconstructed": "真实初始滞留轨道起算"},
            {"metric": "首次抢救点火 (RB1)", "historical": "2024-03-18 04:42 UTC", "reconstructed": "多圈近地点抬高远地点"},
            {"metric": "DRO 目标轨道入轨", "historical": "2024-07-15 (总历时 123 天)", "reconstructed": "地月旋转系稳定逆行 DRO 环绕"},
        ],
        "references": [
            {"title": "中国已发射月球探测任务轨道设计论文库 — 08_DRO-A_B_L", "url": "https://doi.org/10.1007/s42064-024-0210-1"},
        ],
    },
    "09_Queqiao2": {
        "name_cn": "鹊桥二号中继星",
        "name_en": "Queqiao-2 Relay",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2024-051A",
        "year": 2024,
        "launch_utc": "2024-03-20T00:31:28Z",
        "launch_vehicle": "长征八号遥三 (LM-8 Y3)",
        "launch_site": "文昌航天发射场",
        "orbit_type_cn": "直接地月转移 + 24 小时环月大椭圆冻结轨道 (ELFO)",
        "orbit_type_en": "Direct Lunar Transfer + 24-h Elliptical Lunar Frozen Orbit",
        "description_cn": (
            "探月工程四期核心中继通信星（同时搭载天都一号、天都二号通导技术试验星）。"
            "直飞地月转移约 4.7 天后捕获入轨，最终精准进入近月点 300 km、远月点约 15,728 km、倾角 54.8°、近月点幅角 90° 的 24 小时环月大椭圆冻结轨道（ELFO），"
            "远月点长期悬停于月球南极上空，为嫦娥六号、七号、八号提供高仰角长弧段通信保障。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1200.0,
            "dry_mass_kg": 550.0,
            "area_m2": 10.0,
            "engine_name": "490 N 双组元主发动机",
            "main_thrust_n": 490.0,
            "isp_s": 309.0,
            "tcm_thrust_n": 80.0,
            "tcm_isp_s": 295.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与直接 TLI", "historical": "2024-03-20 00:31:28 UTC", "reconstructed": "hp = 200 km, i = 28.5°"},
            {"metric": "近月制动 (LOI)", "historical": "2024-03-24 16:46 UTC", "reconstructed": "精准捕获入 24h 冻结轨道"},
            {"metric": "目标 ELFO 轨道", "historical": "300 × 15,728 km, i = 54.8°, ω = 90°", "reconstructed": "周期 24h，南极长弧段覆盖"},
        ],
        "references": [
            {"title": "中国已发射月球探测任务轨道设计论文库 — 09_鹊桥二号与天都一二号", "url": "https://doi.org/10.1007/s11431-024-2700-2"},
        ],
    },
    "10_CE6": {
        "name_cn": "嫦娥六号",
        "name_en": "Chang'e-6",
        "country": "中国",
        "agency": "CNSA",
        "cospar_id": "2024-083A",
        "year": 2024,
        "launch_utc": "2024-05-03T09:27:00Z",
        "launch_vehicle": "长征五号遥八 (LM-5 Y8)",
        "launch_site": "文昌航天发射场",
        "orbit_type_cn": "重型直接地月转移 + 200 km 逆行环月轨道 (i = 136.5°)",
        "orbit_type_en": "Heavy Direct Transfer + 200 km Retrograde Lunar Orbit",
        "description_cn": (
            "人类首次月球背面采样返回任务（同时搭载巴基斯坦立方星 ICUBE-Q）。受月背南极-艾特肯盆地阿波罗撞击坑光照与着陆几何约束，"
            "嫦娥六号创新采用 136.5° 倾角环月逆行轨道设计，经三次近月制动进入 200 km 逆行圆轨，成功采回 1935.3 g 月背样品并安全返回内蒙古四子王旗。"
        ),
        "spacecraft": {
            "initial_mass_kg": 8200.0,
            "dry_mass_kg": 2400.0,
            "area_m2": 24.0,
            "engine_name": "3000 N 轨道器主发动机",
            "main_thrust_n": 3000.0,
            "isp_s": 310.0,
            "tcm_thrust_n": 150.0,
            "tcm_isp_s": 295.0,
            "cr": 1.3,
            "cd": 2.2,
        },
        "target_benchmarks": [
            {"metric": "发射与直接 TLI", "historical": "2024-05-03 09:27:00 UTC", "reconstructed": "hp = 200 km, i = 23.3°"},
            {"metric": "近月制动 LOI-1", "historical": "2024-05-08 02:12 UTC", "reconstructed": "12h → 4h → 200 km 三级逆行制动"},
            {"metric": "环月工作轨道", "historical": "200 × 200 km, i = 136.5° (逆行)", "reconstructed": "3000 N 有限推力精准入逆行轨"},
        ],
        "references": [
            {"title": "中国已发射月球探测任务轨道设计论文库 — 10_嫦娥六号", "url": "https://doi.org/10.1093/nsr/nwae328"},
        ],
    },
}

APOLLO_DESCRIPTIONS: dict[str, tuple[str, str, str]] = {
    "APOLLO_08": (
        "1968-118A",
        "自由返回去程 + 10 圈环月轨道 + 月地返回",
        "人类首次离开近地轨道并环绕另一颗天体的载人航天任务（博尔曼、洛威尔、安德斯）。土星五号 S-IVB J-2 点火进入地月自由返回转移轨，SPS 主发动机执行 LOI-1/2 进入约 111 km 环月轨道绕飞 10 圈，随后 TEI 点火安全返回地球。",
    ),
    "APOLLO_10": (
        "1969-043A",
        "全系统登月彩排（CSM + LM 环月分离近月演练）",
        "阿波罗 11 号登月前的全流程彩排任务。首次携带完整登月舱（Snoopy）飞赴月球，在环月轨道完成指挥服务舱与登月舱分离、下降至距月面 14.4 km 侦察静海着陆区并完成环月交会对接后安全返航。",
    ),
    "APOLLO_11": (
        "1969-059A",
        "人类首次载人登月（静海基地）",
        "人类航天史里程碑（阿姆斯特朗、奥尔德林、柯林斯）。S-IVB J-2 执行 335 s 有限推力 TLI，SPS 执行 LOI-1/LOI-2 进入约 101×123 km 逆行环月轨；登月舱“鹰号”着陆静海并起飞对接后，SPS 点火 TEI 精准命中 -6.48° 地球再入走廊。",
    ),
    "APOLLO_12": (
        "1969-099A",
        "混合非自由返回转移 + 风暴洋精准登月",
        "首次采用混合轨道（Hybrid Trajectory）实现高精度定点着陆，登月舱着陆点距 1967 年勘测者 3 号仅约 163 米。任务总时长约 10.2 天，验证了阿波罗后期精细月面导航能力。",
    ),
    "APOLLO_13": (
        "1970-029A",
        "服务舱氧罐爆炸 + 登月舱下降发动机 PC+2 应急自由返回",
        "航天史上最著名的太空救援。在去程服务舱二号液氧罐爆炸失去 SPS 动力后，机组以登月舱“水瓶座”作为救生艇，绕过月球背面 254 km 近月点后 2 小时利用 TRW LMDE（43.9 kN）实施 242 s 的 PC+2 加速机动缩短返航时间并精准命中地球再入走廊。",
    ),
    "APOLLO_14": (
        "1971-008A",
        "弗拉·毛罗高地载人登月",
        "阿波罗 13 号事故后的重返月球任务，着陆目标直指原定弗拉·毛罗（Fra Mauro）月球高地，成功采集雨海盆地古老撞击溅射物样本并安全返回。",
    ),
    "APOLLO_15": (
        "1971-063A",
        "首个 J 系列重型科学任务（首次携带月球车 LRV）",
        "进入高倾角环月轨道并着陆哈德利溪-亚平宁山脉，首次部署阿波罗月球车（LRV）并释放环月子卫星 PFS-1，推进剂装填与入轨质量显著提升。",
    ),
    "APOLLO_16": (
        "1972-031A",
        "笛卡尔高地登月 + 子卫星 PFS-2",
        "首次在月球古老高地（笛卡尔高原）实施载人着陆与月球车长距离科考，释放环月科学子卫星 PFS-2，验证月球高地火山与撞击成因。",
    ),
    "APOLLO_17": (
        "1972-096A",
        "阿波罗计划收官任务（陶拉斯-利特罗峡谷）",
        "阿波罗载人登月收官之作，唯一携带职业地质学家（哈里森·施密特）的任务，创下阿波罗最长月面驻留（75 小时）与最多月壤采样（110.5 kg）纪录。",
    ),
}


def download_textures() -> dict[str, bool]:
    """Download real NASA/Three.js Earth and Moon textures to webui/assets/textures/."""
    TEX_OUT.mkdir(parents=True, exist_ok=True)
    status: dict[str, bool] = {}
    headers = {"User-Agent": "Mozilla/5.0 (compatible; LunarHPOP-WebUI/1.0)"}
    for fname, urls in TEXTURE_SOURCES.items():
        dst = TEX_OUT / fname
        if dst.exists() and dst.stat().st_size > 10_000:
            status[fname] = True
            continue
        ok = False
        for url in urls:
            try:
                req = urllib.request.Request(url, headers=headers)
                with urllib.request.urlopen(req, timeout=25) as resp:
                    raw = resp.read()
                if len(raw) > 10_000 and (
                    raw[:2] == b"\xff\xd8" or raw[:8] == b"\x89PNG\r\n\x1a\n"
                ):
                    dst.write_bytes(raw)
                    print(f"[TEX OK] {fname} ({len(raw) / 1024:.1f} KB) <- {url}")
                    ok = True
                    break
            except Exception as exc:
                print(f"[TEX RETRY] {fname} failed from {url}: {exc}")
        status[fname] = ok
    status["mars_color.jpg"] = ensure_mars_texture()
    status["mercury_color.jpg"] = ensure_mercury_texture()
    status["venus_color.jpg"] = ensure_venus_texture()
    return status


def ensure_mars_texture() -> bool:
    """Generate a realistic equirectangular Mars albedo texture locally if missing."""
    dst = TEX_OUT / "mars_color.jpg"
    if dst.exists() and dst.stat().st_size > 15_000:
        return True
    try:
        from PIL import Image
    except ImportError:
        return False
    w, h = 1024, 512
    lon = np.linspace(-np.pi, np.pi, w, endpoint=False)[None, :]
    lat = np.linspace(0.5 * np.pi, -0.5 * np.pi, h)[:, None]
    # Multi-octave deterministic Mars terrain & albedo synthesis
    n1 = np.sin(2.0 * lon + 0.4) * np.cos(2.0 * lat) * 0.5
    n2 = np.sin(5.0 * lon - 1.1) * np.cos(4.0 * lat + 0.5) * 0.28
    n3 = np.sin(11.0 * lon + 2.3) * np.cos(9.0 * lat - 0.8) * 0.14
    n4 = np.sin(23.0 * lon - 0.7) * np.sin(19.0 * lat + 1.4) * 0.08
    detail = n1 + n2 + n3 + n4
    # Real major Martian albedo landmarks (lon in rad, lat in rad)
    # Syrtis Major dark basalt (~68°E, 9°N)
    syrtis = np.exp(-(((lon - np.radians(68.0)) / 0.35) ** 2 + ((lat - np.radians(9.0)) / 0.25) ** 2))
    # Acidalia Planitia dark northern plain (~-25°E, 46°N)
    acidalia = np.exp(-(((lon - np.radians(-25.0)) / 0.48) ** 2 + ((lat - np.radians(46.0)) / 0.24) ** 2))
    # Valles Marineris equatorial canyon (~-65°E, -12°N)
    valles = np.exp(-(((lon - np.radians(-65.0)) / 0.42) ** 2 + ((lat - np.radians(-12.0)) / 0.06) ** 2))
    # Tharsis bright dusty volcanic plateau (~-108°E, 4°N)
    tharsis = np.exp(-(((lon - np.radians(-108.0)) / 0.45) ** 2 + ((lat - np.radians(4.0)) / 0.35) ** 2))
    # Hellas bright dusty basin (~70°E, -42°N)
    hellas = np.exp(-(((lon - np.radians(70.0)) / 0.32) ** 2 + ((lat - np.radians(-42.0)) / 0.22) ** 2))
    # Polar CO2/water ice caps
    polar = np.clip((np.abs(lat) - np.radians(79.0)) / np.radians(7.0), 0.0, 1.0)
    dark = np.clip(0.45 * syrtis + 0.36 * acidalia + 0.42 * valles, 0.0, 0.72)
    bright = np.clip(0.24 * tharsis + 0.22 * hellas, 0.0, 0.35)
    r = np.clip(188.0 + 28.0 * detail + 42.0 * bright - 78.0 * dark, 45, 245)
    g = np.clip(102.0 + 18.0 * detail + 30.0 * bright - 52.0 * dark, 25, 238)
    b = np.clip(64.0 + 12.0 * detail + 20.0 * bright - 36.0 * dark, 18, 232)
    r = r * (1.0 - polar) + 236.0 * polar
    g = g * (1.0 - polar) + 230.0 * polar
    b = b * (1.0 - polar) + 224.0 * polar
    rgb = np.stack((r, g, b), axis=-1).astype(np.uint8)
    Image.fromarray(rgb, mode="RGB").save(dst, quality=92)
    print(f"[TEX OK] mars_color.jpg ({dst.stat().st_size / 1024:.1f} KB) <- procedural Martian albedo map")
    return True


def ensure_mercury_texture() -> bool:
    """Generate a realistic equirectangular Mercury albedo texture (MESSENGER-inspired) if missing."""
    dst = TEX_OUT / "mercury_color.jpg"
    if dst.exists() and dst.stat().st_size > 15_000:
        return True
    try:
        from PIL import Image
    except ImportError:
        return False
    TEX_OUT.mkdir(parents=True, exist_ok=True)
    w, h = 1024, 512
    lon = np.linspace(-np.pi, np.pi, w, endpoint=False)[None, :]
    lat = np.linspace(0.5 * np.pi, -0.5 * np.pi, h)[:, None]
    n1 = np.sin(2.0 * lon + 0.9) * np.cos(2.0 * lat - 0.3) * 0.45
    n2 = np.sin(5.0 * lon - 1.7) * np.cos(5.0 * lat + 0.6) * 0.25
    n3 = np.sin(13.0 * lon + 0.5) * np.cos(11.0 * lat - 1.1) * 0.14
    n4 = np.sin(29.0 * lon - 2.1) * np.sin(23.0 * lat + 0.8) * 0.08
    detail = n1 + n2 + n3 + n4
    # Caloris Basin (~168°E, 30°N) bright smooth volcanic plain + Rembrandt (~87°E, -33°N)
    caloris = np.exp(-(((lon - np.radians(168.0)) / 0.28) ** 2 + ((lat - np.radians(30.0)) / 0.22) ** 2))
    rembrandt = np.exp(-(((lon - np.radians(87.0)) / 0.16) ** 2 + ((lat - np.radians(-33.0)) / 0.14) ** 2))
    borealis = np.clip((lat - np.radians(52.0)) / np.radians(24.0), 0.0, 1.0)
    # Deterministic impact crater field (rings + ejecta rays)
    rng = np.random.default_rng(19740329)
    crater_map = np.zeros((h, w), dtype=np.float32)
    for _ in range(140):
        clon = rng.uniform(-np.pi, np.pi)
        clat = rng.uniform(-1.35, 1.35)
        rad = rng.uniform(0.025, 0.12)
        dlon = np.arctan2(np.sin(lon - clon), np.cos(lon - clon)) * np.cos(clat)
        d = np.sqrt(dlon ** 2 + (lat - clat) ** 2)
        floor = np.exp(-((d / (0.55 * rad)) ** 2)) * (-0.28)
        rim = np.exp(-(((d - 0.92 * rad) / (0.18 * rad)) ** 2)) * 0.32
        crater_map += (floor + rim).astype(np.float32)
    base = 132.0 + 24.0 * detail + 26.0 * caloris + 16.0 * rembrandt + 12.0 * borealis + 32.0 * crater_map
    r = np.clip(base * 1.03, 52, 222)
    g = np.clip(base * 0.99, 48, 214)
    b = np.clip(base * 0.93, 44, 204)
    rgb = np.stack((r, g, b), axis=-1).astype(np.uint8)
    Image.fromarray(rgb, mode="RGB").save(dst, quality=92)
    print(f"[TEX OK] mercury_color.jpg ({dst.stat().st_size / 1024:.1f} KB) <- procedural Mercury albedo map")
    return True


def ensure_venus_texture() -> bool:
    """Generate a realistic equirectangular Venus sulfuric-acid cloud albedo texture if missing."""
    dst = TEX_OUT / "venus_color.jpg"
    if dst.exists() and dst.stat().st_size > 15_000:
        return True
    try:
        from PIL import Image
    except ImportError:
        return False
    TEX_OUT.mkdir(parents=True, exist_ok=True)
    w, h = 1024, 512
    lon = np.linspace(-np.pi, np.pi, w, endpoint=False)[None, :]
    lat = np.linspace(0.5 * np.pi, -0.5 * np.pi, h)[:, None]
    # Iconic Y-shaped / chevron super-rotating UV sulfuric cloud bands (Akatsuki/VEX morphology)
    chevron_phase = lon + 1.65 * (lat ** 2)
    y_wave = np.sin(chevron_phase) * np.cos(1.3 * lat) * 0.42
    zonal = np.cos(6.0 * lat + 0.35 * np.sin(2.0 * lon)) * 0.24
    streaks = np.sin(3.0 * chevron_phase + 0.8) * np.cos(9.0 * lat) * 0.16
    fine = np.sin(7.0 * lon - 4.0 * lat) * np.sin(15.0 * lat + 1.2) * 0.08
    # Bright cold polar collars (~65°-82° lat) and darker polar dipole core
    collar = np.exp(-(((np.abs(lat) - np.radians(72.0)) / np.radians(10.0)) ** 2)) * 0.32
    pole_dark = np.clip((np.abs(lat) - np.radians(82.0)) / np.radians(8.0), 0.0, 1.0) * 0.25
    cloud = y_wave + zonal + streaks + fine + collar - pole_dark
    r = np.clip(226.0 + 24.0 * cloud, 158, 252)
    g = np.clip(192.0 + 28.0 * cloud, 126, 238)
    b = np.clip(126.0 + 26.0 * cloud, 78, 198)
    rgb = np.stack((r, g, b), axis=-1).astype(np.uint8)
    Image.fromarray(rgb, mode="RGB").save(dst, quality=92)
    print(f"[TEX OK] venus_color.jpg ({dst.stat().st_size / 1024:.1f} KB) <- procedural Venus cloud-top albedo map")
    return True


def get_spacecraft_image_meta(mission_id: str) -> dict[str, str] | None:
    """Return spacecraft image metadata if the local asset file exists in webui/assets/spacecraft/."""
    info = SPACECRAFT_IMAGES.get(mission_id)
    if not info:
        return None
    img_path = SPACECRAFT_OUT / info["file"]
    if not img_path.exists():
        return None
    return {
        "url": f"./assets/spacecraft/{info['file']}",
        "tag_cn": info["tag_cn"],
        "caption_cn": info["caption_cn"],
        "caption_en": info["caption_en"],
        "credit": info["credit"],
        "source_url": info["source_url"],
    }


def parse_apollo_maneuvers_from_md(md_path: pathlib.Path) -> dict[str, list[dict[str, Any]]]:
    """Parse exact 7D finite-burn maneuver sequences from apollo_summary.md."""
    result: dict[str, list[dict[str, Any]]] = {}
    if not md_path.exists():
        return result
    cur_id: str | None = None
    pat_hdr = re.compile(r"^###\s+(APOLLO_\d+)\s+—")
    pat_burn = re.compile(
        r"^\s*-\s+\*\*(.+?)\*\*\s*\|\s*`(.+?)`\s*\(\$F=([0-9.]+)\\text\{\s*N\},\s*I_\{sp\}=([0-9.]+)\\text\{\s*s\}\$\)\s*\|\s*`([^`]+)`\s*→\s*`([^`]+)`\s*\(\*\*([0-9.]+)\s*s\*\*\)\s*\|\s*\$\\Delta v\s*=\s*([0-9.]+)\\text\{\s*m/s\}\$（重力损失\s*`([-0-9.]+)\s*m/s`）\|\s*耗油\s*`([0-9.]+)\s*kg`"
    )
    for line in md_path.read_text(encoding="utf-8").splitlines():
        m_hdr = pat_hdr.match(line)
        if m_hdr:
            cur_id = m_hdr.group(1)
            result[cur_id] = []
            continue
        if cur_id is not None:
            m_b = pat_burn.match(line)
            if m_b:
                result[cur_id].append({
                    "name": m_b.group(1),
                    "engine_name": m_b.group(2),
                    "thrust_n": float(m_b.group(3)),
                    "isp_s": float(m_b.group(4)),
                    "ignition_utc": m_b.group(5),
                    "cutoff_utc": m_b.group(6),
                    "burn_duration_s": float(m_b.group(7)),
                    "dv_mag_ms": float(m_b.group(8)),
                    "gravity_loss_ms": float(m_b.group(9)),
                    "propellant_used_kg": float(m_b.group(10)),
                })
    return result


def _vec_angle_deg(a: np.ndarray, b: np.ndarray) -> float:
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na <= 1e-12 or nb <= 1e-12:
        return 0.0
    cos_t = float(np.dot(a, b) / (na * nb))
    cos_t = max(-1.0, min(1.0, cos_t))
    return math.degrees(math.acos(cos_t))


def _densify_coarse_arcs(rows: list[dict[str, Any]], max_angle_deg: float = 4.5) -> list[dict[str, Any]]:
    """Insert physically faithful Earth+Moon 3-body RK4 sub-samples wherever a raw CSV step sweeps a large angle."""
    if len(rows) < 2:
        return rows

    def _acc(r: np.ndarray, r_m: np.ndarray) -> np.ndarray:
        rn = float(np.linalg.norm(r))
        d = r - r_m
        dn = float(np.linalg.norm(d))
        rmn = float(np.linalg.norm(r_m))
        return (
            -GM_EARTH * r / max(rn ** 3, 1.0)
            - GM_MOON * d / max(dn ** 3, 1.0)
            - GM_MOON * r_m / max(rmn ** 3, 1.0)
        )

    out: list[dict[str, Any]] = [rows[0]]
    for i in range(len(rows) - 1):
        a = rows[i]
        b = rows[i + 1]
        dt = (b["jd"] - a["jd"]) * SECONDS_PER_DAY
        if a["phase"] == b["phase"] and 1.0 < dt <= 43200.0:
            re0 = np.array(a["re"], dtype=float)
            re1 = np.array(b["re"], dtype=float)
            ve0 = np.array(a["ve"], dtype=float)
            ve1 = np.array(b["ve"], dtype=float)
            rl0 = np.array(a["rl"], dtype=float)
            rl1 = np.array(b["rl"], dtype=float)
            vl0 = np.array(a["vl"], dtype=float)
            vl1 = np.array(b["vl"], dtype=float)
            max_ang = max(
                _vec_angle_deg(re0, re1),
                _vec_angle_deg(ve0, ve1),
                _vec_angle_deg(rl0, rl1),
                _vec_angle_deg(vl0, vl1),
            )
            if max_ang > max_angle_deg:
                n_sub = min(36, max(2, int(math.ceil(max_ang / 3.8))))
                rm0, rm1 = re0 - rl0, re1 - rl1
                vm0, vm1 = ve0 - vl0, ve1 - vl1

                def _moon_rv(s: float) -> tuple[np.ndarray, np.ndarray]:
                    # Cubic Hermite interpolation of Moon EME2000 state (sub-meter accuracy over hours)
                    s2 = s * s
                    s3 = s2 * s
                    h00 = 2 * s3 - 3 * s2 + 1
                    h10 = s3 - 2 * s2 + s
                    h01 = -2 * s3 + 3 * s2
                    h11 = s3 - s2
                    rm = h00 * rm0 + h10 * dt * vm0 + h01 * rm1 + h11 * dt * vm1
                    dh00 = 6 * s2 - 6 * s
                    dh10 = 3 * s2 - 4 * s + 1
                    dh01 = -6 * s2 + 6 * s
                    dh11 = 3 * s2 - 2 * s
                    vm = (dh00 * rm0 + dh01 * rm1) / dt + dh10 * vm0 + dh11 * vm1
                    return rm, vm

                # Never run free-fall RK4 on lunar surface / stationary / landing phases
                ph_lo = a["phase"].lower()
                if any(w in ph_lo for w in ("surface", "sampling", "stay", "landed", "descent", "ascent")):
                    out.append(b)
                    continue

                # Check local dynamical period to prevent RK4 instability on multi-orbit LLO steps
                r_m_min = min(float(np.linalg.norm(rl0)), float(np.linalg.norm(rl1)))
                r_e_min = min(float(np.linalg.norm(re0)), float(np.linalg.norm(re1)))
                t_orb_m = 2.0 * math.pi * math.sqrt(max(r_m_min, 1737.4) ** 3 / GM_MOON)
                t_orb_e = 2.0 * math.pi * math.sqrt(max(r_e_min, 6378.1) ** 3 / GM_EARTH)
                t_local = t_orb_m if r_m_min < 66000.0 else t_orb_e

                if r_m_min < 12000.0 and dt > 0.35 * t_local:
                    # Multi-orbit aliased LLO step: interpolate cleanly along osculating lunar orbital plane
                    # without unstable coarse RK4 (prevents 100,000 km radial spikes).
                    r0_m = float(np.linalg.norm(rl0))
                    r1_m = float(np.linalg.norm(rl1))
                    h_vec = np.cross(rl0, vl0)
                    h_norm = float(np.linalg.norm(h_vec))
                    if h_norm > 1e-6 and r0_m > 1700.0 and r1_m > 1700.0:
                        u_hat = rl0 / r0_m
                        h_hat = h_vec / h_norm
                        w_hat = np.cross(h_hat, u_hat)
                        rl1_proj = rl1 - float(np.dot(rl1, h_hat)) * h_hat
                        rp_n = float(np.linalg.norm(rl1_proj))
                        if rp_n > 1e-6:
                            cos_a = float(np.clip(np.dot(rl1_proj / rp_n, u_hat), -1.0, 1.0))
                            sin_a = float(np.dot(rl1_proj / rp_n, w_hat))
                            dth = math.atan2(sin_a, cos_a)
                            n_arc = min(16, max(2, int(math.ceil(abs(math.degrees(dth)) / 10.0))))
                            t0_dt = datetime.fromisoformat(a["utc"].replace("Z", ""))
                            for k in range(1, n_arc):
                                s = k / n_arc
                                ang = s * dth
                                rad = (1.0 - s) * r0_m + s * r1_m
                                rlk = rad * (math.cos(ang) * u_hat + math.sin(ang) * w_hat)
                                v_circ = math.sqrt(GM_MOON / max(rad, 1737.4))
                                vlk = v_circ * (-math.sin(ang) * u_hat + math.cos(ang) * w_hat)
                                rm_k, vm_k = _moon_rv(s)
                                rk = rm_k + rlk
                                vk = vm_k + vlk
                                x_hat = rm_k / max(float(np.linalg.norm(rm_k)), 1e-9)
                                h_m = np.cross(rm_k, vm_k)
                                z_hat = h_m / max(float(np.linalg.norm(h_m)), 1e-9)
                                y_hat = np.cross(z_hat, x_hat)
                                rsk = [float(np.dot(rk, x_hat)), float(np.dot(rk, y_hat)), float(np.dot(rk, z_hat))]
                                utc_k = (t0_dt + timedelta(seconds=s * dt)).isoformat(timespec="milliseconds") + "Z"
                                out.append({
                                    "utc": utc_k,
                                    "jd": a["jd"] + s * (b["jd"] - a["jd"]),
                                    "phase": a["phase"],
                                    "mass": a["mass"] + s * (b["mass"] - a["mass"]),
                                    "re": rk.tolist(),
                                    "ve": vk.tolist(),
                                    "rl": rlk.tolist(),
                                    "vl": vlk.tolist(),
                                    "rs": rsk,
                                    "r_earth": float(np.linalg.norm(rk)),
                                    "r_moon": float(np.linalg.norm(rlk)),
                                })
                    out.append(b)
                    continue

                # Forward 3-body RK4 with stability-guaranteed internal substeps (h_rk <= 60s near Moon)
                rk_per_out = max(1, int(math.ceil((dt / n_sub) / min(60.0, 0.05 * t_local))))
                rk_total = n_sub * rk_per_out
                h = dt / rk_total
                r = re0.copy()
                v = ve0.copy()
                r_fwd = [r.copy()]
                v_fwd = [v.copy()]
                for k in range(rk_total):
                    s0 = k / rk_total
                    sm = (k + 0.5) / rk_total
                    s1 = (k + 1) / rk_total
                    rm_a, _ = _moon_rv(s0)
                    rm_m, _ = _moon_rv(sm)
                    rm_b, _ = _moon_rv(s1)

                    k1r = v
                    k1v = _acc(r, rm_a)
                    k2r = v + 0.5 * h * k1v
                    k2v = _acc(r + 0.5 * h * k1r, rm_m)
                    k3r = v + 0.5 * h * k2v
                    k3v = _acc(r + 0.5 * h * k2r, rm_m)
                    k4r = v + h * k3v
                    k4v = _acc(r + h * k3r, rm_b)

                    r = r + (h / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r)
                    v = v + (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
                    if (k + 1) % rk_per_out == 0:
                        r_fwd.append(r.copy())
                        v_fwd.append(v.copy())

                # Verify RK4 stayed physically bounded before emitting points
                err_r = re1 - r_fwd[-1]
                err_v = ve1 - v_fwd[-1]
                chord = float(np.linalg.norm(re1 - re0))
                if float(np.linalg.norm(err_r)) < 0.35 * chord + 500.0:
                    t0_dt = datetime.fromisoformat(a["utc"].replace("Z", ""))
                    for k in range(1, n_sub):
                        s = k / n_sub
                        rk = r_fwd[k] + s * err_r
                        vk = v_fwd[k] + s * err_v
                        rm_k, vm_k = _moon_rv(s)
                        rlk = rk - rm_k
                        vlk = vk - vm_k
                        x_hat = rm_k / max(float(np.linalg.norm(rm_k)), 1e-9)
                        h_m = np.cross(rm_k, vm_k)
                        z_hat = h_m / max(float(np.linalg.norm(h_m)), 1e-9)
                        y_hat = np.cross(z_hat, x_hat)
                        rsk = [
                            float(np.dot(rk, x_hat)),
                            float(np.dot(rk, y_hat)),
                            float(np.dot(rk, z_hat)),
                        ]
                        utc_k = (t0_dt + timedelta(seconds=s * dt)).isoformat(timespec="milliseconds") + "Z"
                        out.append({
                            "utc": utc_k,
                            "jd": a["jd"] + s * (b["jd"] - a["jd"]),
                            "phase": a["phase"],
                            "mass": a["mass"] + s * (b["mass"] - a["mass"]),
                            "re": rk.tolist(),
                            "ve": vk.tolist(),
                            "rl": rlk.tolist(),
                            "vl": vlk.tolist(),
                            "rs": rsk,
                            "r_earth": float(np.linalg.norm(rk)),
                            "r_moon": float(np.linalg.norm(rlk)),
                        })
        out.append(b)
    return out


def _adaptive_downsample(rows: list[dict[str, Any]], max_points: int) -> list[dict[str, Any]]:
    """Curvature- and phase-boundary-preserving adaptive downsampler."""
    n = len(rows)
    if n <= max_points:
        return rows

    re = np.array([r["re"] for r in rows], dtype=float)
    ve = np.array([r["ve"] for r in rows], dtype=float)
    rl = np.array([r["rl"] for r in rows], dtype=float)
    vl = np.array([r["vl"] for r in rows], dtype=float)

    def _run_pass(angle_thresh_deg: float, max_dt_days: float) -> list[int]:
        keep = [0]
        last = 0
        for idx in range(1, n - 1):
            is_boundary = (
                rows[idx - 1]["phase"] != rows[idx]["phase"]
                or rows[idx + 1]["phase"] != rows[idx]["phase"]
            )
            if is_boundary:
                keep.append(idx)
                last = idx
                continue
            dt_days = rows[idx]["jd"] - rows[last]["jd"]
            if dt_days >= max_dt_days:
                keep.append(idx)
                last = idx
                continue
            ang = max(
                _vec_angle_deg(re[last], re[idx]),
                _vec_angle_deg(ve[last], ve[idx]),
                _vec_angle_deg(rl[last], rl[idx]),
                _vec_angle_deg(vl[last], vl[idx]),
            )
            if ang >= angle_thresh_deg:
                keep.append(idx)
                last = idx
        keep.append(n - 1)
        return keep

    keep_idx = _run_pass(3.2, 0.45)
    for thresh, dt_d in [(4.5, 0.75), (6.0, 1.2), (8.0, 2.0)]:
        if len(keep_idx) <= max_points:
            break
        keep_idx = _run_pass(thresh, dt_d)
    return [rows[i] for i in keep_idx]


def read_csv_trajectory(
    csv_path: pathlib.Path,
    max_points: int = 3600,
    ephem: DE440Ephemeris | None = None,
) -> dict[str, Any]:
    """Read HPOP CSV trajectory, preserve phase boundaries, and extract phase stats + burn steps."""
    rows: list[dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            rows.append({
                "utc": r["epoch_utc"],
                "jd": float(r["jd_tdb"]),
                "phase": r["phase"],
                "mass": float(r["mass_kg"]),
                "re": [float(r["x_eme2000_km"]), float(r["y_eme2000_km"]), float(r["z_eme2000_km"])],
                "ve": [float(r["vx_eme2000_kms"]), float(r["vy_eme2000_kms"]), float(r["vz_eme2000_kms"])],
                "rl": [float(r["x_lci_km"]), float(r["y_lci_km"]), float(r["z_lci_km"])],
                "vl": [float(r["vx_lci_kms"]), float(r["vy_lci_kms"]), float(r["vz_lci_kms"])],
                "rs": [float(r["x_synodic_km"]), float(r["y_synodic_km"]), float(r["z_synodic_km"])],
                "r_earth": float(r["r_earth_km"]),
                "r_moon": float(r["r_moon_km"]),
            })

    if not rows:
        raise ValueError(f"Empty CSV: {csv_path}")

    # Group contiguous phase segments
    segments_raw: list[tuple[str, list[dict[str, Any]]]] = []
    for row in rows:
        if not segments_raw or segments_raw[-1][0] != row["phase"]:
            segments_raw.append((row["phase"], [row]))
        else:
            segments_raw[-1][1].append(row)

    # Compute phase statistics and detect mass-drop maneuvers (for CN missions without summary JSON)
    phases_summary: list[dict[str, Any]] = []
    inferred_burns: list[dict[str, Any]] = []

    for seg_idx, (phase_name, seg_rows) in enumerate(segments_raw):
        pm = phase_meta(phase_name)
        r_e_vals = [x["r_earth"] for x in seg_rows]
        r_m_vals = [x["r_moon"] for x in seg_rows]
        v_e_vals = [math.sqrt(sum(c * c for c in x["ve"])) for x in seg_rows]
        v_l_vals = [math.sqrt(sum(c * c for c in x["vl"])) for x in seg_rows]
        dur_h = (seg_rows[-1]["jd"] - seg_rows[0]["jd"]) * 24.0
        dm = seg_rows[0]["mass"] - seg_rows[-1]["mass"]
        phases_summary.append({
            "index": seg_idx,
            "phase": phase_name,
            "name_cn": pm["name_cn"],
            "name_en": pm["name_en"],
            "color": pm["color"],
            "start_utc": seg_rows[0]["utc"],
            "end_utc": seg_rows[-1]["utc"],
            "duration_h": round(dur_h, 3),
            "min_r_earth_km": round(min(r_e_vals), 2),
            "max_r_earth_km": round(max(r_e_vals), 2),
            "min_r_moon_km": round(min(r_m_vals), 2),
            "max_r_moon_km": round(max(r_m_vals), 2),
            "max_v_eci_kms": round(max(v_e_vals), 4),
            "max_v_lci_kms": round(max(v_l_vals), 4),
            "mass_start_kg": round(seg_rows[0]["mass"], 2),
            "mass_end_kg": round(seg_rows[-1]["mass"], 2),
            "delta_mass_kg": round(dm, 2),
            "sample_count": len(seg_rows),
        })

        # Detect burn inside segment or at transition
        if dm > 0.5:
            inferred_burns.append({
                "name": pm["name_cn"],
                "phase": phase_name,
                "ignition_utc": seg_rows[0]["utc"],
                "cutoff_utc": seg_rows[-1]["utc"],
                "burn_duration_s": round(max(dur_h * 3600.0, 0.1), 1),
                "propellant_used_kg": round(dm, 2),
                "mass_before_kg": round(seg_rows[0]["mass"], 2),
                "mass_after_kg": round(seg_rows[-1]["mass"], 2),
                "jd": seg_rows[0]["jd"],
            })
        elif seg_idx > 0:
            prev_last = segments_raw[seg_idx - 1][1][-1]
            step_dm = prev_last["mass"] - seg_rows[0]["mass"]
            if step_dm > 0.5:
                dt_s = max((seg_rows[0]["jd"] - prev_last["jd"]) * SECONDS_PER_DAY, 0.0)
                inferred_burns.append({
                    "name": f"变轨 → {pm['name_cn']}",
                    "phase": phase_name,
                    "ignition_utc": prev_last["utc"],
                    "cutoff_utc": seg_rows[0]["utc"],
                    "burn_duration_s": round(dt_s, 1),
                    "propellant_used_kg": round(step_dm, 2),
                    "mass_before_kg": round(prev_last["mass"], 2),
                    "mass_after_kg": round(seg_rows[0]["mass"], 2),
                    "jd": prev_last["jd"],
                })

    # Densify any coarse high-curvature arcs (e.g. eccentric perigee passes in multi-month missions)
    # and then apply curvature-preserving adaptive downsampling.
    n_total = len(rows)
    dense_rows = _densify_coarse_arcs(rows, max_angle_deg=4.5)
    sampled = _adaptive_downsample(dense_rows, max_points=max_points)

    # Build compact parallel arrays for fast WebGL ingestion
    jd_arr = []
    utc_arr = []
    phase_idx_arr = []
    mass_arr = []
    r_eme = []
    v_eme = []
    r_lci = []
    v_lci = []
    r_syn = []
    r_se_syn = []
    r_moon_eme = []
    r_moon_se_syn = []
    r_earth_arr = []
    r_moon_arr = []

    # Map contiguous segment index per point
    cur_seg = 0
    for i, row in enumerate(sampled):
        if i > 0 and row["phase"] != sampled[i - 1]["phase"]:
            while cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg]["phase"] != row["phase"]:
                cur_seg += 1
            if cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg + 1]["phase"] == row["phase"] and i > 0:
                # Advance when entering next contiguous segment with same or new name
                if row["jd"] >= (
                    segments_raw[cur_seg + 1][1][0]["jd"] - 1e-9
                ):
                    cur_seg += 1
        jd_arr.append(round(row["jd"], 7))
        utc_arr.append(row["utc"])
        phase_idx_arr.append(cur_seg)
        mass_arr.append(round(row["mass"], 2))
        r_eme.append([round(c, 2) for c in row["re"]])
        v_eme.append([round(c, 4) for c in row["ve"]])
        r_lci.append([round(c, 2) for c in row["rl"]])
        v_lci.append([round(c, 4) for c in row["vl"]])
        r_syn.append([round(c, 2) for c in row["rs"]])
        # Exact Moon position in EME2000: r_moon = r_sc_eme2000 - r_sc_lci
        rm = [round(row["re"][k] - row["rl"][k], 2) for k in range(3)]
        r_moon_eme.append(rm)
        if ephem is not None:
            r_sun, v_sun = ephem.sun_geocentric_state(row["jd"])
            d_sun = float(np.linalg.norm(r_sun))
            if d_sun > 1.0:
                x_se = -r_sun / d_sun
                h_se = np.cross(r_sun, v_sun)
                h_norm = float(np.linalg.norm(h_se))
                z_se = h_se / h_norm if h_norm > 0 else np.array([0.0, 0.0, 1.0])
                y_se = np.cross(z_se, x_se)
                rot_se = np.column_stack((x_se, y_se, z_se))
                sc_se = rot_se.T @ np.array(row["re"], dtype=float)
                mn_se = rot_se.T @ np.array(rm, dtype=float)
                r_se_syn.append([round(float(sc_se[0]), 2), round(float(sc_se[1]), 2), round(float(sc_se[2]), 2)])
                r_moon_se_syn.append([round(float(mn_se[0]), 2), round(float(mn_se[1]), 2), round(float(mn_se[2]), 2)])
            else:
                r_se_syn.append([round(c, 2) for c in row["re"]])
                r_moon_se_syn.append(rm)
        r_earth_arr.append(round(row["r_earth"], 2))
        r_moon_arr.append(round(row["r_moon"], 2))

    # Compute final lunar orbit elements from last point if near Moon
    last = rows[-1]
    final_lunar_coe: dict[str, float] = {}
    if last["r_moon"] < 120_000.0:
        coe = rv_to_coe(np.array(last["rl"], dtype=float), np.array(last["vl"], dtype=float), GM_MOON)
        a_km = float(coe["a_km"])
        e = float(coe["e"])
        if a_km > 0 and e < 1.0:
            hp_km = a_km * (1.0 - e) - R_MOON
            ha_km = a_km * (1.0 + e) - R_MOON
            period_h = 2.0 * math.pi * math.sqrt((a_km ** 3) / GM_MOON) / 3600.0
            final_lunar_coe = {
                "a_km": round(a_km, 2),
                "e": round(e, 5),
                "inc_deg": round(float(coe["inc_deg"]), 2),
                "hp_km": round(hp_km, 2),
                "ha_km": round(ha_km, 2),
                "period_h": round(period_h, 3),
            }

    return {
        "raw_count": n_total,
        "sampled_count": len(sampled),
        "start_utc": rows[0]["utc"],
        "end_utc": rows[-1]["utc"],
        "start_jd": rows[0]["jd"],
        "end_jd": rows[-1]["jd"],
        "tof_days": round(rows[-1]["jd"] - rows[0]["jd"], 3),
        "min_r_moon_km": round(min(r["r_moon"] for r in rows), 2),
        "min_r_earth_km": round(min(r["r_earth"] for r in rows), 2),
        "mass_initial_kg": round(rows[0]["mass"], 2),
        "mass_final_kg": round(rows[-1]["mass"], 2),
        "phases": phases_summary,
        "inferred_burns": inferred_burns,
        "final_lunar_coe": final_lunar_coe,
        "series": {
            "jd": jd_arr,
            "utc": utc_arr,
            "phase_idx": phase_idx_arr,
            "mass_kg": mass_arr,
            "r_eme2000": r_eme,
            "v_eme2000": v_eme,
            "r_lci": r_lci,
            "v_lci": v_lci,
            "r_synodic": r_syn,
            "r_se_synodic": r_se_syn if r_se_syn else r_eme,
            "r_moon_eme2000": r_moon_eme,
            "r_moon_se_synodic": r_moon_se_syn if r_moon_se_syn else r_moon_eme,
            "r_earth_km": r_earth_arr,
            "r_moon_km": r_moon_arr,
        },
    }


def _adaptive_downsample_mars(rows: list[dict[str, Any]], max_points: int = 4200) -> list[dict[str, Any]]:
    """Curvature-aware adaptive downsampling for multi-scale interplanetary + Mars-centered trajectories."""
    n = len(rows)
    if n <= max_points:
        return rows

    keep: set[int] = {0, n - 1}
    # Preserve all phase boundaries and burn intervals
    for i in range(1, n):
        if rows[i]["phase"] != rows[i - 1]["phase"]:
            keep.add(i - 1)
            keep.add(i)
        if abs(rows[i]["mass"] - rows[i - 1]["mass"]) > 0.05:
            keep.add(i - 1)
            keep.add(i)

    # Compute local turning-angle weight in MCI near Mars (< 600,000 km) or Heliocentric ICRF in cruise
    weights = np.ones(n, dtype=float)
    for i in range(1, n - 1):
        key = "rmci" if rows[i]["r_mars"] < 600_000.0 else "rh"
        p0 = np.array(rows[i - 1][key], dtype=float)
        p1 = np.array(rows[i][key], dtype=float)
        p2 = np.array(rows[i + 1][key], dtype=float)
        v1 = p1 - p0
        v2 = p2 - p1
        n1 = float(np.linalg.norm(v1))
        n2 = float(np.linalg.norm(v2))
        if n1 > 1e-6 and n2 > 1e-6:
            cos_a = max(-1.0, min(1.0, float(np.dot(v1, v2) / (n1 * n2))))
            ang = math.acos(cos_a)
            weights[i] = 1.0 + 18.0 * ang
        if rows[i]["r_mars"] < 200_000.0:
            weights[i] *= 1.5

    budget = max(0, max_points - len(keep))
    if budget > 0:
        cdf = np.cumsum(weights)
        targets = np.linspace(0.0, float(cdf[-1]), budget + 2)[1:-1]
        picks = np.searchsorted(cdf, targets)
        for idx in picks:
            keep.add(min(max(int(idx), 0), n - 1))

    return [rows[i] for i in sorted(keep)]


def _densify_mars_periareion_arcs(
    rows: list[dict[str, Any]],
    ephem: Any,
    max_angle_deg: float = 6.0,
) -> list[dict[str, Any]]:
    """Subdivide Mars-centered elliptical arcs with cubic Hermite interpolation whenever
    consecutive points span > max_angle_deg around Mars, eliminating polygonal chord clipping."""
    from lunar_hpop.time_frames import jd_tdb_to_utc_iso

    if len(rows) < 2 or ephem is None:
        return rows

    out: list[dict[str, Any]] = [rows[0]]
    for i in range(1, len(rows)):
        r0 = rows[i - 1]
        r1 = rows[i]
        if r0["phase"] == r1["phase"] and min(r0["r_mars"], r1["r_mars"]) < 80_000.0:
            dt_s = (r1["jd"] - r0["jd"]) * 86400.0
            if 1.0 < dt_s < 3600.0:
                p0 = np.asarray(r0["rmci"], dtype=float)
                p1 = np.asarray(r1["rmci"], dtype=float)
                n0 = float(np.linalg.norm(p0))
                n1 = float(np.linalg.norm(p1))
                if n0 > 1.0 and n1 > 1.0:
                    cos_a = max(-1.0, min(1.0, float(np.dot(p0, p1) / (n0 * n1))))
                    ang_deg = math.degrees(math.acos(cos_a))
                    if ang_deg > max_angle_deg:
                        k = min(24, int(math.ceil(ang_deg / max_angle_deg)))
                        v0 = np.asarray(r0["vmci"], dtype=float)
                        v1 = np.asarray(r1["vmci"], dtype=float)
                        for j in range(1, k):
                            u = j / k
                            u2 = u * u
                            u3 = u2 * u
                            h00 = 2.0 * u3 - 3.0 * u2 + 1.0
                            h10 = u3 - 2.0 * u2 + u
                            h01 = -2.0 * u3 + 3.0 * u2
                            h11 = u3 - u2
                            rm = h00 * p0 + h10 * (dt_s * v0) + h01 * p1 + h11 * (dt_s * v1)
                            dh00 = 6.0 * u2 - 6.0 * u
                            dh10 = 3.0 * u2 - 4.0 * u + 1.0
                            dh01 = -6.0 * u2 + 6.0 * u
                            dh11 = 3.0 * u2 - 2.0 * u
                            vm = (dh00 * p0 + dh10 * (dt_s * v0) + dh01 * p1 + dh11 * (dt_s * v1)) / dt_s
                            jd_u = r0["jd"] + u * (r1["jd"] - r0["jd"])
                            m_u = r0["mass"] + u * (r1["mass"] - r0["mass"])
                            rm_h, vm_h = ephem.mars_heliocentric_state(jd_u)
                            re_h, ve_h = ephem.earth_heliocentric_state(jd_u)
                            rh = rm + rm_h
                            vh = vm + vm_h
                            re = rh - re_h
                            ve = vh - ve_h
                            r_moon_eme = ephem.moon_geocentric_pos(jd_u)
                            out.append({
                                "utc": jd_tdb_to_utc_iso(jd_u),
                                "jd": jd_u,
                                "phase": r0["phase"],
                                "mass": m_u,
                                "re": [float(re[0]), float(re[1]), float(re[2])],
                                "ve": [float(ve[0]), float(ve[1]), float(ve[2])],
                                "rh": [float(rh[0]), float(rh[1]), float(rh[2])],
                                "vh": [float(vh[0]), float(vh[1]), float(vh[2])],
                                "rmci": [float(rm[0]), float(rm[1]), float(rm[2])],
                                "vmci": [float(vm[0]), float(vm[1]), float(vm[2])],
                                "r_sun": float(np.linalg.norm(rh)),
                                "r_earth": float(np.linalg.norm(re)),
                                "r_moon": float(np.linalg.norm(re - r_moon_eme)),
                                "r_mars": float(np.linalg.norm(rm)),
                            })
        out.append(r1)
    return out


def read_mars_csv_trajectory(
    csv_path: pathlib.Path,
    max_points: int = 4200,
    ephem: Any = None,
) -> dict[str, Any]:
    """Read multi-frame Mars/interplanetary CSV exported by export_mars_trajectory_csv."""
    rows: list[dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for r in reader:
            rows.append({
                "utc": r["epoch_utc"],
                "jd": float(r["jd_tdb"]),
                "phase": r["phase"],
                "mass": float(r["mass_kg"]),
                "re": [float(r["x_eme2000_km"]), float(r["y_eme2000_km"]), float(r["z_eme2000_km"])],
                "ve": [float(r["vx_eme2000_kms"]), float(r["vy_eme2000_kms"]), float(r["vz_eme2000_kms"])],
                "rh": [float(r["x_helio_km"]), float(r["y_helio_km"]), float(r["z_helio_km"])],
                "vh": [float(r["vx_helio_kms"]), float(r["vy_helio_kms"]), float(r["vz_helio_kms"])],
                "rmci": [float(r["x_mci_km"]), float(r["y_mci_km"]), float(r["z_mci_km"])],
                "vmci": [float(r["vx_mci_kms"]), float(r["vy_mci_kms"]), float(r["vz_mci_kms"])],
                "r_sun": float(r["r_sun_km"]),
                "r_earth": float(r["r_earth_km"]),
                "r_moon": float(r["r_moon_km"]),
                "r_mars": float(r["r_mars_km"]),
            })

    if not rows:
        raise ValueError(f"Empty Mars trajectory CSV: {csv_path}")

    # Group contiguous phase segments
    segments_raw: list[tuple[str, list[dict[str, Any]]]] = []
    for row in rows:
        if not segments_raw or segments_raw[-1][0] != row["phase"]:
            segments_raw.append((row["phase"], [row]))
        else:
            segments_raw[-1][1].append(row)

    phases_summary: list[dict[str, Any]] = []
    inferred_burns: list[dict[str, Any]] = []
    for seg_idx, (phase_name, seg_rows) in enumerate(segments_raw):
        pm = phase_meta(phase_name)
        dur_h = (seg_rows[-1]["jd"] - seg_rows[0]["jd"]) * 24.0
        dm = seg_rows[0]["mass"] - seg_rows[-1]["mass"]
        r_e_vals = [r["r_earth"] for r in seg_rows]
        r_m_vals = [r["r_moon"] for r in seg_rows]
        r_mars_vals = [r["r_mars"] for r in seg_rows]
        v_e_vals = [math.sqrt(r["ve"][0] ** 2 + r["ve"][1] ** 2 + r["ve"][2] ** 2) for r in seg_rows]
        v_mci_vals = [math.sqrt(r["vmci"][0] ** 2 + r["vmci"][1] ** 2 + r["vmci"][2] ** 2) for r in seg_rows]
        phases_summary.append({
            "index": seg_idx,
            "phase": phase_name,
            "name_cn": pm["name_cn"],
            "name_en": pm["name_en"],
            "color": pm["color"],
            "start_utc": seg_rows[0]["utc"],
            "end_utc": seg_rows[-1]["utc"],
            "duration_h": round(dur_h, 3),
            "min_r_earth_km": round(min(r_e_vals), 2),
            "max_r_earth_km": round(max(r_e_vals), 2),
            "min_r_moon_km": round(min(r_m_vals), 2),
            "max_r_moon_km": round(max(r_m_vals), 2),
            "min_r_mars_km": round(min(r_mars_vals), 2),
            "max_r_mars_km": round(max(r_mars_vals), 2),
            "max_v_eci_kms": round(max(v_e_vals), 4),
            "max_v_lci_kms": round(max(v_mci_vals), 4),
            "mass_start_kg": round(seg_rows[0]["mass"], 2),
            "mass_end_kg": round(seg_rows[-1]["mass"], 2),
            "delta_mass_kg": round(dm, 2),
            "sample_count": len(seg_rows),
        })

        if dm > 0.5:
            inferred_burns.append({
                "name": pm["name_cn"],
                "phase": phase_name,
                "ignition_utc": seg_rows[0]["utc"],
                "cutoff_utc": seg_rows[-1]["utc"],
                "burn_duration_s": round(max(dur_h * 3600.0, 0.1), 1),
                "propellant_used_kg": round(dm, 2),
                "mass_before_kg": round(seg_rows[0]["mass"], 2),
                "mass_after_kg": round(seg_rows[-1]["mass"], 2),
                "jd": seg_rows[0]["jd"],
            })

    n_total = len(rows)
    sampled = _adaptive_downsample_mars(rows, max_points=max_points)
    sampled = _densify_mars_periareion_arcs(sampled, ephem=ephem, max_angle_deg=6.0)

    jd_arr = []
    utc_arr = []
    phase_idx_arr = []
    mass_arr = []
    r_eme = []
    v_eme = []
    r_helio = []
    v_helio = []
    r_mci = []
    v_mci = []
    r_earth_helio = []
    r_mars_helio = []
    r_moon_eme = []
    r_sun_arr = []
    r_earth_arr = []
    r_moon_arr = []
    r_mars_arr = []

    cur_seg = 0
    for i, row in enumerate(sampled):
        if i > 0 and row["phase"] != sampled[i - 1]["phase"]:
            while cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg]["phase"] != row["phase"]:
                cur_seg += 1
            if cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg + 1]["phase"] == row["phase"]:
                if row["jd"] >= (segments_raw[cur_seg + 1][1][0]["jd"] - 1e-9):
                    cur_seg += 1

        jd_arr.append(round(row["jd"], 7))
        utc_arr.append(row["utc"])
        phase_idx_arr.append(cur_seg)
        mass_arr.append(round(row["mass"], 2))
        r_eme.append([round(c, 2) for c in row["re"]])
        v_eme.append([round(c, 4) for c in row["ve"]])
        r_helio.append([round(c, 1) for c in row["rh"]])
        v_helio.append([round(c, 4) for c in row["vh"]])
        r_mci.append([round(c, 2) for c in row["rmci"]])
        v_mci.append([round(c, 4) for c in row["vmci"]])
        # Exact heliocentric Earth and Mars positions: r_body = r_sc_helio - r_sc_body
        r_earth_helio.append([round(row["rh"][k] - row["re"][k], 1) for k in range(3)])
        r_mars_helio.append([round(row["rh"][k] - row["rmci"][k], 1) for k in range(3)])
        if ephem is not None:
            rm_pos = ephem.moon_geocentric_pos(row["jd"])
            r_moon_eme.append([round(float(rm_pos[0]), 2), round(float(rm_pos[1]), 2), round(float(rm_pos[2]), 2)])
        else:
            r_moon_eme.append([384400.0, 0.0, 0.0])
        r_sun_arr.append(round(row["r_sun"], 1))
        r_earth_arr.append(round(row["r_earth"], 2))
        r_moon_arr.append(round(row["r_moon"], 2))
        r_mars_arr.append(round(row["r_mars"], 2))

    return {
        "raw_count": n_total,
        "sampled_count": len(sampled),
        "start_utc": rows[0]["utc"],
        "end_utc": rows[-1]["utc"],
        "start_jd": rows[0]["jd"],
        "end_jd": rows[-1]["jd"],
        "tof_days": round(rows[-1]["jd"] - rows[0]["jd"], 3),
        "min_r_mars_km": round(min(r["r_mars"] for r in rows), 2),
        "min_r_moon_km": round(min(r["r_moon"] for r in rows), 2),
        "min_r_earth_km": round(min(r["r_earth"] for r in rows), 2),
        "mass_initial_kg": round(rows[0]["mass"], 2),
        "mass_final_kg": round(rows[-1]["mass"], 2),
        "phases": phases_summary,
        "inferred_burns": inferred_burns,
        "series": {
            "jd": jd_arr,
            "utc": utc_arr,
            "phase_idx": phase_idx_arr,
            "mass_kg": mass_arr,
            "r_eme2000": r_eme,
            "v_eme2000": v_eme,
            "r_lci": r_mci,
            "v_lci": v_mci,
            "r_synodic": r_eme,
            "r_helio": r_helio,
            "v_helio": v_helio,
            "r_mci": r_mci,
            "v_mci": v_mci,
            "r_earth_helio": r_earth_helio,
            "r_mars_helio": r_mars_helio,
            "r_moon_eme2000": r_moon_eme,
            "r_sun_km": r_sun_arr,
            "r_earth_km": r_earth_arr,
            "r_moon_km": r_moon_arr,
            "r_mars_km": r_mars_arr,
        },
    }


def _attach_maneuver_jds(burns: list[dict[str, Any]], tr: dict[str, Any]) -> list[dict[str, Any]]:
    utc_list = tr["series"]["utc"]
    jd_list = tr["series"]["jd"]
    out: list[dict[str, Any]] = []
    for raw in burns:
        b = dict(raw)
        if "jd" not in b or b["jd"] is None:
            target_utc = str(b.get("ignition_utc", ""))
            best_i = 0
            for idx, u in enumerate(utc_list):
                if u >= target_utc:
                    best_i = idx
                    break
            b["jd"] = jd_list[best_i]
        out.append(b)
    return out


def _discover_branches(
    traj_dir: pathlib.Path,
    mid: str,
    ephem: DE440Ephemeris,
    primary_name_cn: str,
    primary_name_en: str,
) -> list[dict[str, Any]]:
    branches: list[dict[str, Any]] = [
        {
            "branch_id": "primary",
            "name_cn": primary_name_cn,
            "name_en": primary_name_en,
            "is_primary": True,
            "color": "#38bdf8",
        }
    ]
    branch_colors = ["#f472b6", "#34d399", "#fbbf24", "#a78bfa", "#fb7185"]
    for idx, b_csv in enumerate(sorted(traj_dir.glob(f"{mid}__*.csv"))):
        bid = b_csv.stem.split("__", 1)[1]
        b_tr = read_csv_trajectory(b_csv, max_points=2600, ephem=ephem)
        b_burns = [
            {
                "name": b["name"],
                "engine_name": "Branch Propulsion",
                "thrust_n": 0.0,
                "isp_s": 0.0,
                "ignition_utc": b["ignition_utc"],
                "cutoff_utc": b["cutoff_utc"],
                "burn_duration_s": b["burn_duration_s"],
                "dv_mag_ms": 0.0,
                "gravity_loss_ms": 0.0,
                "propellant_used_kg": b["propellant_used_kg"],
                "jd": b["jd"],
            }
            for b in b_tr["inferred_burns"]
        ]
        branches.append({
            "branch_id": bid,
            "name_cn": bid.replace("_", " "),
            "name_en": bid.replace("_", " "),
            "is_primary": False,
            "color": branch_colors[idx % len(branch_colors)],
            "tof_days": b_tr["tof_days"],
            "phases": b_tr["phases"],
            "maneuvers": b_burns,
            "trajectory": b_tr["series"],
        })
    return branches


def sun_unit_vec(ephem: DE440Ephemeris, jd_tdb: float) -> list[float]:
    r_sun, _ = ephem.sun_geocentric_state(jd_tdb)
    n = float(np.linalg.norm(r_sun))
    if n <= 0:
        return [1.0, 0.0, 0.0]
    u = r_sun / n
    return [round(float(u[0]), 5), round(float(u[1]), 5), round(float(u[2]), 5)]


def _unit_vec_rounded(v: np.ndarray, fallback: list[float]) -> list[float]:
    n = float(np.linalg.norm(v))
    if n <= 0.0:
        return fallback
    u = v / n
    return [round(float(u[0]), 6), round(float(u[1]), 6), round(float(u[2]), 6)]


def build_solar_ephem(ephem: DE440Ephemeris, jd_start: float, jd_end: float) -> dict[str, Any]:
    """Sample DE440s Sun direction & lunar/ecliptic normals across [jd_start, jd_end]."""
    span = max(jd_end - jd_start, 0.01)
    n_steps = max(16, min(750, int(math.ceil(span / 0.25)) + 1))
    jds = np.linspace(jd_start, jd_end, n_steps)
    mid_idx = len(jds) // 2

    jd_list: list[float] = []
    sun_dirs: list[list[float]] = []
    moon_hs: list[list[float]] = []
    se_z_vec: list[float] = [0.0, -0.397777, 0.917482]

    for idx, jd_val in enumerate(jds):
        jd = float(jd_val)
        r_sun, v_sun = ephem.sun_geocentric_state(jd)
        r_moon, v_moon = ephem.moon_geocentric_state(jd)
        jd_list.append(round(jd, 6))
        sun_dirs.append(_unit_vec_rounded(r_sun, [1.0, 0.0, 0.0]))
        moon_hs.append(_unit_vec_rounded(np.cross(r_moon, v_moon), [0.0, 0.0, 1.0]))
        if idx == mid_idx:
            se_z_vec = _unit_vec_rounded(np.cross(r_sun, v_sun), se_z_vec)

    return {
        "jd": jd_list,
        "sun_dir_eme2000": sun_dirs,
        "moon_h_eme2000": moon_hs,
        "se_z_eme2000": se_z_vec,
    }


def _jd_span_with_branches(tr: dict[str, Any], branches: list[dict[str, Any]]) -> tuple[float, float]:
    """Return (min_jd, max_jd) covering primary trajectory and all companion branches."""
    min_jd = float(tr["start_jd"])
    max_jd = float(tr["end_jd"])
    for b in branches:
        b_traj = b.get("trajectory")
        if b_traj and b_traj.get("jd"):
            min_jd = min(min_jd, float(b_traj["jd"][0]))
            max_jd = max(max_jd, float(b_traj["jd"][-1]))
    return min_jd, max_jd


MARS_MISSION_META: dict[str, dict[str, Any]] = {
    "TIANWEN_1": {
        "name_cn": "天问一号",
        "name_en": "Tianwen-1",
        "country": "中国",
        "agency": "CNSA",
        "agency_full": "CNSA / SAST / CAST",
        "cospar_id": "2020-049A",
        "year": 2020,
        "launch_vehicle": "长征五号遥四 (LM-5 Y4)",
        "launch_site": "文昌航天发射场 LC-101",
        "primary_cn": "天问一号环绕器",
        "primary_en": "Tianwen-1 Orbiter",
        "orbit_type_cn": "地火霍曼转移 + 深空机动 (DSM) + 火星捕获 + 祝融号 EDL 着陆 + 遥感极轨",
        "orbit_type_en": "Earth-Mars Transfer + DSM + MOI + Zhurong EDL + Polar Science Orbit",
        "description_cn": (
            "中国首次自主火星探测任务，一次发射实现“绕、着、巡”三大工程目标。长征五号遥四将总重 5,000 kg 的组合体送入地火转移轨道，"
            "经 2020 年 10 月 9 日深空机动（DSM）修正并经过 202 天星际巡航后，于 2021 年 2 月 10 日由 3,000 N 主发动机实施近火制动捕获（MOI）；"
            "随后经远火点极轨变倾角与 2-Sol 停泊轨道侦察，于 2021 年 5 月 14 日释放 1,285 kg 着陆巡视器（祝融号）进入火星大气并软着陆于乌托邦平原，"
            "环绕器实施安全升轨后先后进入 8.2 h 中继通信轨与 7.08 h 全球遥感科学轨。"
        ),
        "spacecraft": {
            "initial_mass_kg": 5000.0,
            "dry_mass_kg": 1215.0,
            "area_m2": 18.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "3000 N 双组元主发动机 (Isp 315 s)",
            "main_thrust_n": 3000.0,
            "isp_s": 315.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: 3000 N 主发 / 120 N TCM / 7500 N 着陆发)",
        "ephem_dir": "tianwen1",
    },
    "MAVEN": {
        "name_cn": "MAVEN 火星大气探测器",
        "name_en": "MAVEN",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / LASP / Lockheed Martin",
        "cospar_id": "2013-063A",
        "year": 2013,
        "launch_vehicle": "宇宙神 V 401 (Atlas V 401)",
        "launch_site": "卡纳维拉尔角 SLC-41",
        "primary_cn": "MAVEN 轨道器",
        "primary_en": "MAVEN Orbiter",
        "orbit_type_cn": "10 个月 Type-II 地火转移 + 35h 捕获轨 + 三级 PRM 缩周期入 4.5h 科学轨",
        "orbit_type_en": "Type-II Mars Transfer + 35-h Capture + PRM-1..3 + 4.5-h Science Orbit",
        "description_cn": (
            "NASA 火星大气与挥发物演化探测器（MAVEN），专用于研究火星高层大气逃逸与气候演变历史。"
            "2013 年 11 月 18 日由 Atlas V 401 发射进入 C3 = 12.22 km²/s² 地火转移轨道，历时 10 个月于 2014 年 9 月 22 日由 "
            "6 台 MR-107U 联氨主推力器（总推力 1,020 N）实施 37.5 分钟近火制动捕获入 34.8 小时大椭圆轨道，随后经 PRM-1/2/3 与近火点降低机动（PLM）"
            "精准进入 150 × 6,300 km、周期 4.54 小时的火星高层大气科学轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 2454.0,
            "dry_mass_kg": 809.0,
            "area_m2": 20.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "6× MR-107U 联氨主推力器 (1020 N, Isp 228 s)",
            "main_thrust_n": 1020.0,
            "isp_s": 228.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: 6×MR-107U 1020 N / 6×MR-106E 132 N)",
        "ephem_dir": "maven",
    },
    "HOPE": {
        "name_cn": "希望号 (Hope / Al-Amal)",
        "name_en": "Hope (Al-Amal)",
        "country": "阿联酋",
        "agency": "MBRSC",
        "agency_full": "MBRSC (UAE) / LASP",
        "cospar_id": "2020-047A",
        "year": 2020,
        "launch_vehicle": "H-IIA 202 (F42)",
        "launch_site": "日本种子岛宇宙中心 LA-Y1",
        "primary_cn": "希望号火星探测器",
        "primary_en": "EMM Hope Orbiter",
        "orbit_type_cn": "Type-I 地火转移 + 33.7h 捕获轨 + 远火点 TSM 升入 20,000×42,000 km 气象高轨",
        "orbit_type_en": "Type-I Mars Transfer + 33.7-h Capture + TSM to 20,000×42,000 km Science Orbit",
        "description_cn": (
            "阿拉伯联合酋长国首个行星际探测任务（Emirates Mars Mission / Al-Amal）。"
            "2020 年 7 月 19 日由日本 H-IIA F42 发射进入 C3 = 13.30 km²/s² 地火转移轨道，2021 年 2 月 9 日由 6 台 113 N 联氨推力器（678 N）"
            "实施 27 分钟近火制动捕获入 33.7 小时轨道，随后在远火点执行科学轨道过渡机动（TSM），抬升近火点至 20,000 km，进入 55 小时级独特低倾角高轨，实现火星全球昼夜气象监测。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1343.0,
            "dry_mass_kg": 543.0,
            "area_m2": 15.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "6× 113 N 联氨推力器 (678 N, Isp 225 s 估算)",
            "main_thrust_n": 678.0,
            "isp_s": 225.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: 6×113 N 主推 678 N / 2×113 N TCM)",
        "ephem_dir": "hope",
    },
    "MARS_EXPRESS": {
        "name_cn": "火星快车 (Mars Express)",
        "name_en": "Mars Express & Beagle 2",
        "country": "欧洲 (ESA)",
        "agency": "ESA",
        "agency_full": "ESA / Astrium",
        "cospar_id": "2003-022A",
        "year": 2003,
        "launch_vehicle": "联盟-FG / 弗雷盖特 (Soyuz-FG/Fregat)",
        "launch_site": "拜科努尔航天发射场 31/6 号工位",
        "primary_cn": "火星快车环绕器",
        "primary_en": "Mars Express Orbiter",
        "orbit_type_cn": "2003 大冲低能地火转移 + 小猎犬 2 号分离 + 10.3d 捕获 + 极轨变倾角 + 6.72h 科学轨",
        "orbit_type_en": "2003 Opposition Transfer + Beagle 2 Sep + 10.3-d Capture + Polar Plane Change + 6.72-h Science Orbit",
        "description_cn": (
            "欧空局（ESA）首个火星探测任务，抓住 2003 年 6 万年一遇火星大冲低能窗口（C3 = 8.79 km²/s²）发射。"
            "2003 年 12 月 19 日释放 60 kg 小猎犬 2 号着陆器后实施偏置机动，12 月 25 日圣诞节由 420 N S400 主发动机实施 32.3 分钟近火制动进入 10.33 天捕获轨，"
            "再经远火点极轨变倾角与三次远火点降轨（AL-1/2/3）进入 204 × 10,193 km、周期 6.72 小时的准极轨长期运行至今。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1223.0,
            "dry_mass_kg": 666.0,
            "area_m2": 14.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "EADS Astrium S400 双组元主发 (420 N, Isp 318 s)",
            "main_thrust_n": 420.0,
            "isp_s": 318.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: S400 420 N / 8×10 N RCS)",
        "ephem_dir": "mars_express",
    },
    "MOM": {
        "name_cn": "曼加里安号 (MOM / Mangalyaan)",
        "name_en": "MOM (Mangalyaan)",
        "country": "印度",
        "agency": "ISRO",
        "agency_full": "ISRO / URSC",
        "cospar_id": "2013-060A",
        "year": 2013,
        "launch_vehicle": "PSLV-XL (PSLV-C25)",
        "launch_site": "萨蒂什·达万航天中心 FLP",
        "primary_cn": "曼加里安号火星轨道器",
        "primary_en": "MOM Mangalyaan Orbiter",
        "orbit_type_cn": "多圈地球调相 TMI + 298 天地火巡航 + 440 N LAM 单次制动入 72.7h 大椭圆轨道",
        "orbit_type_en": "Earth Phasing TMI + 298-d Cruise + Single 440 N LAM MOI to 72.7-h Elliptical Orbit",
        "description_cn": (
            "印度空间研究组织（ISRO）首次火星探测任务，使印度成为亚洲首个一次成功入轨火星的国家。"
            "2013 年 11 月 5 日由 PSLV-C25 发射后经 6 次近地点变轨调相与 TMI（耗油 530.95 kg，离地质量 806.25 kg）进入 C3 = 9.82 km²/s² 地火转移轨道；"
            "2014 年 9 月 24 日由 440 N 液体远地点发动机（LAM）单次有限推力制动（Δv = 1,102.7 m/s）精准捕获入 ~422 × 76,994 km、周期 72.69 小时的大椭圆火星轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1337.2,
            "dry_mass_kg": 482.5,
            "area_m2": 11.5,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "440 N 液体远地点发动机 LAM (Isp 315 s)",
            "main_thrust_n": 440.0,
            "isp_s": 315.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: 440 N LAM / 8×22 N AOCS)",
        "ephem_dir": "mom",
    },
    "MRO": {
        "name_cn": "火星勘测轨道器 (MRO)",
        "name_en": "Mars Reconnaissance Orbiter (MRO)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / Lockheed Martin",
        "cospar_id": "2005-029A",
        "year": 2005,
        "launch_vehicle": "宇宙神 V 401 (Atlas V 401 AV-007)",
        "launch_site": "卡纳维拉尔角 SLC-41",
        "primary_cn": "MRO 火星勘测轨道器",
        "primary_en": "Mars Reconnaissance Orbiter",
        "orbit_type_cn": "Type-I 地火转移 + 35.5h 捕获轨 + 445 次大气制动 + 255×320 km 太阳同步科学轨",
        "orbit_type_en": "Type-I Transfer + 35.5-h Capture + 445-Pass Aerobraking + 255×320 km SSO Science Orbit",
        "description_cn": (
            "NASA 旗舰级高分辨率火星测绘与中继轨道器（搭载 HiRISE 相机）。2005 年 8 月 12 日由 Atlas V 401 发射进入 C3 = 16.32 km²/s² 地火转移轨道，"
            "2006 年 3 月 10 日由 6 台 MR-107N 主推力器（1,020 N）实施 27 分钟近火制动捕获入 35.5 小时轨道；"
            "随后历经 445 次火星高层大气制动（节约约 1,200 m/s 速度增量，零推进剂消耗）并经退轨微调进入 255 × 320 km、112 分钟太阳同步科学轨道，持续服役至今。"
        ),
        "spacecraft": {
            "initial_mass_kg": 2180.0,
            "dry_mass_kg": 1031.0,
            "area_m2": 20.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "6× MR-107N 联氨主推力器 (1020 N, Isp 230 s 估算)",
            "main_thrust_n": 1020.0,
            "isp_s": 230.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: 6×MR-107N 1020 N + 连续气动制动等效螺旋)",
        "ephem_dir": "mro",
    },
    "MARS_ODYSSEY": {
        "name_cn": "2001 火星奥德赛号 (Mars Odyssey)",
        "name_en": "2001 Mars Odyssey",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / Lockheed Martin",
        "cospar_id": "2001-013A",
        "year": 2001,
        "launch_vehicle": "德尔塔 II 7925 (Delta II 7925)",
        "launch_site": "卡纳维拉尔角 SLC-17A",
        "primary_cn": "2001 火星奥德赛轨道器",
        "primary_en": "2001 Mars Odyssey Orbiter",
        "orbit_type_cn": "地火转移 + LEROS-1B 18.6h 捕获 + 332 次大气制动 + 400 km 太阳同步科学轨",
        "orbit_type_en": "Earth-Mars Transfer + 18.6-h Capture + 332-Pass Aerobraking + 400 km SSO Orbit",
        "description_cn": (
            "人类历史上在火星轨道连续工作时间最长的航天器（自 2001 年服役至今），同时作为勇气号、机遇号、好奇号与毅力号的核心中继站。"
            "2001 年 4 月 7 日由 Delta II 7925 发射，10 月 24 日由 695 N LEROS-1B 双组元主发动机实施 19.7 分钟近火制动进入 18.6 小时捕获轨，"
            "随后历经 76 天、332 次大气制动（约 1,080 m/s 气动减速，零耗油）并微调进入 ~400 × 400 km 太阳同步测绘轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 729.7,
            "dry_mass_kg": 376.3,
            "area_m2": 12.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "LEROS-1B 双组元主发动机 (695 N, Isp 317 s)",
            "main_thrust_n": 695.0,
            "isp_s": 317.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: LEROS-1B 695 N + 连续气动制动等效螺旋)",
        "ephem_dir": "mars_odyssey",
    },
    "EXOMARS_TGO": {
        "name_cn": "火星痕量气体轨道器 (ExoMars TGO)",
        "name_en": "ExoMars TGO & Schiaparelli",
        "country": "欧洲 / 俄罗斯",
        "agency": "ESA / Roscosmos",
        "agency_full": "ESA / Roscosmos / Thales Alenia Space",
        "cospar_id": "2016-017A",
        "year": 2016,
        "launch_vehicle": "质子-M / 微风-M (Proton-M/Breeze-M)",
        "launch_site": "拜科努尔航天发射场 200/39 号工位",
        "primary_cn": "ExoMars TGO 轨道器",
        "primary_en": "ExoMars Trace Gas Orbiter",
        "orbit_type_cn": "大推力深空机动 (DSM-1) + Schiaparelli 分离 + ORM 抬轨 + 4-Sol 捕获 + 950 次大气制动",
        "orbit_type_en": "DSM-1 + Schiaparelli Sep + ORM + 4-Sol Capture + 950-Pass Aerobraking + 400 km Orbit",
        "description_cn": (
            "欧空局与俄罗斯联合实施的火星大气痕量气体探测任务（发射总重 4,332 kg）。2016 年 7 月 28 日由 424 N S400-15 主发动机实施约 348 m/s 深空机动（DSM-1），"
            "10 月 16 日释放 577 kg 斯基亚帕雷利（Schiaparelli）进入验证器后执行 ORM 轨道抬升，10 月 19 日实施长达 142 分钟的近火制动进入 4 火星日大椭圆捕获轨；"
            "随后历经 11 个月超 950 次火星大气制动进入 ~400 km 近圆科学轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4332.0,
            "dry_mass_kg": 1270.3,
            "area_m2": 22.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "Airbus DS S400-15 双组元主发 (424 N, Isp 321 s)",
            "main_thrust_n": 424.0,
            "isp_s": 321.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量有限推力: S400-15 424 N + 连续气动制动等效螺旋)",
        "ephem_dir": "exomars_tgo",
    },
    "MARS_2020": {
        "name_cn": "毅力号与机智号 (Mars 2020)",
        "name_en": "Mars 2020 Perseverance & Ingenuity",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL",
        "cospar_id": "2020-052A",
        "year": 2020,
        "launch_vehicle": "宇宙神 V 541 (Atlas V 541 AV-088)",
        "launch_site": "卡纳维拉尔角 SLC-41",
        "primary_cn": "毅力号巡航与着陆体 (Perseverance)",
        "primary_en": "Mars 2020 Perseverance",
        "orbit_type_cn": "2020 窗口直接地火转移 + 巡航级分离 + 双曲线直接再入 EDL 杰泽罗陨石坑",
        "orbit_type_en": "2020-Window Direct Transfer + Cruise Stage Sep + Direct-Entry EDL to Jezero Crater",
        "description_cn": (
            "NASA 火星 2020 旗舰采样与地外首飞任务，搭载 1,025 kg 毅力号火星车与 1.8 kg 机智号火星直升机。"
            "2020 年 7 月 30 日由 Atlas V 541 发射进入 C3 = 14.46 km²/s² 直接转移轨道，经 TCM-1/2/3 精准瞄准火星再入走廊；"
            "2021 年 2 月 18 日分离 539 kg 巡航级后，以约 -15.5° 航迹角直接切入 128 km 火星大气界面（EI），经气动减速、21.5 m 超音速降落伞与空中吊车精准软着陆杰泽罗陨石坑。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4060.0,
            "dry_mass_kg": 1025.0,
            "area_m2": 16.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "巡航级 4×4.4 N 联氨推力器 + 8×MR-80B 空中吊车",
            "main_thrust_n": 17.6,
            "isp_s": 225.0,
        },
        "integrator_label": "SciPy DOP853 (7D 变质量巡航 + 火星大气直接进入 EDL)",
        "ephem_dir": "mars_2020",
    },
}


def build_mars_packages(ephem: DE440Ephemeris, traj_dir: pathlib.Path) -> list[dict[str, Any]]:
    """Build Mars exploration mission packages and return catalog entries."""
    out_catalog: list[dict[str, Any]] = []
    mars_sum_path = HPOP_ROOT / "outputs" / "mars_summary.json"
    if not mars_sum_path.exists():
        return out_catalog
    print("8) Building Mars exploration mission packages ...")
    mars_list = json.loads(mars_sum_path.read_text(encoding="utf-8"))
    for item in mars_list:
        mid = item["mission_id"]
        csv_path = traj_dir / f"{mid}_full.csv"
        if not csv_path.exists():
            print(f"[SKIP] Missing {csv_path}")
            continue
        meta = MARS_MISSION_META.get(mid)
        if meta is None:
            print(f"[SKIP] No WebUI metadata for Mars mission {mid}")
            continue
        tr = read_mars_csv_trajectory(csv_path, max_points=6500, ephem=ephem)
        burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
        branches: list[dict[str, Any]] = [
            {
                "branch_id": "primary",
                "name_cn": meta["primary_cn"],
                "name_en": meta["primary_en"],
                "is_primary": True,
                "color": "#38bdf8",
            }
        ]
        for b_meta in item.get("branches", []):
            bid = b_meta["branch_id"]
            b_csv = traj_dir / f"{mid}__{bid}.csv"
            if b_csv.exists():
                b_tr = read_mars_csv_trajectory(b_csv, max_points=1200, ephem=ephem)
                branches.append({
                    "branch_id": bid,
                    "name_cn": b_meta.get("name_cn", bid),
                    "name_en": b_meta.get("name_en", bid),
                    "is_primary": False,
                    "color": b_meta.get("color", "#f97316"),
                    "tof_days": b_tr["tof_days"],
                    "phases": b_tr["phases"],
                    "maneuvers": [],
                    "trajectory": b_tr["series"],
                })
        min_jd, max_jd = _jd_span_with_branches(tr, branches)
        e_ring_jds = np.linspace(min_jd, min_jd + 365.25, 180)
        m_ring_jds = np.linspace(min_jd, min_jd + 687.0, 240)
        helio_orbits = {
            "earth": [[round(float(c), 1) for c in ephem.earth_heliocentric_state(float(j))[0]] for j in e_ring_jds],
            "mars": [[round(float(c), 1) for c in ephem.mars_heliocentric_state(float(j))[0]] for j in m_ring_jds],
        }
        sci = item.get("science_orbit", item.get("capture_orbit", {}))
        benchmarks: list[dict[str, str]] = []
        for bm in item.get("benchmarks", []):
            rec_txt = bm.get("reconstructed", "")
            err_txt = bm.get("error", "")
            if err_txt and err_txt not in rec_txt:
                rec_txt = f"{rec_txt} ({err_txt})"
            benchmarks.append({
                "metric": bm.get("metric_cn", bm.get("metric", "")),
                "historical": bm.get("historical", ""),
                "reconstructed": rec_txt,
            })
        vm_path = HPOP_ROOT / "data" / "flight_ephem" / meta["ephem_dir"] / "validation_metrics.json"
        if vm_path.exists():
            vm = json.loads(vm_path.read_text(encoding="utf-8"))
            au_pct = vm["cruise_pos_rmse_km"] / 149_597_870.7 * 100.0
            benchmarks.append({
                "metric": f"JPL Horizons 巡航实测比对 ({vm['overlap_epochs']} 点)",
                "historical": vm["source"],
                "reconstructed": (
                    f"位置 RMSE {vm['cruise_pos_rmse_km'] / 1e6:.4f}M km ({au_pct:.4f}% AU), "
                    f"速度 RMSE {vm['cruise_vel_rmse_ms']:.1f} m/s"
                ),
            })
        sci_period_h = sci.get("period_hr", sci.get("period_days", 0.0) * 24.0)
        mars_pkg = {
            "mission_id": mid,
            "domain": "mars",
            "category": "mars",
            "category_cn": "火星探测",
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "country": meta["country"],
            "agency": meta["agency_full"],
            "cospar_id": meta["cospar_id"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "launch_vehicle": meta["launch_vehicle"],
            "launch_site": meta["launch_site"],
            "orbit_type_cn": meta["orbit_type_cn"],
            "orbit_type_en": meta["orbit_type_en"],
            "description_cn": meta["description_cn"],
            "converged": bool(item.get("converged", True)),
            "sun_dir_eme2000": sun_unit_vec(ephem, 0.5 * (min_jd + max_jd)),
            "solar_ephem": build_solar_ephem(ephem, min_jd, max_jd),
            "helio_orbits": helio_orbits,
            "spacecraft": meta["spacecraft"],
            "spacecraft_image": get_spacecraft_image_meta(mid),
            "metrics": {
                "tof_days": tr["tof_days"],
                "total_dv_ms": round(item["total_dv_ms"], 1),
                "spacecraft_dv_ms": round(item["total_dv_ms"], 1),
                "propellant_used_kg": round(item.get("total_propellant_kg", item.get("propellant_used_kg", 0.0)), 1),
                "min_mars_alt_km": round(tr["min_r_mars_km"] - R_MARS, 2),
                "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                "mass_initial_kg": tr["mass_initial_kg"],
                "mass_final_kg": tr["mass_final_kg"],
                "science_orbit_label": (
                    f"{sci.get('hp_km', 0):.0f} × {sci.get('ha_km', 0):,.0f} km "
                    f"(i={sci.get('inc_deg', 0):.1f}°, T={sci_period_h:.2f}h)"
                ),
            },
            "benchmarks": benchmarks,
            "maneuvers": burns,
            "phases": tr["phases"],
            "references": item.get("references", []),
            "hpop_model": {
                "ephemeris": "JPL DE440s (日心 ICRF / 火心 MCI / 地心 EME2000 精确无缝交接)",
                "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐，离地阶段)",
                "mars_gravity": "GMM-3 8×8 (Pines 非奇异球谐 + IAU 2015 火星自转)",
                "third_bodies": "太阳、地球、月球、金星、火星、木星、土星全多体摄动",
                "non_gravitational": "1/r² 太阳光压 + 火星平滑大气阻力 (<300 km) + 广义相对论 1PN",
                "integrator": meta["integrator_label"],
            },
            "trajectory": tr["series"],
            "branches": branches,
        }
        (MISSIONS_OUT / f"{mid}.json").write_text(
            json.dumps(mars_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
        )
        out_catalog.append({
            "mission_id": mid,
            "domain": "mars",
            "category": "mars",
            "category_cn": "火星探测",
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "agency": meta["agency"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "orbit_type_cn": mars_pkg["orbit_type_cn"],
            "tof_days": tr["tof_days"],
            "total_dv_ms": round(item["total_dv_ms"], 1),
            "phase_count": len(tr["phases"]),
            "converged": bool(item.get("converged", True)),
        })
        print(f"  [OK] {mid} ({meta['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")
    return out_catalog


VOYAGER_MISSION_META: dict[str, dict[str, Any]] = {
    "VOYAGER_1": {
        "name_cn": "旅行者 1 号",
        "name_en": "Voyager 1",
        "country": "美国",
        "agency": "NASA / JPL",
        "agency_full": "NASA / JPL",
        "cospar_id": "1977-084A",
        "year": 1977,
        "launch_vehicle": "泰坦三号 E / 半人马座 (Titan IIIE / Centaur D-1T)",
        "launch_site": "卡纳维拉尔角空军基地 LC-41",
        "primary_cn": "旅行者 1 号深空探测器",
        "primary_en": "Voyager 1 Interstellar Probe",
        "orbit_type_cn": "双曲线逃逸 + 木星/土星（泰坦）引力助推 + 星际空间逃逸轨道",
        "orbit_type_en": "Hyperbolic Escape + Jupiter/Saturn (Titan) Gravity Assists + Interstellar Escape",
        "description_cn": (
            "人类历史上飞得最远的人造探测器。1977 年 9 月 5 日由泰坦三号 E 火箭以 C3=105.2 km²/s² 送入高速双曲线逃逸轨道，"
            "先后于 1979 年 3 月 5 日近距飞越木星、1980 年 11 月 12 日近距飞越土星与土卫六（泰坦）并向黄道面以北 35° 偏折；"
            "1990 年拍摄著名《暗淡蓝点》全家福，2012 年 8 月 25 日成为首个穿越日球层顶进入星际空间的人造物体，至 2026 年末距太阳约 173 AU。"
        ),
        "spacecraft": {
            "initial_mass_kg": 825.5,
            "dry_mass_kg": 721.9,
            "area_m2": 13.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "4×0.89 N Aerojet MR-103 联氨推力器集群 (3.56 N, Isp 220 s)",
            "main_thrust_n": 3.56,
            "isp_s": 220.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Voyager 1 (-31) Reconstructed + Jacobson 2022 DE440 Refit", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Kohlhase, C. E. & Penzo, P. A. (1977), Voyager Mission Description, Space Science Reviews 21:77-101", "url": "https://doi.org/10.1007/BF00200846"},
            {"title": "Stone, E. C. et al. (2013), Voyager 1 Observes Low-Energy Galactic Cosmic Rays in a Region Depleted of Heliospheric Ions, Science 341(6142)", "url": "https://doi.org/10.1126/science.1236408"},
            {"title": "NASA/JPL Voyager Mission Status & Interstellar Mission Archive", "url": "https://science.nasa.gov/mission/voyager/"},
        ],
    },
    "VOYAGER_2": {
        "name_cn": "旅行者 2 号",
        "name_en": "Voyager 2",
        "country": "美国",
        "agency": "NASA / JPL",
        "agency_full": "NASA / JPL",
        "cospar_id": "1977-076A",
        "year": 1977,
        "launch_vehicle": "泰坦三号 E / 半人马座 (Titan IIIE / Centaur D-1T)",
        "launch_site": "卡纳维拉尔角空军基地 LC-41",
        "primary_cn": "旅行者 2 号大巡游探测器",
        "primary_en": "Voyager 2 Grand Tour Probe",
        "orbit_type_cn": "外太阳系“大巡游”（木/土/天/海四重引力助推）+ 星际逃逸轨道",
        "orbit_type_en": "Outer Solar System Grand Tour (Jupiter/Saturn/Uranus/Neptune) + Interstellar Escape",
        "description_cn": (
            "人类航天史上唯一造访全部四颗巨行星（木星、土星、天王星、海王星）的探测器。借 175 年一遇的外行星连珠窗口于 1977 年 8 月 20 日发射，"
            "经 1979 年木星、1981 年土星、1986 年天王星与 1989 年海王星/海卫一（29,613 km 极近距）四重引力助推完成史诗级“大巡游”，"
            "2018 年 11 月 5 日穿越日球层顶进入星际空间，至 2026 年末距太阳约 144.8 AU。"
        ),
        "spacecraft": {
            "initial_mass_kg": 825.5,
            "dry_mass_kg": 721.9,
            "area_m2": 13.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "4×0.89 N Aerojet MR-103 联氨推力器集群 (3.56 N, Isp 220 s)",
            "main_thrust_n": 3.56,
            "isp_s": 220.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Voyager 2 (-32) Reconstructed + Jacobson 2022 DE440 Refit", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Kohlhase, C. E. & Penzo, P. A. (1977), Voyager Mission Description, Space Science Reviews 21:77-101", "url": "https://doi.org/10.1007/BF00200846"},
            {"title": "Stone, E. C. et al. (2019), Cosmic ray measurements from Voyager 2 as it crossed into interstellar space, Nature Astronomy 3:1013-1019", "url": "https://doi.org/10.1038/s41550-019-0928-3"},
            {"title": "NASA/JPL Voyager Mission Status & Grand Tour Archive", "url": "https://science.nasa.gov/mission/voyager/"},
        ],
    },
    "PIONEER_10": {
        "name_cn": "先驱者 10 号",
        "name_en": "Pioneer 10",
        "country": "美国",
        "agency": "NASA / Ames",
        "agency_full": "NASA / Ames Research Center",
        "cospar_id": "1972-012A",
        "year": 1972,
        "launch_vehicle": "宇宙神-半人马座 / Star-37E (Atlas SLV-3C / Centaur-D / TE364-4)",
        "launch_site": "卡纳维拉尔角空军基地 LC-36A",
        "primary_cn": "先驱者 10 号深空探测器",
        "primary_en": "Pioneer 10 Interstellar Probe",
        "orbit_type_cn": "首次穿越小行星带 + 木星引力助推 (2.89 R_J) + 双曲线太阳系逃逸轨道",
        "orbit_type_en": "First Asteroid Belt Crossing + Jupiter Gravity Assist (2.89 R_J) + Solar Escape",
        "description_cn": (
            "人类历史上首个成功穿越小行星带、首个近距探测木星并首个获得太阳系逃逸速度的深空探测器。"
            "1972 年 3 月 3 日发射，1973 年 12 月 4 日以约 20.6 万公里（2.89 倍木星半径）近距飞越木星，1983 年 6 月 13 日越过海王星轨道，"
            "2003 年 1 月 23 日传回最后信号，并沿金牛座方向持续飞向星际空间（2026 年末距太阳约 142.3 AU）。"
        ),
        "spacecraft": {
            "initial_mass_kg": 259.0,
            "dry_mass_kg": 223.0,
            "area_m2": 6.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "2×4.5 N 联氨单组元推力器组（6 推力器自旋姿轨控系统, Isp 220 s）",
            "main_thrust_n": 9.0,
            "isp_s": 220.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Pioneer 10 (-23) Reconstructed Ephemeris (PN10A-G)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Fimmel, R. O., Swindell, W., & Burgess, E. (1974), Pioneer Odyssey: Encounter with a Giant, NASA SP-349", "url": "https://science.nasa.gov/mission/pioneer-10/"},
            {"title": "Anderson, J. D. et al. (2002), Study of the anomalous acceleration of Pioneer 10 and 11, Phys. Rev. D 65, 082004", "url": "https://doi.org/10.1103/PhysRevD.65.082004"},
        ],
    },
    "PIONEER_11": {
        "name_cn": "先驱者 11 号",
        "name_en": "Pioneer 11",
        "country": "美国",
        "agency": "NASA / Ames",
        "agency_full": "NASA / Ames Research Center",
        "cospar_id": "1973-019A",
        "year": 1973,
        "launch_vehicle": "宇宙神-半人马座 / Star-37E (Atlas SLV-3D / Centaur-D1A / TE364-4)",
        "launch_site": "卡纳维拉尔角空军基地 LC-36B",
        "primary_cn": "先驱者 11 号木土双星探测器",
        "primary_en": "Pioneer 11 Jupiter-Saturn Probe",
        "orbit_type_cn": "木星极区极近距借力 (1.60 R_J) 横跨太阳系 + 人类首次土星环面飞越 (1.34 R_S) + 星际逃逸",
        "orbit_type_en": "Jupiter Polar Gravity Assist (1.60 R_J) + First Saturn Flyby (1.34 R_S) + Solar Escape",
        "description_cn": (
            "人类历史上首个造访土星及其光环系统的深空探测器。1973 年 4 月 6 日发射，1974 年 4 月 26 日执行关键改道点火，"
            "于 1974 年 12 月 3 日以 1.60 倍木星半径极近距掠过木星极区并借力横跨内太阳系直奔土星；1979 年 9 月 1 日以 2.1 万公里高度近距穿越土星环面，"
            "为旅行者号铺平道路，1995 年 11 月传回最后遥测，至 2026 年末距太阳约 118.4 AU。"
        ),
        "spacecraft": {
            "initial_mass_kg": 259.0,
            "dry_mass_kg": 223.0,
            "area_m2": 6.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "2×4.5 N 联氨单组元推力器组（6 推力器自旋姿轨控系统, Isp 220 s）",
            "main_thrust_n": 9.0,
            "isp_s": 220.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Pioneer 11 (-24) Reconstructed Ephemeris (PN11A-G)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Fimmel, R. O., Van Allen, J., & Burgess, E. (1980), Pioneer: First to Jupiter, Saturn, and Beyond, NASA SP-446", "url": "https://science.nasa.gov/mission/pioneer-11/"},
            {"title": "Anderson, J. D. et al. (2002), Study of the anomalous acceleration of Pioneer 10 and 11, Phys. Rev. D 65, 082004", "url": "https://doi.org/10.1103/PhysRevD.65.082004"},
        ],
    },
    "NEW_HORIZONS": {
        "name_cn": "新视野号",
        "name_en": "New Horizons",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JHU-APL / SwRI",
        "cospar_id": "2006-001A",
        "year": 2006,
        "launch_vehicle": "Atlas V 551 / Centaur / Star 48B (AV-010)",
        "launch_site": "美国卡纳维拉尔角 SLC-41",
        "orbit_type_cn": "木星借力 → 冥王星-卡戎系统 → 柯伊伯带天体 Arrokoth 飞越逃逸",
        "orbit_type_en": "Jupiter GA → Pluto-Charon & 486958 Arrokoth Kuiper Belt Escape",
        "description_cn": (
            "人类首个造访冥王星-卡戎系统与柯伊伯带天体（486958 Arrokoth）的深空探测器。2006 年 1 月以创纪录 "
            "C3 = 157.75 km²/s² 发射离地，2007 年 2 月借木星引力弹弓加速近 4 km/s，2015 年 7 月历史性近距飞越"
            "冥王星系统，2019 年元旦飞越双叶状柯伊伯带天体 Arrokoth，截至 2026 年末已飞行至日心距约 66.3 AU。"
            "HPOP 全生命周期模型以 JPL DE440s 日心星历与 4 次 7D 变质量有限推力修正完整复现 20 年飞行轨迹，"
            "与 JPL Horizons (-98) 实飞星历全段 1,144 点比对中位相对误差仅 0.0004%。"
        ),
        "primary_cn": "新视野号探测器 (New Horizons)",
        "primary_en": "New Horizons Spacecraft",
        "spacecraft": {
            "initial_mass_kg": 478.0,
            "dry_mass_kg": 401.0,
            "area_m2": 4.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "2×4.4 N Aerojet MR-111C 联氨单组元轨控推力器 (8.8 N, Isp 220 s 工程估算)",
            "main_thrust_n": 8.8,
            "isp_s": 220.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: New Horizons (-98) Reconstructed Ephemeris (OD122/OD147/OD166)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Guo, Y. & Farquhar, R. W. (2008), New Horizons Mission Design, Space Science Reviews 140, 49–74", "url": "https://www2.boulder.swri.edu/pkb/ssr/ssr-mission-design.pdf"},
            {"title": "Guo, Y. et al. (2015), New Horizons Trajectory Design and Navigation to Pluto, ISSFD 2015", "url": "https://issfd.org/2015/files/downloads/papers/066_Guo.pdf"},
            {"title": "Stern, S. A. (2008), The New Horizons Pluto Kuiper Belt Mission, Space Science Reviews 140, 3–21", "url": "https://doi.org/10.1007/s11214-007-9295-y"},
            {"title": "NASA Science: New Horizons Mission Overview", "url": "https://science.nasa.gov/mission/new-horizons/"},
        ],
    },
    "JUNO": {
        "name_cn": "朱诺号",
        "name_en": "Juno",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / SwRI / Lockheed Martin",
        "cospar_id": "2011-040A",
        "year": 2011,
        "launch_vehicle": "Atlas V 551 (AV-029)",
        "launch_site": "美国卡纳维拉尔角 SLC-41",
        "orbit_type_cn": "2:1 共振深空机动地球借力 (ΔV-EGA, 556 km) → 木星 53.5 天极轨捕获 (90.3°)",
        "orbit_type_en": "2:1 ΔV-EGA Earth Flyby (556 km) → Jupiter 53.5-Day Polar Capture (90.3°)",
        "description_cn": (
            "人类首个仅依靠太阳能驱动进入木星极轨的深空探测器。2011 年 8 月搭乘 Atlas V 551 发射后，"
            "在 2012 年 8–9 月远日点执行两次 LEROS 1b 主发动机深空机动（DSM-1/2，合计 735.2 m/s），"
            "于 2013 年 10 月 9 日以 556 km 极低高度飞越地球完成 ΔV-EGA 引力弹弓加速，2016 年 7 月 5 日"
            "在距木星云顶约 4,093 km 处执行 37 分钟近木制动（JOI，546.0 m/s）精准进入 53.5 天 90.3° 极轨。"
            "HPOP 全阶段模型在 5 年日心巡航段与 JPL Horizons (-61) 360 点实飞星历比对中位相对误差仅 0.0031%，"
            "速度 RMSE 3.65 m/s。"
        ),
        "primary_cn": "朱诺号木星极轨探测器 (Juno)",
        "primary_en": "Juno Polar Orbiter",
        "spacecraft": {
            "initial_mass_kg": 3625.0,
            "dry_mass_kg": 1593.0,
            "area_m2": 65.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "LEROS 1b 645 N 双组元主发动机 (Isp 318.6 s, AIAA 2014-4149) + 12×RCS",
            "main_thrust_n": 645.0,
            "isp_s": 318.6,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Juno (-61) Reconstructed Ephemeris (juno_rec_orbit.bsp)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Kowalkowski, T. et al. (2014), Juno Deep Space Maneuvers & Earth Flyby, AIAA 2014-4149", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.2014-4149"},
            {"title": "JPL DESCANSO Book 16: Juno Telecommunications & Mission Architecture (Rev A)", "url": "https://descanso.jpl.nasa.gov/DPSummary/Descanso16_Juno_RevA.pdf"},
            {"title": "NASA/JPL Juno Launch Press Kit (2011)", "url": "https://www.jpl.nasa.gov/news/press_kits/juno/pdf/juno-lores.pdf"},
        ],
    },
    "CASSINI": {
        "name_cn": "卡西尼-惠更斯号",
        "name_en": "Cassini-Huygens",
        "country": "美国 / 欧洲 / 意大利",
        "agency": "NASA / ESA / ASI",
        "agency_full": "NASA / JPL / ESA / ASI",
        "cospar_id": "1997-061A",
        "year": 1997,
        "launch_vehicle": "Titan IVB / Centaur (TC-21)",
        "launch_site": "美国卡纳维拉尔角 LC-40",
        "orbit_type_cn": "VVEJGA 四次行星借力 (金-金-地-木) + 远日点 DSM → 土星 117 天捕获轨 (SOI)",
        "orbit_type_en": "VVEJGA 4-Planet Gravity Assist + Aphelion DSM → Saturn 117-Day Capture Orbit (SOI)",
        "description_cn": (
            "人类首颗环绕土星运行的旗舰级深空探测器，由 NASA、ESA 与 ASI 联合研制。1997 年 10 月 15 日搭乘"
            "大力神 IVB/半人马座发射后，采用经典 VVEJGA 轨道先后飞越金星（1998-04，284 km）、执行远日点深空机动"
            "（1998-12，452 m/s，89 min）、二次飞越金星（1999-06，600 km）、飞越地球（1999-08，1,157 km）与"
            "飞越木星（2000-12，137 R_J），于 2004 年 7 月 1 日执行 95.5 分钟 R-4D-11 主发动机土星入轨制动"
            "（SOI，615.0 m/s）精准进入 117.0 天环土星初始捕获轨道。HPOP 全阶段模型在 6.7 年（2,450 天）"
            "日心巡航段与 JPL Horizons (-82) 491 点实飞星历比对中位相对误差仅 0.0050%（0.00030 AU）。"
        ),
        "primary_cn": "卡西尼号土星轨道器 + 惠更斯号着陆器 (Cassini-Huygens)",
        "primary_en": "Cassini Orbiter & Huygens Probe",
        "spacecraft": {
            "initial_mass_kg": 5655.0,
            "dry_mass_kg": 2523.0,
            "area_m2": 18.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "Marquardt R-4D-11 445 N 双组元主发动机 (Isp 317 s, AIAA 1996-2864) + 16×RCS",
            "main_thrust_n": 445.0,
            "isp_s": 317.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Cassini (-82) Reconstructed Flight Ephemeris", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Goodson, T. D. et al. (1998), Cassini Maneuver Experience: Launch and Early Cruise, AIAA 1998-4224", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.1998-4224"},
            {"title": "Leeds, M. W. et al. (1996), Development of the Cassini Spacecraft Propulsion Subsystem, AIAA 1996-2864", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.1996-2864"},
            {"title": "JPL DESCANSO Book 17: Cassini Navigation Performance Assessment (Rev A, 2016)", "url": "https://descanso.jpl.nasa.gov/DPSummary/DESCANSO17_Cassini_RevA.pdf"},
        ],
    },
    "GALILEO": {
        "name_cn": "伽利略号木星探测器",
        "name_en": "Galileo",
        "country": "美国 / 德国",
        "agency": "NASA / JPL / DLR",
        "agency_full": "NASA / JPL / DLR (MBB RPM)",
        "cospar_id": "1989-084B",
        "year": 1989,
        "launch_vehicle": "Space Shuttle Atlantis (STS-34) / IUS-19",
        "launch_site": "美国肯尼迪航天中心 LC-39B",
        "orbit_type_cn": "VEEGA 三次借力 (金-地-地) + 951 Gaspra 飞越 → 木星 200 天捕获轨 (JOI) + PRM 抬升近木点至 10.7 R_J",
        "orbit_type_en": "VEEGA (Venus-Earth-Earth) + 951 Gaspra → Jupiter 200-Day Capture (JOI) + PRM (10.7 R_J)",
        "description_cn": (
            "人类首颗环绕木星运行的轨道器并携带首个木星大气探测头。1989 年 10 月 18 日搭乘亚特兰蒂斯号航天飞机（STS-34）"
            "配 IUS-19 上面级发射后，采用经典 VEEGA 轨道先后飞越金星（1990-02-10，高度 16,134 km）、首次飞越地球（1990-12-08，"
            "高度 971 km）、飞越小行星 951 Gaspra（1991-10-30）并超低空二次飞越地球（1992-12-08，高度 303.6 km）。1995 年 7 月"
            "释放 339 kg 大气探头后，于 1995-12-07 执行 53.5 分钟 MBB 400 N 主发动机 JOI 制动（732.95 m/s）进入 200 天环木星捕获轨，"
            "并在 1996-03-14 远木点执行 PRM（311.54 m/s）将近木点抬升至 10.70 R_J 避开强辐射带。6.13 年巡航段与 JPL Horizons (-77) "
            "449 点实飞星历中位相对误差 0.0510%（0.00252 AU）。"
        ),
        "primary_cn": "伽利略号木星轨道器 + 大气探头 (Galileo Orbiter & Probe)",
        "primary_en": "Galileo Jupiter Orbiter & Atmospheric Probe",
        "spacecraft": {
            "initial_mass_kg": 2562.0,
            "dry_mass_kg": 1298.0,
            "area_m2": 14.0,
            "cr": 1.3,
            "cd": 2.2,
            "engine_name": "MBB 400 N 双组元逆推模块 (RPM, Isp 308 s 工程估算) + 12×10 N RCS",
            "main_thrust_n": 400.0,
            "isp_s": 308.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Galileo (-77) Reconstructed Flight Ephemeris", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "JPL DESCANSO Monograph Series 13 Ch. 4: Galileo Telecommunications & Mission", "url": "https://descanso.jpl.nasa.gov/monograph/series13/DeepCommo_Chapter4--141029.pdf"},
            {"title": "Barber, T. J. et al. (1997), Galileo Propulsion System In-Flight Characterization, AIAA 1997-2946", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.1997-2946"},
            {"title": "NASA SP-4231: Galileo — Exploration of the Jovian System", "url": "https://www.nasa.gov/wp-content/uploads/2023/04/sp-4231.pdf"},
        ],
    },
    "JUICE": {
        "name_cn": "木星冰月探测器 (JUICE)",
        "name_en": "ESA JUICE",
        "country": "欧洲 (ESA)",
        "agency": "ESA",
        "agency_full": "European Space Agency (ESA / ESOC)",
        "cospar_id": "2023-053A",
        "year": 2023,
        "launch_vehicle": "Ariane 5 ECA+ (VA-260)",
        "launch_site": "法属圭亚那库鲁航天中心 ELA-3",
        "orbit_type_cn": "人类首次月-地双重借力 (LEGA) + 金星/二次地球借力 → 木星 180 天捕获轨 (JOI)",
        "orbit_type_en": "First-Ever Lunar-Earth Gravity Assist (LEGA) + V + E2 + E3 → Jupiter 180-Day Capture (JOI)",
        "description_cn": (
            "欧空局旗舰级木星冰卫星探测任务（Jupiter Icy Moons Explorer），旨在深度探测木卫三、木卫四与木卫二的冰下海洋。"
            "2023 年 4 月 14 日搭乘阿丽亚娜 5 型（VA-260）发射后，于 2023-11 执行大型巡航机动（DSM-1，207.4 m/s），随后在 2024 年 8 月"
            "完成航天史上首次月-地双重引力借力（LEGA：先 1,033 km 飞越月球、24 小时后再 6,639 km 飞越地球），并经 2025-08 金星、"
            "2026-09 地球 2 号与 2029-01 地球 3 号连续借力，于 2031-07-21 执行 425 N 主发动机 JOI 制动进入 180 天环木星捕获轨。"
            "8.3 年（3,015 天）巡航段与 JPL Horizons (-28) 604 点星历中位相对误差仅 0.0116%（0.000378 AU，速度 RMSE 8.93 m/s）。"
        ),
        "primary_cn": "ESA 木星冰月探测器 (JUICE)",
        "primary_en": "ESA Jupiter Icy Moons Explorer (JUICE)",
        "spacecraft": {
            "initial_mass_kg": 6070.0,
            "dry_mass_kg": 2420.0,
            "area_m2": 85.0,
            "cr": 1.35,
            "cd": 2.2,
            "engine_name": "425 N 双组元主发动机 (MMH/MON, Isp 318 s 工程估算) + 8×22 N 推力器",
            "main_thrust_n": 425.0,
            "isp_s": 318.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: ESA JUICE (-28) Trajectory Ephemeris", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "ESA Juice Spacecraft Specifications", "url": "https://www.esa.int/articles/about-us/directorates/science/juice/juice-spacecraft-specs"},
            {"title": "Dietz, S. et al. (2026), JUICE Lunar-Earth Gravity Assist Operations, ANGEO 44:1131", "url": "https://angeo.copernicus.org/articles/44/1131/2026/"},
            {"title": "Grasset, O. et al. (2013), JUpiter ICy moons Explorer (JUICE), Planetary & Space Science", "url": "https://ora.ox.ac.uk/objects/uuid:056e996b-8c7e-400f-a9d5-c069e3793bdd"},
        ],
    },
    "EUROPA_CLIPPER": {
        "name_cn": "欧罗巴快船",
        "name_en": "Europa Clipper",
        "country": "美国",
        "agency": "NASA / JPL",
        "agency_full": "NASA / JPL / JHUAPL",
        "cospar_id": "2024-182A",
        "year": 2024,
        "launch_vehicle": "SpaceX Falcon Heavy (FH-11)",
        "launch_site": "美国肯尼迪航天中心 LC-39A",
        "orbit_type_cn": "MEGA 火星-地球引力借力 → 2030-04 木星 198.7 天捕获轨 (JOI)",
        "orbit_type_en": "MEGA (Mars-Earth Gravity Assist) → April 2030 Jupiter 198.7-Day Capture Orbit (JOI)",
        "description_cn": (
            "NASA 迄今研制的最大行星探测旗舰航天器（太阳翼面积达 102 m²），专为近距飞越木卫二评估宜居性而设计。"
            "2024 年 10 月 14 日搭乘猎鹰重型火箭直入 C3 = 40.66 km²/s² 双曲线转移轨道，2025-03-01 近距飞越火星（MGA，r_min = 4,495 km），"
            "2026-12-03 重返近地执行地球引力借力（EGA，高度 3,251 km），并于 2030-04-11 抵达木星执行 8×27.5 N 并联主推力器 JOI 制动"
            "精准进入 198.7 天环木星捕获轨。5.5 年（2,005 天）MEGA 巡航段与 JPL Horizons (-159) 402 点星历中位相对误差仅 0.0264%（0.00164 AU）。"
        ),
        "primary_cn": "NASA 欧罗巴快船木星探测器 (Europa Clipper)",
        "primary_en": "NASA Europa Clipper Spacecraft",
        "spacecraft": {
            "initial_mass_kg": 5991.0,
            "dry_mass_kg": 3241.0,
            "area_m2": 102.0,
            "cr": 1.35,
            "cd": 2.2,
            "engine_name": "24×27.5 N 双组元推力器阵列 (8 台并联 JOI 220 N, Isp 305 s 工程估算)",
            "main_thrust_n": 220.0,
            "isp_s": 305.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons System: Europa Clipper (-159) Trajectory Ephemeris", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "Pappalardo, R. T. et al. (2024), Science Overview of the Europa Clipper Mission, SSR", "url": "https://asu.elsevierpure.com/en/publications/science-overview-of-the-europa-clipper-mission/"},
            {"title": "Cangahuala, L. A. et al. (2025), Europa Clipper Mission Design, Mission Plan, and Navigation, SSR 221:22", "url": "https://www.researchgate.net/publication/389008931_Europa_Clipper_Mission_Design_Mission_Plan_and_Navigation"},
            {"title": "NASA/JPL Europa Clipper Press Kit: Spacecraft", "url": "https://www.jpl.nasa.gov/press-kits/europa-clipper/mission/spacecraft/"},
        ],
    },
}


def read_voyager_csv_trajectory(csv_path: pathlib.Path, ephem: DE440Ephemeris) -> dict[str, Any]:
    """Read outer-planet Voyager CSV and attach DE440s giant-planet heliocentric coordinates."""
    rows: list[dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "utc": r["epoch_utc"],
                "jd": float(r["jd_tdb"]),
                "phase": r["phase"],
                "mass": float(r["mass_kg"]),
                "re": [float(r["x_eme2000_km"]), float(r["y_eme2000_km"]), float(r["z_eme2000_km"])],
                "ve": [float(r["vx_eme2000_kms"]), float(r["vy_eme2000_kms"]), float(r["vz_eme2000_kms"])],
                "rh": [float(r["x_helio_km"]), float(r["y_helio_km"]), float(r["z_helio_km"])],
                "vh": [float(r["vx_helio_kms"]), float(r["vy_helio_kms"]), float(r["vz_helio_kms"])],
                "r_sun": float(r["r_sun_km"]),
                "r_earth": float(r["r_earth_km"]),
                "r_moon": float(r["r_moon_km"]),
                "r_jupiter": float(r["r_jupiter_km"]),
                "r_saturn": float(r["r_saturn_km"]),
                "r_uranus": float(r["r_uranus_km"]),
                "r_neptune": float(r["r_neptune_km"]),
            })
    if not rows:
        raise ValueError(f"Empty Voyager trajectory CSV: {csv_path}")

    segments_raw: list[tuple[str, list[dict[str, Any]]]] = []
    for row in rows:
        if not segments_raw or segments_raw[-1][0] != row["phase"]:
            segments_raw.append((row["phase"], [row]))
        else:
            segments_raw[-1][1].append(row)

    phases_summary: list[dict[str, Any]] = []
    for seg_idx, (phase_name, seg_rows) in enumerate(segments_raw):
        pm = phase_meta(phase_name)
        dur_h = (seg_rows[-1]["jd"] - seg_rows[0]["jd"]) * 24.0
        dm = seg_rows[0]["mass"] - seg_rows[-1]["mass"]
        r_e_vals = [r["r_earth"] for r in seg_rows]
        r_s_vals = [r["r_sun"] for r in seg_rows]
        v_h_vals = [math.sqrt(r["vh"][0] ** 2 + r["vh"][1] ** 2 + r["vh"][2] ** 2) for r in seg_rows]
        phases_summary.append({
            "index": seg_idx,
            "phase": phase_name,
            "name_cn": pm["name_cn"],
            "name_en": pm["name_en"],
            "color": pm["color"],
            "start_utc": seg_rows[0]["utc"],
            "end_utc": seg_rows[-1]["utc"],
            "duration_h": round(dur_h, 3),
            "min_r_earth_km": round(min(r_e_vals), 2),
            "max_r_earth_km": round(max(r_e_vals), 2),
            "min_r_sun_au": round(min(r_s_vals) / 149_597_870.7, 3),
            "max_r_sun_au": round(max(r_s_vals) / 149_597_870.7, 3),
            "max_v_helio_kms": round(max(v_h_vals), 4),
            "mass_start_kg": round(seg_rows[0]["mass"], 2),
            "mass_end_kg": round(seg_rows[-1]["mass"], 2),
            "delta_mass_kg": round(dm, 2),
            "sample_count": len(seg_rows),
        })

    jd_arr, utc_arr, phase_idx_arr, mass_arr = [], [], [], []
    r_eme, v_eme, r_helio, v_helio = [], [], [], []
    r_earth_helio, r_jupiter_helio, r_saturn_helio, r_uranus_helio, r_neptune_helio = [], [], [], [], []
    r_moon_eme = []
    r_sun_arr, r_earth_arr, r_moon_arr = [], [], []
    r_jupiter_arr, r_saturn_arr, r_uranus_arr, r_neptune_arr = [], [], [], []

    cur_seg = 0
    for i, row in enumerate(rows):
        if i > 0 and row["phase"] != rows[i - 1]["phase"]:
            while cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg]["phase"] != row["phase"]:
                cur_seg += 1
            if cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg + 1]["phase"] == row["phase"]:
                if row["jd"] >= (segments_raw[cur_seg + 1][1][0]["jd"] - 1e-9):
                    cur_seg += 1
        jd = row["jd"]
        jd_arr.append(round(jd, 7))
        utc_arr.append(row["utc"])
        phase_idx_arr.append(cur_seg)
        mass_arr.append(round(row["mass"], 2))
        r_eme.append([round(c, 1) for c in row["re"]])
        v_eme.append([round(c, 4) for c in row["ve"]])
        r_helio.append([round(c, 1) for c in row["rh"]])
        v_helio.append([round(c, 4) for c in row["vh"]])
        r_earth_helio.append([round(row["rh"][k] - row["re"][k], 1) for k in range(3)])
        rj, _ = ephem.jupiter_heliocentric_state(jd)
        rs, _ = ephem.saturn_heliocentric_state(jd)
        ru, _ = ephem.uranus_heliocentric_state(jd)
        rn, _ = ephem.neptune_heliocentric_state(jd)
        rm_pos = ephem.moon_geocentric_pos(jd)
        r_jupiter_helio.append([round(float(c), 1) for c in rj])
        r_saturn_helio.append([round(float(c), 1) for c in rs])
        r_uranus_helio.append([round(float(c), 1) for c in ru])
        r_neptune_helio.append([round(float(c), 1) for c in rn])
        r_moon_eme.append([round(float(c), 1) for c in rm_pos])
        r_sun_arr.append(round(row["r_sun"], 1))
        r_earth_arr.append(round(row["r_earth"], 1))
        r_moon_arr.append(round(row["r_moon"], 1))
        r_jupiter_arr.append(round(row["r_jupiter"], 1))
        r_saturn_arr.append(round(row["r_saturn"], 1))
        r_uranus_arr.append(round(row["r_uranus"], 1))
        r_neptune_arr.append(round(row["r_neptune"], 1))

    return {
        "raw_count": len(rows),
        "sampled_count": len(rows),
        "start_utc": rows[0]["utc"],
        "end_utc": rows[-1]["utc"],
        "start_jd": rows[0]["jd"],
        "end_jd": rows[-1]["jd"],
        "tof_days": round(rows[-1]["jd"] - rows[0]["jd"], 2),
        "min_r_earth_km": round(min(r["r_earth"] for r in rows), 1),
        "min_r_jupiter_km": round(min(r["r_jupiter"] for r in rows), 1),
        "min_r_saturn_km": round(min(r["r_saturn"] for r in rows), 1),
        "min_r_uranus_km": round(min(r["r_uranus"] for r in rows), 1),
        "min_r_neptune_km": round(min(r["r_neptune"] for r in rows), 1),
        "mass_initial_kg": round(rows[0]["mass"], 2),
        "mass_final_kg": round(rows[-1]["mass"], 2),
        "phases": phases_summary,
        "series": {
            "jd": jd_arr,
            "utc": utc_arr,
            "phase_idx": phase_idx_arr,
            "mass_kg": mass_arr,
            "r_eme2000": r_eme,
            "v_eme2000": v_eme,
            "r_lci": r_eme,
            "v_lci": v_eme,
            "r_synodic": r_eme,
            "r_helio": r_helio,
            "v_helio": v_helio,
            "r_earth_helio": r_earth_helio,
            "r_jupiter_helio": r_jupiter_helio,
            "r_saturn_helio": r_saturn_helio,
            "r_uranus_helio": r_uranus_helio,
            "r_neptune_helio": r_neptune_helio,
            "r_moon_eme2000": r_moon_eme,
            "r_sun_km": r_sun_arr,
            "r_earth_km": r_earth_arr,
            "r_moon_km": r_moon_arr,
            "r_jupiter_km": r_jupiter_arr,
            "r_saturn_km": r_saturn_arr,
            "r_uranus_km": r_uranus_arr,
            "r_neptune_km": r_neptune_arr,
        },
    }


def build_voyager_packages(
    ephem: DE440Ephemeris,
    traj_dir: pathlib.Path,
    only_ids: set[str] | None = None,
) -> list[dict[str, Any]]:
    """Build Outer Planet & Interstellar (Pioneer 10/11 & Voyager 1/2) mission packages."""
    out_catalog: list[dict[str, Any]] = []
    voy_map: dict[str, Any] = {}
    val_map: dict[str, Any] = {}
    for s_file, v_file in (
        ("pioneer_summary.json", "pioneer_validation.json"),
        ("voyager_summary.json", "voyager_validation.json"),
        ("new_horizons_summary.json", "new_horizons_validation.json"),
        ("juno_summary.json", "juno_validation.json"),
        ("cassini_summary.json", "cassini_validation.json"),
        ("galileo_summary.json", "galileo_validation.json"),
        ("juice_summary.json", "juice_validation.json"),
        ("europa_clipper_summary.json", "europa_clipper_validation.json"),
    ):
        sp = HPOP_ROOT / "outputs" / s_file
        if sp.exists():
            sd = json.loads(sp.read_text(encoding="utf-8"))
            if "mission_id" in sd:
                voy_map[sd["mission_id"]] = sd
            else:
                voy_map.update(sd)
        vp = HPOP_ROOT / "outputs" / v_file
        if vp.exists():
            vd = json.loads(vp.read_text(encoding="utf-8"))
            if "mission_id" in vd:
                val_map[vd["mission_id"]] = vd
            else:
                val_map.update(vd)
    if not voy_map:
        return out_catalog
    print("9) Building all 10 outer-planet & interstellar mission packages (Pioneer 10/11, Voyager 1/2, Galileo, Cassini, New Horizons, Juno, JUICE, Europa Clipper) ...")

    c3_hist_map = {
        "PIONEER_10": "84.2 km²/s² (NASA/Ames)",
        "PIONEER_11": "87.7 km²/s² (NASA/Ames)",
        "VOYAGER_1": "105.2 km²/s² (NASA/JPL)",
        "VOYAGER_2": "102.6 km²/s² (NASA/JPL)",
        "NEW_HORIZONS": "157.75 km²/s² (Guo 2015 / APL)",
        "JUNO": "30.8–31.6 km²/s² (NASA/JPL)",
        "CASSINI": "16.6 km²/s² (NASA/JPL Titan IVB)",
        "GALILEO": "15.4 km²/s² (STS-34 / IUS-19, NASA/JPL)",
        "JUICE": "6.2 km²/s² (Ariane 5 VA-260, ESA)",
        "EUROPA_CLIPPER": "40.7 km²/s² (Falcon Heavy, NASA/JPL)",
    }
    fb_refs = {
        "PIONEER_10": {
            "jupiter": ("木星最近飞越 (1973-12-04)", "207,214 km (2.90 R_J, 36.01 km/s)"),
        },
        "PIONEER_11": {
            "jupiter": ("木星极区飞越 (1974-12-03)", "122,494 km (1.71 R_J, 46.35 km/s)"),
            "saturn": ("土星环面飞越 (1979-09-01)", "90,447 km (1.50 R_S, 30.20 km/s)"),
        },
        "VOYAGER_1": {
            "jupiter": ("木星最近飞越 (1979-03-05)", "348,483 km (4.87 R_J, 29.03 km/s)"),
            "saturn": ("土星最近飞越 (1980-11-12)", "184,835 km (3.07 R_S, 25.27 km/s)"),
        },
        "VOYAGER_2": {
            "jupiter": ("木星最近飞越 (1979-07-09)", "721,768 km (10.10 R_J)"),
            "saturn": ("土星最近飞越 (1981-08-26)", "163,250 km (2.71 R_S)"),
            "uranus": ("天王星最近飞越 (1986-01-24)", "107,130 km (4.19 R_U)"),
            "neptune": ("海王星最近飞越 (1989-08-25)", "29,613 km (1.20 R_N)"),
        },
        "NEW_HORIZONS": {
            "jupiter": ("木星引力借力飞越 (2007-02-28)", "2,304,505 km (32.23 R_J, 21.22 km/s)"),
            "pluto_barycenter": ("冥王星-卡戎质心飞越 (2015-07-14)", "冥王星中心 13,680 km (13.78 km/s)"),
        },
        "JUNO": {
            "earth_ega": ("地球引力借力飞越 (2013-10-09)", "559 km 高度 (6,937 km, JPL)"),
            "jupiter_joi": ("木星近木点入轨 (2016-07-05)", "~75,600 km (1.06 R_J, 53.5 天 90° 极轨)"),
        },
        "CASSINI": {
            "venus_1": ("金星 1 号借力飞越 (1998-04-26)", "284 km 高度 (6,336 km, 11.78 km/s)"),
            "venus_2": ("金星 2 号借力飞越 (1999-06-24)", "600 km 高度 (6,652 km, 13.63 km/s)"),
            "earth_ega": ("地球引力借力飞越 (1999-08-18)", "1,171 km 高度 (7,549 km, 19.0 km/s)"),
            "jupiter_jga": ("木星引力借力飞越 (2000-12-30)", "9,720,000 km (137 R_J, 11.6 km/s)"),
            "saturn_soi": ("土星入轨近土点 (2004-07-01)", "~80,000 km (1.33 R_S, 96 min SOI)"),
        },
        "GALILEO": {
            "venus_vga": ("金星引力借力飞越 (1990-02-10)", "16,123 km 高度 (22,175 km, 3.66 R_V)"),
            "earth_ega1": ("地球 1 号引力借力 (1990-12-08)", "960 km 高度 (7,338 km, 13.7 km/s)"),
            "earth_ega2": ("地球 2 号引力借力 (1992-12-08)", "303 km 高度 (6,681 km, 14.1 km/s)"),
            "jupiter_joi": ("木星入轨近木点 (1995-12-07)", "4.0 R_J (~286,000 km, 49 min JOI)"),
        },
        "JUICE": {
            "lega_moon": ("LEGA 月球借力飞越 (2024-08-19)", "752 km 高度 (2,490 km, ESA)"),
            "lega_earth": ("LEGA 地球借力飞越 (2024-08-20)", "6,839 km 高度 (13,217 km, ESA)"),
            "venus_vga": ("金星引力借力飞越 (2025-08-31)", "~5,100 km 高度 (~11,150 km, ESA)"),
            "earth_ega2": ("地球 2 号引力借力 (2026-09-28)", "~8,650 km 高度 (~15,028 km, ESA)"),
            "earth_ega3": ("地球 3 号引力借力 (2029-01-17)", "~4,670 km 高度 (~11,048 km, ESA)"),
            "jupiter_joi": ("木星入轨近木点 (2031-07-21)", "~12.8 R_J (~918,000 km, 180d 捕获轨)"),
        },
        "EUROPA_CLIPPER": {
            "mars_mga": ("火星引力借力飞越 (2025-03-01)", "~884–1,100 km 高度 (~4,280–4,500 km, JPL)"),
            "earth_ega": ("地球引力借力飞越 (2026-12-03)", "3,228 km 高度 (9,606 km, NASA/JPL)"),
            "jupiter_joi": ("木星入轨近木点 (2030-04-11)", "~11.8 R_J (~843,000 km, 198.7d 捕获轨)"),
        },
    }
    tour_prefix_map = {
        "PIONEER_10": "木星借力逃逸",
        "PIONEER_11": "木/土双星借力",
        "VOYAGER_1": "木/土双星借力",
        "VOYAGER_2": "木/土/天/海大巡游",
        "NEW_HORIZONS": "木星→冥王星→Arrokoth",
        "JUNO": "ΔV-EGA 地球借力 → 木星 53.5d 极轨",
        "CASSINI": "VVEJGA 四次借力 → 土星 117d 捕获轨",
        "GALILEO": "VEEGA 三次借力 → 木星 200d 捕获轨 + PRM",
        "JUICE": "LEGA 双借力 + 金/地借力 → 木星 180d 捕获轨",
        "EUROPA_CLIPPER": "MEGA 火/地借力 → 木星 198.7d 捕获轨",
    }

    for mid in ("PIONEER_10", "PIONEER_11", "VOYAGER_1", "VOYAGER_2", "NEW_HORIZONS", "JUNO", "CASSINI", "GALILEO", "JUICE", "EUROPA_CLIPPER"):
        if only_ids and mid not in only_ids:
            continue
        item = voy_map.get(mid)
        meta = VOYAGER_MISSION_META.get(mid)
        csv_path = traj_dir / f"{mid}_full.csv"
        if not item or not meta or not csv_path.exists():
            print(f"  [SKIP] Missing data for {mid}")
            continue

        tr = read_voyager_csv_trajectory(csv_path, ephem=ephem)
        burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
        min_jd, max_jd = tr["start_jd"], tr["end_jd"]

        # Real DE440s full heliocentric orbital rings (centered within DE440s 1849–2150 span)
        e_jds = np.linspace(min_jd, min_jd + 365.25, 96)
        j_jds = np.linspace(min_jd, min_jd + 4332.6, 144)
        s_jds = np.linspace(min_jd, min_jd + 10759.2, 180)
        u_jds = np.linspace(min_jd, min_jd + 30688.5, 200)
        n_jds = np.linspace(min_jd - 30090.0, min_jd + 30090.0, 220)
        helio_orbits = {
            "earth": [[round(float(c), 1) for c in ephem.earth_heliocentric_state(float(j))[0]] for j in e_jds],
            "jupiter": [[round(float(c), 1) for c in ephem.jupiter_heliocentric_state(float(j))[0]] for j in j_jds],
            "saturn": [[round(float(c), 1) for c in ephem.saturn_heliocentric_state(float(j))[0]] for j in s_jds],
            "uranus": [[round(float(c), 1) for c in ephem.uranus_heliocentric_state(float(j))[0]] for j in u_jds],
            "neptune": [[round(float(c), 1) for c in ephem.neptune_heliocentric_state(float(j))[0]] for j in n_jds],
        }

        flybys = item.get("flybys", {})
        val = val_map.get(mid, {})
        benchmarks: list[dict[str, str]] = [
            {
                "metric": "地球双曲线逃逸能量 (C3)",
                "historical": c3_hist_map.get(mid, "NASA/JPL"),
                "reconstructed": f"{item['c3_km2_s2']:.2f} km²/s²",
            }
        ]
        for pname, (lbl, hist_txt) in fb_refs[mid].items():
            fb = flybys.get(pname)
            if fb:
                benchmarks.append({
                    "metric": lbl,
                    "historical": hist_txt,
                    "reconstructed": f"{fb['r_min_km']:,.1f} km ({fb['r_min_radii']:.2f} R, {fb['v_rel_kms']:.2f} km/s)",
                })
        pt = val.get("planetary_tour", {})
        ic = val.get("interstellar_cruise", {})
        fh = val.get("full_helio_comparison", {})
        if pt:
            benchmarks.append({
                "metric": f"JPL Horizons 行星巡游段实测比对 ({pt['overlap_points']} 点)",
                "historical": val.get("source", "NASA/JPL Horizons"),
                "reconstructed": f"中位相对误差 {pt['pos_rel_median_pct']:.4f}%, 位置 RMSE {pt['pos_rmse_km'] / 1e6:.3f}M km, 速度 RMSE {pt['vel_rmse_ms']:.1f} m/s",
            })
        if ic:
            benchmarks.append({
                "metric": f"JPL Horizons 2026 年末星际位置 ({ic['overlap_points']} 点)",
                "historical": f"{ic['final_dist_ref_au']:.3f} AU (JPL Horizons)",
                "reconstructed": f"{ic['final_dist_hpop_au']:.3f} AU ({item['final_speed_kms']:.3f} km/s, 中位相对误差 {ic['pos_rel_median_pct']:.4f}%)",
            })
        if fh:
            benchmarks.append({
                "metric": f"JPL Horizons 20 年全段实飞比对 ({fh['overlap_points']} 点)",
                "historical": f"{fh['final_dist_ref_au']:.3f} AU ({val.get('source', 'NASA/JPL Horizons')})",
                "reconstructed": f"{fh['final_dist_hpop_au']:.3f} AU (中位相对误差 {fh['pos_rel_median_pct']:.4f}%, RMSE {fh['pos_rmse_km']:,.1f} km, 速度 RMSE {fh['vel_rmse_ms']:.1f} m/s)",
            })
        hc = val.get("helio_cruise_comparison", {})
        if hc:
            scid_lbl = val.get("scid", "-61")
            cruise_lbl_map = {
                "CASSINI": "6.7 年 VVEJGA 巡航",
                "GALILEO": "6.1 年 VEEGA 巡航",
                "JUICE": "8.3 年 LEGA-V-E-E 巡航",
                "EUROPA_CLIPPER": "5.5 年 MEGA 巡航",
            }
            cruise_lbl = cruise_lbl_map.get(mid, "5 年 ΔV-EGA 巡航")
            benchmarks.append({
                "metric": f"JPL Horizons ({scid_lbl}) {cruise_lbl}实飞比对 ({hc['n_points']} 点)",
                "historical": val.get("source", f"NASA/JPL Horizons ({scid_lbl})"),
                "reconstructed": f"中位相对误差 {hc['pos_rel_median_pct']:.4f}%, 位置 RMSE {hc['pos_rmse_km']:,.1f} km ({hc['pos_rmse_au']:.6f} AU), 速度 RMSE {hc['vel_rmse_ms']:.2f} m/s",
            })
        if mid == "JUNO":
            benchmarks.append({
                "metric": "远日点深空机动 (DSM-1 + DSM-2)",
                "historical": "732.2 m/s (344.3 + 387.9 m/s, AIAA 2014-4149)",
                "reconstructed": f"{item['dsm_total_dv_ms']:.2f} m/s (LEROS 1b 645 N 双次有限推力)",
            })
            benchmarks.append({
                "metric": "木星极轨捕获周期与倾角 (JOI)",
                "historical": "53.5 天极轨 (~90°), ~35 min 点火 (JPL)",
                "reconstructed": f"T = {item['joi_period_days']:.2f} 天, i = {item['joi_inclination_deg']:.2f}° (JOI {item['joi_dv_ms']:.2f} m/s)",
            })
        elif mid == "CASSINI":
            benchmarks.append({
                "metric": "远日点深空机动 (DSM, 1998-12-03)",
                "historical": "452 m/s, ~88 min 点火 (AIAA 1998-4224)",
                "reconstructed": f"{item['dsm_dv_ms']:.2f} m/s (R-4D-11 445 N 有限推力)",
            })
            benchmarks.append({
                "metric": "土星入轨制动与初始捕获轨 (SOI)",
                "historical": "626 m/s, 96 min 点火 → 117 天捕获轨 (ESA Bulletin 120)",
                "reconstructed": f"SOI {item['soi_dv_ms']:.2f} m/s → T = {item['soi_period_days']:.2f} 天, i = {item['soi_inclination_deg']:.2f}°",
            })
        elif mid == "GALILEO":
            benchmarks.append({
                "metric": "木星入轨制动 (JOI, 1995-12-07)",
                "historical": "645 m/s, 49 min 点火 → 198 天捕获轨 (AIAA 1997-2946; 含木卫一借力)",
                "reconstructed": f"JOI {item['joi_dv_ms']:.2f} m/s (MBB 400 N 有限推力) → T = {item['joi_period_days']:.2f} 天",
            })
            benchmarks.append({
                "metric": "远木点抬升近木点机动 (PRM, 1996-03-14)",
                "historical": "375 m/s → 抬升近木点至 ~10.7 R_J (NASA SP-4231)",
                "reconstructed": f"PRM {item['prm_dv_ms']:.2f} m/s → rp = {item['prm_perijove_rj']:.2f} R_J (剩余质量 {item['final_mass_kg']:.1f} kg)",
            })
        elif mid == "JUICE":
            benchmarks.append({
                "metric": "大型巡航深空机动 (DSM-1, 2023-11-17)",
                "historical": "~200 m/s, 43 min 点火 (ESA)",
                "reconstructed": f"{item['dsm_dv_ms']:.2f} m/s (425 N 主发动机有限推力)",
            })
            benchmarks.append({
                "metric": "木星入轨制动与捕获轨 (JOI, 2031-07-21)",
                "historical": "~180 天捕获轨 (含木卫三进近借力制动, ESA)",
                "reconstructed": f"JOI {item['joi_dv_ms']:.2f} m/s (无木卫三模型全推进捕获) → T = {item['joi_period_days']:.2f} 天",
            })
        elif mid == "EUROPA_CLIPPER":
            benchmarks.append({
                "metric": "木星入轨制动与捕获轨 (JOI, 2030-04-11)",
                "historical": "198.7 天捕获轨 (含木卫三进近制动 ~900 m/s, SSR 221:22)",
                "reconstructed": f"JOI {item['joi_dv_ms']:.2f} m/s (8×27.5 N 220 N 有限推力) → T = {item['joi_period_days']:.2f} 天",
            })

        final_dist_au = float(item.get("final_dist_au", 5.203))
        final_speed_kms = float(item.get("final_speed_kms", 13.06))
        if mid == "JUNO":
            tour_label = f"ΔV-EGA (556 km) → 木星 {item['joi_period_days']:.1f}d 极轨 ({item['joi_inclination_deg']:.1f}°)"
        elif mid == "CASSINI":
            tour_label = f"VVEJGA (金-金-地-木) → 土星 {item['soi_period_days']:.1f}d 捕获轨"
        elif mid == "GALILEO":
            tour_label = f"VEEGA (金-地-地) → 木星 {item['joi_period_days']:.0f}d 捕获轨 + PRM ({item['prm_perijove_rj']:.1f} R_J)"
        elif mid == "JUICE":
            tour_label = f"LEGA (月-地双借力) + V/E2/E3 → 木星 {item['joi_period_days']:.0f}d 捕获轨"
        elif mid == "EUROPA_CLIPPER":
            tour_label = f"MEGA (火-地借力) → 木星 {item['joi_period_days']:.1f}d 捕获轨"
        else:
            tour_label = f"{tour_prefix_map[mid]} · 2026 末 {final_dist_au:.1f} AU ({final_speed_kms:.2f} km/s)"

        voy_pkg = {
            "mission_id": mid,
            "domain": "outer",
            "category": "outer",
            "category_cn": "外行星 / 星际",
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "country": meta["country"],
            "agency": meta["agency_full"],
            "cospar_id": meta["cospar_id"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "launch_vehicle": meta["launch_vehicle"],
            "launch_site": meta["launch_site"],
            "orbit_type_cn": meta["orbit_type_cn"],
            "orbit_type_en": meta["orbit_type_en"],
            "description_cn": meta["description_cn"],
            "converged": True,
            "sun_dir_eme2000": sun_unit_vec(ephem, 0.5 * (min_jd + max_jd)),
            "solar_ephem": build_solar_ephem(ephem, min_jd, max_jd),
            "helio_orbits": helio_orbits,
            "spacecraft": meta["spacecraft"],
            "spacecraft_image": get_spacecraft_image_meta(mid),
            "metrics": {
                "tof_days": tr["tof_days"],
                "total_dv_ms": round(item["total_dv_ms"], 2),
                "spacecraft_dv_ms": round(item["total_dv_ms"], 2),
                "propellant_used_kg": round(item["propellant_used_kg"], 2),
                "final_dist_au": round(final_dist_au, 3),
                "final_speed_kms": round(final_speed_kms, 3),
                "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 1),
                "min_jupiter_km": tr["min_r_jupiter_km"],
                "min_saturn_km": tr["min_r_saturn_km"],
                "min_uranus_km": tr["min_r_uranus_km"],
                "min_neptune_km": tr["min_r_neptune_km"],
                "mass_initial_kg": tr["mass_initial_kg"],
                "mass_final_kg": tr["mass_final_kg"],
                "science_orbit_label": tour_label,
            },
            "benchmarks": benchmarks,
            "maneuvers": burns,
            "phases": tr["phases"],
            "references": meta["references"],
            "hpop_model": {
                "ephemeris": "JPL DE440s (日心 ICRF 1849–2150 全八大行星精密星历)",
                "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐，1977 离地逃逸段)",
                "third_bodies": "太阳、水/金/地/月/火/木/土/天/海全九天体 N 体引力摄动",
                "non_gravitational": "1/r² 太阳光压 (SRP) + 地球高层大气阻力 + 广义相对论 1PN",
                "integrator": "SciPy DOP853 (rtol=1e-11, 7D 变质量有限推力 TCM 微分修正打靶)",
            },
            "trajectory": tr["series"],
            "branches": [
                {
                    "branch_id": "primary",
                    "name_cn": meta["primary_cn"],
                    "name_en": meta["primary_en"],
                    "is_primary": True,
                    "color": "#38bdf8",
                }
            ],
        }
        (MISSIONS_OUT / f"{mid}.json").write_text(
            json.dumps(voy_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
        )
        out_catalog.append({
            "mission_id": mid,
            "domain": "outer",
            "category": "outer",
            "category_cn": "外行星 / 星际",
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "agency": meta["agency"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "orbit_type_cn": voy_pkg["orbit_type_cn"],
            "tof_days": tr["tof_days"],
            "total_dv_ms": round(item["total_dv_ms"], 1),
            "phase_count": len(tr["phases"]),
            "converged": True,
        })
        print(f"  [OK] {mid} ({meta['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")
    return out_catalog


SMALL_BODY_MISSION_META: dict[str, dict[str, Any]] = {
    "DART": {
        "name_cn": "双小行星重定向测试 (DART)",
        "name_en": "DART & LICIACube",
        "country": "美国 / 意大利",
        "agency": "NASA / ASI",
        "agency_full": "NASA / APL / ASI",
        "cospar_id": "2021-110A",
        "year": 2021,
        "launch_vehicle": "Falcon 9 Block 5",
        "launch_site": "美国范登堡太空军基地 SLC-4E",
        "orbit_type_cn": "日心直接拦截 → 迪莫弗斯 (Dimorphos) 动能撞击",
        "orbit_type_en": "Heliocentric Direct Intercept → Dimorphos Kinetic Impact",
        "primary_cn": "DART 撞击器 (含 LICIACube)",
        "primary_en": "DART Impactor (+ LICIACube)",
        "description_cn": "人类首次行星防御动能撞击验证任务，于 2021 年 11 月 24 日发射，释放意大利 LICIACube 立方星后于 2022 年 9 月 26 日以 6.14 km/s 精准撞击双小行星迪迪莫斯的卫星迪莫弗斯，将其绕转周期缩短约 33 分钟。",
        "tour_label": "日心直接拦截 → 迪莫弗斯动能撞击 (6.14 km/s)",
        "c3_hist": "~6.5 km²/s² (NASA/APL NTRS 20230015804)",
        "spacecraft": {
            "initial_mass_kg": 610.0,
            "dry_mass_kg": 500.0,
            "propellant_mass_kg": 50.0,
            "main_engine": "12× MR-103G 肼单组元 (~1 N×12) + NEXT-C 离子推力器演示",
            "main_thrust_n": 10.0,
            "main_isp_s": 220.0,
            "area_m2": 22.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "dimorphos_impact": ("迪莫弗斯动能撞击 (2022-09-26)", "6.145 km/s 撞击 (NASA/APL NTRS 20230015804)"),
        },
        "references": [
            {"title": "DART Final Technical Report (NASA NTRS 20230015804)", "url": "https://ntrs.nasa.gov/api/citations/20230015804/downloads/DART%20Final%20Technical%20Report.pdf"},
            {"title": "NAIF PDS4 DART SPICE Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/pds/pds4/dart/dart_spice/document/spiceds_v001.html"},
        ],
    },
    "HERA": {
        "name_cn": "赫拉号 (Hera)",
        "name_en": "ESA Hera",
        "country": "欧洲 (ESA)",
        "agency": "ESA",
        "agency_full": "欧洲空间局 (ESA)",
        "cospar_id": "2024-180A",
        "year": 2024,
        "launch_vehicle": "Falcon 9 Block 5",
        "launch_site": "美国卡纳维拉尔角 SLC-40",
        "orbit_type_cn": "火星引力借力 → 迪迪莫斯双小行星交会伴飞",
        "orbit_type_en": "Mars Gravity Assist → Didymos Binary Rendezvous",
        "primary_cn": "赫拉号主星 (含 Milani & Juventas)",
        "primary_en": "Hera Spacecraft (+ Milani & Juventas)",
        "description_cn": "欧洲空间局行星防御后续探测任务，2024 年 10 月发射，经 2025 年 3 月火星借力（同步飞越火卫二 Deimos）与两次深空机动后，于 2026 年底抵达迪迪莫斯/迪莫弗斯系统精细勘测 DART 撞击坑并释放两颗立方星。",
        "tour_label": "火星借力 (5,700 km) → 迪迪莫斯双小行星交会",
        "c3_hist": "~31.4 km²/s² (ESA Hera Media Kit Nov 2026)",
        "spacecraft": {
            "initial_mass_kg": 1081.0,
            "dry_mass_kg": 696.0,
            "propellant_mass_kg": 385.0,
            "main_engine": "6× 10 N 双组元轨控发动机 (30 N 并发, MMH/MON)",
            "main_thrust_n": 30.0,
            "main_isp_s": 295.0,
            "area_m2": 14.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "mars_mga": ("火星引力借力飞越 (2025-03-12)", "~5,700 km 高度 (ESA Hera Media Kit)"),
        },
        "references": [
            {"title": "ESA Hera Media Kit (Nov 2026)", "url": "https://media.esa.int/global/public/common/misc/2026/11/hera-media-kit-nov-2026-1794864022.pdf"},
            {"title": "ESA NEO Newsletter (Dec 2026)", "url": "https://neo.ssa.esa.int/documents/20126/419169/Newsletter+December+2026.pdf/23ca7a2b-7f20-e757-ddea-20f84171c93e?version=1.0&t=1796392933448"},
            {"title": "ESA SPICE Service — Hera", "url": "https://www.cosmos.esa.int/web/spice/hera"},
        ],
    },
    "OSIRIS_REX": {
        "name_cn": "奥西里斯-REx / APEX",
        "name_en": "OSIRIS-REx / OSIRIS-APEX",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / University of Arizona / Lockheed Martin",
        "cospar_id": "2016-055A",
        "year": 2016,
        "launch_vehicle": "Atlas V 411",
        "launch_site": "美国卡纳维拉尔角 SLC-41",
        "orbit_type_cn": "地球借力 → 贝努采样返回 → 3 次地球借力赴阿波菲斯",
        "orbit_type_en": "EGA → Bennu Sample Return → 3× EGA to Apophis",
        "primary_cn": "OSIRIS-REx / APEX 主探测器",
        "primary_en": "OSIRIS-REx / APEX Spacecraft",
        "description_cn": "美国首个小行星采样返回任务：2016 年发射，经 2017 年地球借力抵达近地小行星贝努 (101955 Bennu) 完成 TAG 采样，2023 年 9 月释放返回舱将 121.6 克样品送回地球；主星拓展为 OSIRIS-APEX，经 2025/2027/2029 三次地球借力于 2029 年 4 月交会阿波菲斯 (99942 Apophis)。",
        "tour_label": "贝努采样返回 (2023) → 3×EGA 拓展赴阿波菲斯 (2029)",
        "c3_hist": "29.0–29.3 km²/s² (NASA NTRS 20150021375)",
        "spacecraft": {
            "initial_mass_kg": 2110.0,
            "dry_mass_kg": 834.0,
            "propellant_mass_kg": 1230.0,
            "main_engine": "4× MR-107S (888 N) + 6× MR-106L (132 N) 肼单组元",
            "main_thrust_n": 888.0,
            "main_isp_s": 230.0,
            "area_m2": 12.0,
            "cr": 1.40,
        },
        "flyby_refs": {
            "earth_ega1": ("地球 1 号引力借力 (2017-09-22)", "17,237 km 高度 (NASA NTRS 20210025791)"),
            "earth_return": ("地球样品返回与飞越 (2023-09-24)", "释放 46 kg SRC 后飞越地球 (NASA/JPL)"),
            "apex_ega1": ("APEX 地球 1 号借力 (2025-09-23)", "~3,400–3,483 km 高度 (arXiv:2509.12351)"),
            "apex_ega3": ("APEX 地球 3 号借力 (2029-04-13)", "~2,000 km 级借力切入阿波菲斯交会 (JPL -64)"),
        },
        "references": [
            {"title": "OSIRIS-REx Proximity Operations & Navigation (NASA NTRS 20210025791)", "url": "https://ntrs.nasa.gov/api/citations/20210025791/downloads/OSIRIS_REx_ProxOps_and_Nav_Performance_final.pdf?attachment=true"},
            {"title": "OSIRIS-REx Trajectory Design (NASA NTRS 20150021375)", "url": "https://ntrs.nasa.gov/api/citations/20150021375/downloads/20150021375.pdf?attachment=true"},
            {"title": "OSIRIS-APEX Extended Mission Trajectory (arXiv:2509.12351v1)", "url": "https://arxiv.org/html/2509.12351v1"},
        ],
    },
    "STARDUST": {
        "name_cn": "星尘号 (Stardust-NExT)",
        "name_en": "Stardust / Stardust-NExT",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / Lockheed Martin",
        "cospar_id": "1999-003A",
        "year": 1999,
        "launch_vehicle": "Delta II 7426",
        "launch_site": "美国卡纳维拉尔角 SLC-17A",
        "orbit_type_cn": "地球借力 → 怀尔德 2 号彗星采样返回 → 坦普尔 1 号拓展飞越",
        "orbit_type_en": "EGA → 81P/Wild 2 Sample Return → 9P/Tempel 1 Flyby",
        "primary_cn": "星尘号主探测器",
        "primary_en": "Stardust / NExT Spacecraft",
        "description_cn": "人类首次彗星彗发与星际尘埃采样返回任务：1999 年发射，2001 年地球借力，2004 年以 237 km 近距穿越 81P/怀尔德 2 号彗发，2006 年 1 月释放返回舱以 12.9 km/s 创纪录速度再入地球；主星拓展为 Stardust-NExT，经 2009 年地球借力于 2011 年 2 月飞越 9P/坦普尔 1 号彗星。",
        "tour_label": "81P/Wild 2 彗星采样返回 (2006) → 9P/Tempel 1 飞越 (2011)",
        "c3_hist": "~26.0 km²/s² (NASA NTRS 20060028186)",
        "spacecraft": {
            "initial_mass_kg": 385.0,
            "dry_mass_kg": 259.6,
            "propellant_mass_kg": 80.0,
            "main_engine": "8× 4.41 N + 8× 1 N 肼单组元推力器 (N2H4)",
            "main_thrust_n": 35.3,
            "main_isp_s": 225.0,
            "area_m2": 6.5,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ega1": ("地球 1 号引力借力 (2001-01-15)", "6,008 km 高度 (NASA/JPL)"),
            "earth_return": ("地球样品返回与飞越 (2006-01-15)", "释放 45.8 kg SRC (12.9 km/s 再入)"),
            "earth_ega2": ("NExT 地球 2 号借力 (2009-01-14)", "9,157 km 高度 (NASA NTRS 20090004445)"),
        },
        "references": [
            {"title": "Stardust-NExT Navigation & Trajectory Design (NASA NTRS 20090004445)", "url": "https://ntrs.nasa.gov/api/citations/20090004445/downloads/20090004445.pdf"},
            {"title": "Stardust Earth Return & Entry Performance (NASA NTRS 20060028186)", "url": "https://ntrs.nasa.gov/api/citations/20060028186/downloads/20060028186.pdf"},
        ],
    },
    "ROSETTA": {
        "name_cn": "罗塞塔号与菲莱号",
        "name_en": "Rosetta & Philae",
        "country": "欧洲 (ESA)",
        "agency": "ESA",
        "agency_full": "欧洲空间局 (ESA)",
        "cospar_id": "2004-006A",
        "year": 2004,
        "launch_vehicle": "Ariane 5G+",
        "launch_site": "法属圭亚那库鲁 ELA-3",
        "orbit_type_cn": "3 地 1 火四次引力借力 → 斯坦斯/司琴星飞越 → 67P 彗星伴飞与着陆",
        "orbit_type_en": "3E+1M Gravity Assists → Steins & Lutetia → 67P Escort & Landing",
        "primary_cn": "罗塞塔号轨道器 (含菲莱着陆器)",
        "primary_en": "Rosetta Orbiter (+ Philae Lander)",
        "description_cn": "人类首次实现彗星轨道交会伴飞与彗核软着陆：2004 年发射，历经 3 次地球与 1 次火星（250 km 超低空）引力借力，顺访小行星斯坦斯与司琴星，经历 31 个月深空休眠后于 2014 年 8 月追上 67P 彗星、11 月释放菲莱着陆器，并持续伴飞至 2016 年 9 月受控降落彗核收官。",
        "tour_label": "3E+1M 四次借力 → 67P 彗星伴飞与菲莱着陆 (2014–2016)",
        "c3_hist": "~12.5 km²/s² (ESA Bulletin 123 / Horizons -226)",
        "spacecraft": {
            "initial_mass_kg": 3000.0,
            "dry_mass_kg": 1230.0,
            "propellant_mass_kg": 1670.0,
            "main_engine": "24× 10 N ArianeGroup 双组元推力器 (MMH/MON)",
            "main_thrust_n": 40.0,
            "main_isp_s": 292.0,
            "area_m2": 64.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ega1": ("地球 1 号引力借力 (2005-03-04)", "1,962 km 高度 (ESA Media Factsheet)"),
            "mars_mga": ("火星超低空借力 (2007-02-25)", "250 km 高度 (ESA Media Factsheet)"),
            "earth_ega2": ("地球 2 号引力借力 (2007-11-13)", "5,300 km 高度 (ESA)"),
            "earth_ega3": ("地球 3 号引力借力 (2009-11-13)", "2,490 km 高度 (ESA)"),
        },
        "references": [
            {"title": "ESA Rosetta Media Factsheet", "url": "https://www.esa.int/articles/about-us/directorates/science/rosetta/rosetta-media-factsheet"},
            {"title": "ESA Bulletin 123 — Rosetta Trajectory & Operations", "url": "https://www.esa.int/esapub/bulletin/bulletin123/bul123i_ferri.pdf"},
            {"title": "ESA Rosetta Blog — 2014 Rendezvous Maneuvers", "url": "https://blogs.esa.int/rosetta/2014/07/08/half-way-through-the-burns/"},
        ],
    },
    "LUCY": {
        "name_cn": "露西号 (Lucy)",
        "name_en": "NASA Lucy",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / SwRI / Lockheed Martin",
        "cospar_id": "2021-093A",
        "year": 2021,
        "launch_vehicle": "Atlas V 401",
        "launch_site": "美国卡纳维拉尔角 SLC-41",
        "orbit_type_cn": "3 次地球借力 → 主带双小行星 → 木星 L4 & L5 特洛伊群 12 年大巡游",
        "orbit_type_en": "3× EGA → Main-Belt Pair → Jupiter L4 & L5 Trojan 12-Yr Tour",
        "primary_cn": "露西号深空探测器",
        "primary_en": "Lucy Spacecraft",
        "description_cn": "人类首个专门探测木星特洛伊小行星群的深空任务：2021 年 10 月发射，借助 3 次地球引力弹弓在 12 年间先后飞越主带小行星 Dinkinesh（发现接触双星 Selam）、Donaldjohanson，以及木星 L4 群 4 颗特洛伊天体与 L5 群双星系统 Patroclus-Menoetius。",
        "tour_label": "3×EGA → Dinkinesh/Donaldjohanson → 木星 L4/L5 特洛伊群",
        "c3_hist": "28.635 km²/s² (NASA NTRS 20240000783)",
        "spacecraft": {
            "initial_mass_kg": 1550.0,
            "dry_mass_kg": 821.0,
            "propellant_mass_kg": 729.0,
            "main_engine": "Nammo LEROS 1c (458 N, MON/N2H4) + 6× MR-106L (132 N)",
            "main_thrust_n": 458.0,
            "main_isp_s": 324.0,
            "area_m2": 83.7,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ega1": ("地球 1 号引力借力 (2022-10-16)", "359.7 km 高度 (NTRS 20240000783)"),
            "earth_ega2": ("地球 2 号引力借力 (2024-12-13)", "356.4 km 高度 (Levison et al. 2025)"),
            "earth_ega3": ("地球 3 号引力借力赴 L5 (2030-12-26)", "614.9 km 高度 (JPL Horizons -49)"),
        },
        "references": [
            {"title": "NASA NSSDCA — Lucy (2021-093A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=2021-093A"},
            {"title": "Lucy Mission Navigation & EGA-1 Performance (NASA NTRS 20240000783)", "url": "https://ntrs.nasa.gov/api/citations/20240000783/downloads/Geeraert_SFMM2023_AAS_v2.pdf?attachment=true"},
            {"title": "Lucy Encounter with Dinkinesh & Selam (Levison et al. 2025)", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12226690/"},
        ],
    },
    "NEAR_SHOEMAKER": {
        "name_cn": "NEAR 舒梅克号 (爱神星)",
        "name_en": "NEAR Shoemaker",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JHU APL",
        "cospar_id": "1996-008A",
        "year": 1996,
        "launch_vehicle": "Delta II 7925-8",
        "launch_site": "美国卡纳维拉尔角 SLC-17B",
        "orbit_type_cn": "253 梅西尔德飞越 → 地球借力 → RND-1 故障复飞 → 433 爱神星环绕与软着陆",
        "orbit_type_en": "253 Mathilde Flyby → Earth GA → RND-1 Recovery → 433 Eros Orbit & Soft Landing",
        "primary_cn": "NEAR 舒梅克号探测器",
        "primary_en": "NEAR Shoemaker Spacecraft",
        "description_cn": "人类首颗环绕并成功软着陆近地小行星的探测器（发现级首项任务）：1996 年发射，1997 年飞越 C 型小行星 253 梅西尔德并执行 269 m/s 深空机动，1998 年 1 月 540 km 近地借力；在 1998 年底交会点火异常中止损失 29 kg 燃料后，于 1999 年 1 月执行 932 m/s 补救机动，最终于 2000 年情人节入轨 433 爱神星并于 2001 年 2 月软着陆收官。",
        "tour_label": "253 Mathilde (1997) → EGA (1998) → 433 Eros 入轨与软着陆 (2000–2001)",
        "c3_hist": "25.9–26.0 km²/s² (APL Tech. Digest 23-1)",
        "spacecraft": {
            "initial_mass_kg": 805.0,
            "dry_mass_kg": 487.0,
            "propellant_mass_kg": 318.1,
            "main_engine": "Aerojet LVA 467 N 双组元主发 (N2H4/N2O4) + 4× 20.9 N FVC",
            "main_thrust_n": 467.0,
            "main_isp_s": 313.55,
            "area_m2": 10.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ega1": ("地球引力借力 (1998-01-23)", "540 km 高度 (APL Tech. Digest 23-1)"),
        },
        "references": [
            {"title": "APL Technical Digest 23-1 — NEAR Trajectory Design & Navigation (Dunham et al.)", "url": "https://secwww.jhuapl.edu/techdigest/content/techdigest/pdf/V23-N01/23-01-Dunham.pdf"},
            {"title": "APL Technical Digest 19-2 — NEAR Propulsion System (Mosher et al.)", "url": "https://secwww.jhuapl.edu/techdigest/content/techdigest/pdf/V19-N02/19-02-Mosher.pdf"},
            {"title": "NASA NSSDCA — NEAR Shoemaker (1996-008A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1996-008A"},
        ],
    },
    "DEEP_IMPACT": {
        "name_cn": "深度撞击号 / EPOXI",
        "name_en": "Deep Impact / EPOXI",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / Ball Aerospace",
        "cospar_id": "2005-001A",
        "year": 2005,
        "launch_vehicle": "Delta II 7925",
        "launch_site": "美国卡纳维拉尔角 SLC-17B",
        "orbit_type_cn": "9P/坦普尔 1 号撞击飞越 → 3 次地球借力 → 103P/哈特雷 2 号拓展飞越",
        "orbit_type_en": "9P/Tempel 1 Impact & Flyby → 3× EGA → 103P/Hartley 2 Extended Flyby",
        "primary_cn": "深度撞击号飞越母船 (含 372 kg 撞击器)",
        "primary_en": "Deep Impact Flyby Spacecraft (+ 372 kg Impactor)",
        "description_cn": "2005 年 7 月 4 日释放 372 kg 铜芯撞击器以 10.2 km/s 高速撞击 9P/坦普尔 1 号彗核并由母船近距观测；随后母船拓展为 EPOXI 任务，历经 2007、2008、2010 年三次地球引力借力，于 2010 年 11 月以 694 km 近距飞越 103P/哈特雷 2 号彗星并持续巡航至 2013 年 8 月。",
        "tour_label": "9P/Tempel 1 撞击 (2005) → 3×EGA → 103P/Hartley 2 飞越 (2010)",
        "c3_hist": "10.86 km²/s² (JPL DESCANSO)",
        "spacecraft": {
            "initial_mass_kg": 973.0,
            "dry_mass_kg": 515.0,
            "propellant_mass_kg": 86.0,
            "main_engine": "4× 22 N + 4× 10 N 肼单组元吹压推力器 (N2H4)",
            "main_thrust_n": 88.0,
            "main_isp_s": 225.0,
            "area_m2": 7.9,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ega1": ("EPOXI 地球 1 号借力 (2007-12-31)", "15,567 km 高度, 6.94 km/s (AAS 18-226)"),
            "earth_ega2": ("EPOXI 地球 2 号借力 (2008-12-29)", "43,537 km 高度, 5.29 km/s (AAS 18-226)"),
            "earth_ega3": ("EPOXI 地球 3 号借力 (2010-06-27)", "30,506 km 高度, 5.73 km/s (AAS 18-226)"),
        },
        "references": [
            {"title": "JPL DESCANSO — Deep Impact Mission Summary", "url": "https://descanso.jpl.nasa.gov/DPSummary/di_article_cmp20050922.pdf"},
            {"title": "AAS 18-226 — Deep Impact / EPOXI Trajectory Evolution", "url": "https://descanso.jpl.nasa.gov/evolution/AAS_18-226.pdf"},
            {"title": "AAS 19-655 — EPOXI Mission Design & Navigation", "url": "https://descanso.jpl.nasa.gov/evolution/AAS_19-655_1.pdf"},
        ],
    },
    "DEEP_SPACE_1": {
        "name_cn": "深空一号 (Deep Space 1)",
        "name_en": "Deep Space 1 (NSTAR SEP)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL (New Millennium Program)",
        "cospar_id": "1998-061A",
        "year": 1998,
        "launch_vehicle": "Delta II 7326-9.5",
        "launch_site": "美国卡纳维拉尔角 SLC-17A",
        "orbit_type_cn": "7D 连续低推力太阳能电推 (NSTAR 离子发动机) → 9969 Braille & 19P/Borrelly 飞越",
        "orbit_type_en": "7D Continuous NSTAR Ion SEP → 9969 Braille & 19P/Borrelly Flybys",
        "primary_cn": "深空一号电推探测器",
        "primary_en": "Deep Space 1 SEP Spacecraft",
        "description_cn": "人类首次将太阳能电推进（SEP, NSTAR 30 cm 氙离子发动机, 19–92 mN, Isp ~2,900 s）作为主推进用于行星际深空任务：1998 年发射，经 24 段连续 7D 变质量低推力弧段，于 1999 年 7 月飞越小行星 9969 Braille，在星敏感器故障后通过软件重构恢复巡航，于 2001 年 9 月成功飞越 19P/博雷利彗星并运行至年底关机。",
        "tour_label": "NSTAR 连续离子电推 → 9969 Braille (1999) → 19P/Borrelly (2001)",
        "c3_hist": "2.99 km²/s² (NASA NSSDCA 1998-061A)",
        "spacecraft": {
            "initial_mass_kg": 486.3,
            "dry_mass_kg": 373.7,
            "propellant_mass_kg": 112.6,
            "main_engine": "NSTAR 30 cm 氙离子电推发动机 (19–92 mN, Isp ~2,900 s)",
            "main_thrust_n": 0.092,
            "main_isp_s": 2900.0,
            "area_m2": 14.46,
            "cr": 1.35,
        },
        "flyby_refs": {},
        "references": [
            {"title": "NASA NSSDCA — Deep Space 1 (1998-061A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1998-061A"},
            {"title": "NASA NTRS 20050245136 — Deep Space 1 Ion Propulsion Mission Performance", "url": "https://ntrs.nasa.gov/api/citations/20050245136/downloads/20050245136.pdf?attachment=true"},
            {"title": "Astronautix — NSTAR Ion Engine Specifications", "url": "https://astronautix.com/n/nstar.html"},
        ],
    },
    "DAWN": {
        "name_cn": "黎明号 (Dawn · 灶神星/谷神星)",
        "name_en": "NASA Dawn (Vesta & Ceres SEP)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL (Discovery Program)",
        "cospar_id": "2007-043A",
        "year": 2007,
        "launch_vehicle": "Delta II 7925H-9.5",
        "launch_site": "美国卡纳维拉尔角 SLC-17B",
        "orbit_type_cn": "7D 连续离子电推 (3× NSTAR SEP) + 火星引力借力 → 灶神星 (4 Vesta) → 谷神星 (1 Ceres)",
        "orbit_type_en": "7D Continuous NSTAR Ion SEP + Mars GA → 4 Vesta & 1 Ceres Orbit",
        "primary_cn": "黎明号主带双星探测器",
        "primary_en": "Dawn Main-Belt SEP Orbiter",
        "description_cn": "人类首个先后环绕两个地外天体（主带巨型小行星 4 Vesta 与矮行星 1 Ceres）的探测器：2007 年发射，配备 3 台 NSTAR 30 cm 氙离子推力器（19–92 mN, Isp 3,100 s, 携带 425 kg 氙气），2009 年 2 月 542 km 飞越火星借力，2011–2012 年环绕灶神星 14 个月，随后再启离子电推于 2015 年 3 月入轨谷神星并持续运行至 2018 年 10 月末。",
        "tour_label": "NSTAR SEP → Mars GA (2009) → 4 Vesta (2011–2012) → 1 Ceres (2015–2018)",
        "c3_hist": "11.29 km²/s² (JPL Horizons -203 / Delta II 7925H)",
        "spacecraft": {
            "initial_mass_kg": 1217.7,
            "dry_mass_kg": 747.1,
            "propellant_mass_kg": 470.6,
            "main_engine": "3× NSTAR 30 cm 氙离子电推 (单台 19–92 mN, Isp 3,100 s) + 12× 0.9 N 肼姿控",
            "main_thrust_n": 0.092,
            "main_isp_s": 3100.0,
            "area_m2": 36.4,
            "cr": 1.35,
        },
        "flyby_refs": {
            "mars_ga": ("火星引力借力 (2009-02-18)", "542 km 高度 (v_rel ~5.31 km/s, JPL Horizons -203)"),
        },
        "references": [
            {"title": "Thomas et al. (2011) — The Dawn Spacecraft and Mission (Space Sci. Rev. 163:175-249)", "url": "https://doi.org/10.1007/s11214-011-9852-2"},
            {"title": "Barber et al. (2019) — Dawn Mission Summary & End-of-Mission (AIAA 2019-3856)", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.2019-3856"},
            {"title": "Russell et al. (2007) — Dawn Mission to Vesta and Ceres", "url": "https://www.researchgate.net/publication/41625222_Dawn_Mission_to_Vesta_and_Ceres"},
        ],
    },
    "PSYCHE": {
        "name_cn": "灵神星号 (Psyche)",
        "name_en": "NASA Psyche (SPT-140 Hall SEP)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / ASU (Discovery Program)",
        "cospar_id": "2023-157A",
        "year": 2023,
        "launch_vehicle": "Falcon Heavy",
        "launch_site": "美国肯尼迪航天中心 LC-39A",
        "orbit_type_cn": "7D 连续霍尔电推 (4× SPT-140 SEP) + 火星引力借力 → 金属小行星 16 Psyche",
        "orbit_type_en": "7D Continuous SPT-140 Hall SEP + Mars GA → 16 Psyche",
        "primary_cn": "灵神星号霍尔电推探测器",
        "primary_en": "Psyche Hall-Effect SEP Spacecraft",
        "description_cn": "人类首次将大功率霍尔推力器（4 台 SPT-140, 240–280 mN, Isp 1,800 s, 携带 1,085.5 kg 氙气与 ~75 m² 双十字太阳翼）用于地月系以外深空探索：2023 年 10 月由猎鹰重型火箭发射，2026 年 5 月 15 日以 4,609 km 高度成功完成火星引力借力，目前正沿连续霍尔电推螺旋轨迹飞向富含金属的主带小行星 16 Psyche（预计 2029 年抵达）。",
        "tour_label": "SPT-140 霍尔电推 → Mars GA (2026-05) → 16 Psyche (2029)",
        "c3_hist": "33.99 km²/s² (JPL Horizons -255 / Falcon Heavy)",
        "spacecraft": {
            "initial_mass_kg": 2747.0,
            "dry_mass_kg": 1616.0,
            "propellant_mass_kg": 1131.0,
            "main_engine": "4× SPT-140 氙气霍尔推力器 (单台 240–280 mN, Isp 1,800 s) + 12× 0.5 N N2 冷气姿控",
            "main_thrust_n": 0.280,
            "main_isp_s": 1800.0,
            "area_m2": 75.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "mars_ga": ("火星引力借力 (2026-05-15)", "4,609 km 高度 (v_rel ~5.51 km/s, NASA/JPL Horizons -255)"),
        },
        "references": [
            {"title": "Polanskey et al. (2025) — Psyche Mission Description and Design Rationale (Space Sci. Rev.)", "url": "https://www.researchgate.net/publication/396497608_Psyche_Mission_Description_and_Design_Rationale"},
            {"title": "Snyder et al. (2024) — Electric Propulsion Commissioning on NASA Psyche (AIAA 2024-1958)", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.2024-1958"},
            {"title": "NASA (2026-05-19) — NASA's Psyche Mission Aces Mars Flyby", "url": "https://www.nasa.gov/missions/psyche-mission/nasas-psyche-mission-aces-mars-flyby-targets-metal-rich-asteroid/"},
        ],
    },
    "HAYABUSA2": {
        "name_cn": "隼鸟二号 (Hayabusa2 / #)",
        "name_en": "JAXA Hayabusa2 / Hayabusa2#",
        "country": "日本",
        "agency": "JAXA",
        "agency_full": "JAXA / ISAS",
        "cospar_id": "2014-076A",
        "year": 2014,
        "launch_vehicle": "H-IIA 202 (F26)",
        "launch_site": "日本种子岛航天中心 LP-1",
        "orbit_type_cn": "7D 微波离子电推 (4× μ10 SEP) + 地球借力 → 龙宫 (Ryugu) 采样返回 → 鸟船 (98943 Torifune) 拓展飞越",
        "orbit_type_en": "7D μ10 Microwave Ion SEP + EGA → 162173 Ryugu Sample Return → 98943 Torifune Flyby",
        "primary_cn": "隼鸟二号采样返回探测器",
        "primary_en": "Hayabusa2 / Hayabusa2# SEP Spacecraft",
        "description_cn": "日本 JAXA 碳质近地小行星 162173 龙宫 (Ryugu) 采样返回与拓展任务：2014 年 12 月发射，装备 4 台 μ10 微波放电氙离子发动机（3 台并联 28 mN, Isp 3,000 s），2015 年 12 月以 3,142 km 高度完成首次地球借力，2018–2019 年在龙宫部署 MASCOT/MINERVA-II 与 SCI 撞击器并两次采样，2020 年 12 月 5 日飞越地球精准释放 16 kg 样品返回舱，随后开启 Hayabusa2# 拓展任务，于 2026 年 7 月 5 日以 ~744 m 近距成功飞越小行星 98943 鸟船 (Torifune)。",
        "tour_label": "μ10 SEP → EGA-1 (2015) → 162173 Ryugu (2018–2019) → 地球返回舱分离 (2020) → 98943 Torifune (2026)",
        "c3_hist": "21.01 km²/s² (JPL Horizons -37 / H-IIA 202)",
        "spacecraft": {
            "initial_mass_kg": 608.6,
            "dry_mass_kg": 455.0,
            "propellant_mass_kg": 114.5,
            "main_engine": "4× μ10 微波离子发动机 (3 台并联 28 mN, Isp 3,000 s) + 12× 20 N 化学姿控",
            "main_thrust_n": 0.028,
            "main_isp_s": 3000.0,
            "area_m2": 13.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ega1": ("首次地球引力借力 (2015-12-03)", "3,142 km 高度 (JAXA / JPL Horizons -37)"),
            "earth_return": ("地球返回与样品舱分离飞越 (2020-12-05)", "近地飞越释放 16 kg 返回舱 (2020-12-05 17:29 UTC)"),
        },
        "references": [
            {"title": "Tsuda et al. (2013) — System Design of the Hayabusa 2 Asteroid Sample Return Mission (Acta Astronautica)", "url": "https://doi.org/10.1016/j.actaastro.2013.06.028"},
            {"title": "Tsuda et al. (2020) — Hayabusa2 Mission Status: Landing, Roving and Cratering on Ryugu (Acta Astronautica)", "url": "https://doi.org/10.1016/j.actaastro.2020.02.035"},
            {"title": "JAXA Press Release (2026-07-30) — Hayabusa2# Successful Flyby of Asteroid (98943) Torifune", "url": "https://global.jaxa.jp/press/2026/07/20260730-1_e.html"},
            {"title": "JAXA DARTS — Hayabusa2 SPICE Kernel Archive (darts:hyb2-00600)", "url": "https://darts.isas.jaxa.jp/en/datasets/darts:hyb2-00600/"},
        ],
    },
    "GIOTTO": {
        "name_cn": "乔托号 (Giotto)",
        "name_en": "ESA Giotto (1P/Halley & 26P/Grigg-Skjellerup)",
        "country": "欧洲",
        "agency": "ESA",
        "agency_full": "European Space Agency (ESA)",
        "cospar_id": "1985-056A",
        "year": 1985,
        "launch_vehicle": "Ariane 1 (V14) + Mage 1S",
        "launch_site": "法属圭亚那库鲁航天中心 ELA-1",
        "orbit_type_cn": "日心转移 → 1P/哈雷彗星 596 km 近距飞越 → 首次行星际地球引力借力 → 26P/格里格-斯基勒鲁普彗星飞越",
        "orbit_type_en": "Heliocentric Transfer → 1P/Halley 596 km Flyby → First Earth GA → 26P/Grigg-Skjellerup",
        "primary_cn": "乔托号彗星飞越探测器",
        "primary_en": "Giotto Comet Flyby Probe",
        "description_cn": "欧空局首个深空探测器：1985 年 7 月 2 日发射并在 GTO 由 Mage 1S 固体发动机注入日心轨道（注入后质量 574 kg，干重 505 kg），1986 年 3 月 14 日以 68.37 km/s 相对速度在 596 km 处首次近距飞越 1P/哈雷彗星彗核；随后通过轨道修正进入休眠，于 1990 年 7 月 2 日完成人类航天史上首次深空地球引力借力，并在 1992 年 7 月 10 日于 ~200 km 处成功飞越 26P/格里格-斯基勒鲁普彗星。",
        "tour_label": "1P/Halley (596 km, 1986) → Earth GA (1990) → 26P/Grigg-Skjellerup (200 km, 1992)",
        "c3_hist": "~11.2 km²/s² (Ariane 1 + Mage 1S, ESA)",
        "spacecraft": {
            "initial_mass_kg": 574.0,
            "dry_mass_kg": 505.0,
            "propellant_mass_kg": 69.0,
            "main_engine": "8× 2 N 单组元肼姿轨控 (Isp ~220 s 工程估算; Mage 1S 注入后)",
            "main_thrust_n": 16.0,
            "main_isp_s": 220.0,
            "area_m2": 2.75,
            "cr": 1.30,
        },
        "flyby_refs": {
            "halley": ("1P/哈雷彗星近距飞越 (1986-03-14)", "596 ± 2 km, v_rel 68.37 km/s (Reinhard 1986)"),
            "earth_ga": ("地球引力借力 (1990-07-02)", "地心距 22,730 km / 高度 ~16,359 km (ESA GEM)"),
            "grigg_skjellerup": ("26P/格里格-斯基勒鲁普飞越 (1992-07-10)", "~200 km, v_rel 13.99 km/s (Grensemann 1993)"),
        },
        "references": [
            {"title": "Reinhard (1986) — The Giotto encounter with comet Halley (Nature 321:313-318)", "url": "https://doi.org/10.1038/321313a0"},
            {"title": "Grensemann & Schwehm (1993) — Giotto's Second Encounter: The Mission to Comet P/Grigg-Skjellerup (JGR)", "url": "https://doi.org/10.1029/93JA02528"},
            {"title": "ESA SPICE Service — Giotto SPICE Kernel Dataset", "url": "https://doi.org/10.5270/esa-5hwkedc"},
        ],
    },
    "HAYABUSA": {
        "name_cn": "隼鸟号 (Hayabusa / MUSES-C)",
        "name_en": "JAXA Hayabusa (25143 Itokawa Sample Return)",
        "country": "日本",
        "agency": "JAXA",
        "agency_full": "JAXA / ISAS",
        "cospar_id": "2003-019A",
        "year": 2003,
        "launch_vehicle": "M-V-5",
        "launch_site": "日本内之浦宇宙空间观测所",
        "orbit_type_cn": "7D 微波离子电推 EDVEGA (4× μ10 SEP) + 地球引力借力 → 25143 丝川小行星采样 → 实测 Horizons -130 轨迹返回地球",
        "orbit_type_en": "7D μ10 Ion SEP EDVEGA + EGA → 25143 Itokawa Sample Return → Earth Reentry",
        "primary_cn": "隼鸟号小行星采样返回探测器",
        "primary_en": "Hayabusa / MUSES-C SEP Spacecraft",
        "description_cn": "人类首次成功实现小行星采样返回的深空任务：2003 年 5 月 9 日由 M-V-5 火箭发射，搭载 4 台 μ10 微波放电氙离子发动机（3 台并联最大推力 24 mN, Isp ~3,100 s），2004 年 5 月 19 日完成电推-地球引力借力（EDVEGA），2005 年 9 月抵达近地小行星 25143 丝川 (Itokawa) 并完成着陆采样；历经反作用轮与化学推力器故障后凭离子发动机顽强返航，2009-01 至 2010-06 返回段与 JPL Horizons -130 实测星历对齐，2010 年 6 月 13 日释放 16.3 kg 返回舱安全再入澳大利亚伍默拉。",
        "tour_label": "μ10 SEP EDVEGA → Earth GA (2004) → 25143 Itokawa (2005–2007) → 地球采样返回 (2010)",
        "c3_hist": "~18.1 km²/s² (M-V-5, Kawaguchi et al. 2008)",
        "spacecraft": {
            "initial_mass_kg": 510.0,
            "dry_mass_kg": 360.7,
            "propellant_mass_kg": 133.0,
            "main_engine": "4× μ10 微波放电氙离子电推 (3 台并联 24 mN, Isp 3,100 s) + 12× 20 N 双组元姿控",
            "main_thrust_n": 0.024,
            "main_isp_s": 3100.0,
            "area_m2": 12.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ga": ("地球引力借力 EDVEGA (2004-05-19)", "2004-05-19 06:22 UTC, ~3,700 km 高度 (JAXA)"),
            "earth_return": ("地球返回与样品舱再入界面 (2010-06-13)", "2010-06-13 13:51 UTC 释放 16.3 kg 返回舱再入伍默拉"),
        },
        "references": [
            {"title": "Kuninaka et al. (2007) — Powered Flight of Electron Cyclotron Resonance Ion Engines on Hayabusa (JPP)", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/1.25434"},
            {"title": "Kawaguchi et al. (2008) — Hayabusa—Its technology and science accomplishment summary (Acta Astronautica)", "url": "https://doi.org/10.1016/j.actaastro.2008.01.028"},
            {"title": "Kuninaka et al. (2009) — Deep Space Exploration by Ion Engines on Hayabusa (IEPC-2009-267)", "url": "https://electricrocket.org/IEPC/IEPC-2009-267.pdf"},
            {"title": "NASA NTRS 20160000307 — Hayabusa Sample Return Capsule Reentry", "url": "https://ntrs.nasa.gov/api/citations/20160000307/downloads/20160000307.pdf"},
        ],
    },
    "TIANWEN_2": {
        "name_cn": "天问二号 (Tianwen-2)",
        "name_en": "CNSA Tianwen-2 (469219 Kamoʻoalewa & 311P/PANSTARRS)",
        "country": "中国",
        "agency": "CNSA",
        "agency_full": "国家航天局 / 中国空间技术研究院 (CNSA / CAST)",
        "cospar_id": "2025-114A",
        "year": 2025,
        "launch_vehicle": "长征三号乙遥一一〇 (LM-3B Y110)",
        "launch_site": "中国西昌卫星发射中心",
        "orbit_type_cn": "7D 太阳能离子电推 (SEP) → 469219 振荡天星采样 → 地球借力释放返回舱 → 311P/PANSTARRS 主带彗星交会",
        "orbit_type_en": "7D Xenon Ion SEP → 469219 Kamoʻoalewa Sample Return → Earth GA → 311P/PANSTARRS",
        "primary_cn": "天问二号小天体采样与主带彗星探测器",
        "primary_en": "Tianwen-2 Asteroid Sample Return & Main-Belt Comet Explorer",
        "description_cn": "中国首次小行星采样返回与主带彗星探测任务：2025 年 5 月 28 日由长征三号乙火箭发射（发射质量 ~2,100 kg，配备双 4.7 m 圆形柔性太阳翼 ~34 m²），2026 年 7 月抵达地球准卫星 469219 振荡天星 (Kamoʻoalewa) 并于 2026 年 12 月完成采样；后续规划 2027 年 4 月离轨返航、2027 年 11 月 29 日飞越地球释放返回舱并借力加速，最终沿连续电推螺旋轨迹于 2035 年 1 月抵达主带彗星 311P/PANSTARRS。（注：干重 1,050 kg、LIPS-300 级电推 240 mN / Isp 3,500 s 及返回舱 80 kg 为公开文献未披露参数之透明工程估算值。）",
        "tour_label": "SEP → 469219 Kamoʻoalewa (2026) → Earth GA & 返回舱 (2027) → 311P/PANSTARRS (2035)",
        "c3_hist": "~20.6 km²/s² (LM-3B Y110, 张荣桥等 2026 规划基准)",
        "spacecraft": {
            "initial_mass_kg": 2100.0,
            "dry_mass_kg": 1050.0,
            "propellant_mass_kg": 970.0,
            "main_engine": "LIPS-300 级氙离子电推 (~240 mN, Isp 3,500 s, 工程估算) + 490 N 双组元轨控 (工程估算)",
            "main_thrust_n": 0.240,
            "main_isp_s": 3500.0,
            "area_m2": 34.0,
            "cr": 1.35,
        },
        "flyby_refs": {
            "earth_ga": ("地球引力借力与返回舱释放 (2027-11-29 规划)", "~17,000 km 高度释放返回舱 (~80 kg 工程估算), 09:15 UTC 着陆"),
        },
        "references": [
            {"title": "CNSA (2025-05-29) — 天问二号探测器成功发射官方公报", "url": "https://www.cnsa.gov.cn/n6758823/n6758838/c10676920/content.html"},
            {"title": "Zhang et al. (2026) — Tianwen-2 Mission of China's Planetary Exploration Program (Space Sci. Rev. 222:11)", "url": "https://www.researchgate.net/publication/399898834_Tianwen-2_Mission_of_China's_Planetary_Exploration_Program"},
            {"title": "Wang et al. (2026) — Trajectory and Mission Design of Tianwen-2 (arXiv:2606.25512)", "url": "https://arxiv.org/pdf/2606.25512"},
        ],
    },
    "ICE_ISEE3": {
        "name_cn": "国际彗星探测器 (ICE / ISEE-3)",
        "name_en": "NASA ICE / ISEE-3 (21P/Giacobini-Zinner)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA Goddard Space Flight Center",
        "cospar_id": "1978-079A",
        "year": 1978,
        "launch_vehicle": "Thor-Delta 2914",
        "launch_site": "卡纳维拉尔角 SLC-17B",
        "orbit_type_cn": "日地 L1 Halo + 5 次月球借力逃逸 → 21P 彗星首次飞越",
        "orbit_type_en": "Sun-Earth L1 Halo + Lunar Swingby Escape → 21P Comet Flyby",
        "primary_cn": "ICE / ISEE-3 探测器",
        "primary_en": "ICE / ISEE-3 Spacecraft",
        "description_cn": "人类首个日地 L1 Halo 轨道探测器，1983 年通过 5 次月球借力（终末 119.4 km）改道飞向 21P/Giacobini-Zinner 彗星，1985-09-11 实现人类首次彗星近距飞越（7,862 km）。HPOP 自 1984-10-01 最终单圈截击弧段起算并实测对接 Horizons 90000319。",
        "tour_label": "L1 Halo → 月球借力逃逸 → 21P/Giacobini-Zinner (1985)",
        "c3_hist": "L1 Halo 逃逸 (1983-12-22 月球借力 119.4 km)",
        "spacecraft": {
            "initial_mass_kg": 479.0,
            "dry_mass_kg": 390.0,
            "propellant_mass_kg": 89.0,
            "main_engine": "12× 联氨单组元 RCS (总推力 22 N, Isp 220 s 工程估算)",
            "main_thrust_n": 22.0,
            "main_isp_s": 220.0,
            "area_m2": 6.0,
            "cr": 1.30,
        },
        "flyby_refs": {
            "21P_giacobini_zinner": ("21P/贾科比尼-津纳彗星飞越 (1985-09-11)", "历史最近距离 7,862 km, 相对速度 20.7 km/s"),
        },
        "references": [
            {"title": "NASA NSSDCA — ISEE-3 / ICE (1978-079A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1978-079A"},
            {"title": "eoPortal — ISEE-3 / ICE Mission", "url": "https://www.eoportal.org/satellite-missions/isee-3"},
        ],
    },
    "SAKIGAKE": {
        "name_cn": "先驱号 (Sakigake / MS-T5)",
        "name_en": "ISAS Sakigake (MS-T5, 1P/Halley)",
        "country": "日本",
        "agency": "ISAS",
        "agency_full": "ISAS / JAXA",
        "cospar_id": "1985-001A",
        "year": 1985,
        "launch_vehicle": "M-3SII-1",
        "launch_site": "内之浦宇宙空间观测所 M1",
        "orbit_type_cn": "直接日心转移 → 1P/哈雷彗星向阳侧远距飞越 (699 万 km)",
        "orbit_type_en": "Direct Heliocentric → 1P/Halley Distant Flyby (6.99M km)",
        "primary_cn": "先驱号 (Sakigake)",
        "primary_en": "Sakigake Probe",
        "description_cn": "日本首个深空探测器，验证 M-3SII 固体火箭与深空测控技术，1986 年 3 月 11 日在向阳侧约 699 万 km 处飞越 1P/哈雷彗星。HPOP 使用真实 JPL Horizons 1P/哈雷星历重建。",
        "tour_label": "直接发射 → 1P/Halley 向阳侧 6.99M km (1986-03)",
        "c3_hist": "M-3SII-1 直接逃逸 (ISAS, 1985)",
        "spacecraft": {
            "initial_mass_kg": 138.0,
            "dry_mass_kg": 128.0,
            "propellant_mass_kg": 10.0,
            "main_engine": "联氨单组元 3 N 级 (Isp 220 s 工程估算)",
            "main_thrust_n": 3.0,
            "main_isp_s": 220.0,
            "area_m2": 1.5,
            "cr": 1.30,
        },
        "flyby_refs": {
            "1P_halley": ("1P/哈雷彗星飞越 (1986-03-11)", "历史向阳侧最近距离 6,990,000 km, 相对速度 75.3 km/s"),
        },
        "references": [
            {"title": "ISAS/JAXA — Sakigake Mission Archive", "url": "https://www.isas.jaxa.jp/en/missions/spacecraft/past/sakigake.html"},
            {"title": "JAXA DARTS — Sakigake Data Archive", "url": "https://darts.isas.jaxa.jp/en/missions/sakigake"},
        ],
    },
    "SUISEI": {
        "name_cn": "彗星号 (Suisei / PLANET-A)",
        "name_en": "ISAS Suisei (PLANET-A, 1P/Halley)",
        "country": "日本",
        "agency": "ISAS",
        "agency_full": "ISAS / JAXA",
        "cospar_id": "1985-073A",
        "year": 1985,
        "launch_vehicle": "M-3SII-2",
        "launch_site": "内之浦宇宙空间观测所",
        "orbit_type_cn": "直接日心转移 → 1P/哈雷彗星向阳侧近距飞越 (151,000 km)",
        "orbit_type_en": "Direct Heliocentric → 1P/Halley Flyby (151,000 km)",
        "primary_cn": "彗星号 (Suisei)",
        "primary_en": "Suisei Probe",
        "description_cn": "先驱号姊妹星，搭载紫外成像仪观测哈雷彗星氢冕呼吸周期，1986 年 3 月 8 日在向阳侧 151,000 km 处成功飞越 1P/哈雷彗星。HPOP 使用真实 JPL Horizons 1P/哈雷星历重建。",
        "tour_label": "直接发射 → 1P/Halley 向阳侧 151,000 km (1986-03)",
        "c3_hist": "M-3SII-2 直接逃逸 (ISAS, 1985)",
        "spacecraft": {
            "initial_mass_kg": 140.0,
            "dry_mass_kg": 130.0,
            "propellant_mass_kg": 10.0,
            "main_engine": "联氨单组元 3 N 推力器 (Isp 220 s 工程估算)",
            "main_thrust_n": 3.0,
            "main_isp_s": 220.0,
            "area_m2": 1.5,
            "cr": 1.30,
        },
        "flyby_refs": {
            "1P_halley": ("1P/哈雷彗星飞越 (1986-03-08)", "历史向阳侧最近距离 151,000 km, 相对速度 73.0 km/s"),
        },
        "references": [
            {"title": "ISAS/JAXA — Suisei Mission Archive", "url": "https://www.isas.jaxa.jp/en/missions/spacecraft/past/suisei.html"},
            {"title": "JAXA DARTS — Suisei Data Archive", "url": "https://darts.isas.jaxa.jp/en/missions/suisei"},
        ],
    },
    "CONTOUR": {
        "name_cn": "彗星核巡游者 (CONTOUR)",
        "name_en": "NASA CONTOUR (Breakup / Fragment A)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JHU APL",
        "cospar_id": "2002-034A",
        "year": 2002,
        "launch_vehicle": "Delta II 7425-9.5",
        "launch_site": "卡纳维拉尔角 SLC-17A",
        "orbit_type_cn": "Star 30BP 离轨点火解体 → CONTOUR-A 日心碎片轨 (Horizons -204)",
        "orbit_type_en": "Star 30BP Breakup → CONTOUR-A Heliocentric Debris (Horizons -204)",
        "primary_cn": "CONTOUR-A 主碎片",
        "primary_en": "CONTOUR-A Fragment",
        "description_cn": "NASA 发现级彗星核巡游任务，2002 年 8 月 15 日在 Star 30BP 固体火箭地球逃逸点火期间解体失联。HPOP 直接以 JPL Horizons -204 (OD20A) 实测状态外推并定量比对。",
        "tour_label": "Star 30BP 解体 → CONTOUR-A 日心碎片轨 (2002–2003)",
        "c3_hist": "Star 30BP 逃逸点火解体 (Horizons -204)",
        "spacecraft": {
            "initial_mass_kg": 775.0,
            "dry_mass_kg": 328.0,
            "propellant_mass_kg": 447.0,
            "main_engine": "ATK Star 30BP 固体火箭 (26.77 kN, Isp 293 s)",
            "main_thrust_n": 26770.0,
            "main_isp_s": 293.0,
            "area_m2": 3.5,
            "cr": 1.30,
        },
        "flyby_refs": {},
        "references": [
            {"title": "NASA NSSDCA — CONTOUR (2002-034A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=2002-034A"},
            {"title": "JPL NAIF — CONTOUR SPK Archive", "url": "https://naif.jpl.nasa.gov/pub/naif/CONTOUR/kernels/spk/"},
        ],
    },
    "PROCYON": {
        "name_cn": "南河三号 (PROCYON)",
        "name_en": "JAXA/UTokyo PROCYON (I-COUPS SEP Microsat)",
        "country": "日本",
        "agency": "JAXA",
        "agency_full": "JAXA / University of Tokyo",
        "cospar_id": "2014-076D",
        "year": 2014,
        "launch_vehicle": "H-IIA F26",
        "launch_site": "日本种子岛宇宙中心 LA-Y1",
        "orbit_type_cn": "7D I-COUPS 氙离子电推 (330 μN) 试验弧段 + 故障滑行",
        "orbit_type_en": "7D I-COUPS Xenon SEP Test Arc + Post-Failure Coast",
        "primary_cn": "PROCYON 微卫星",
        "primary_en": "PROCYON Microsat",
        "description_cn": "随隼鸟二号同箭发射的 67 kg 深空微卫星，2015-02-22 至 03-10 执行 I-COUPS 330 μN 离子推进试验后因栅极短路故障放弃飞越 2000 DP107，随后完成地冕与 67P 紫外成像。经排查 Horizons/NAIF/DARTS 无公开星历。",
        "tour_label": "H-IIA 同箭逃逸 → I-COUPS 16 天电推试验 (2015)",
        "c3_hist": "与隼鸟二号同箭逃逸 (H-IIA F26)",
        "spacecraft": {
            "initial_mass_kg": 67.0,
            "dry_mass_kg": 64.5,
            "propellant_mass_kg": 2.5,
            "main_engine": "I-COUPS 氙离子推力器 (330 μN, Isp 1,000 s)",
            "main_thrust_n": 0.00033,
            "main_isp_s": 1000.0,
            "area_m2": 1.8,
            "cr": 1.30,
        },
        "flyby_refs": {},
        "references": [
            {"title": "eoPortal — PROCYON Mission", "url": "https://www.eoportal.org/satellite-missions/procyon"},
            {"title": "Campagnola et al. (2015) — PROCYON Trajectory Design (ISSFD 072)", "url": "https://issfd.org/2015/files/downloads/papers/072_Campagnola.pdf"},
        ],
    },
    "NEA_SCOUT": {
        "name_cn": "近地小行星侦察兵 (NEA Scout)",
        "name_en": "NASA NEA Scout (Artemis I 6U Solar Sail)",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA MSFC / JPL",
        "cospar_id": "2022-156H",
        "year": 2022,
        "launch_vehicle": "太空发射系统 SLS Block 1",
        "launch_site": "肯尼迪航天中心 LC-39B",
        "orbit_type_cn": "Artemis I 搭载释放 → 日心预测巡航轨 (Horizons -182)",
        "orbit_type_en": "Artemis I Deployment → Predicted Heliocentric Cruise (Horizons -182)",
        "primary_cn": "NEA Scout 6U 太阳帆",
        "primary_en": "NEA Scout 6U CubeSat",
        "description_cn": "NASA 6U 太阳帆立方星，原定飞越近地小行星 2020 GE，2022-11-16 随 Artemis I 部署后未能建立通信。HPOP 基于 JPL Horizons -182（neas_trj_ops_od000v4 预测星历）重建并比对。",
        "tour_label": "Artemis I 释放 → 日心预测轨 (Horizons -182)",
        "c3_hist": "Artemis I 部署 (Horizons -182 预测轨)",
        "spacecraft": {
            "initial_mass_kg": 14.0,
            "dry_mass_kg": 12.7,
            "propellant_mass_kg": 1.3,
            "main_engine": "86 m² 太阳帆 + R-236fa MiPS (部署后失联)",
            "main_thrust_n": 0.0,
            "main_isp_s": 0.0,
            "area_m2": 0.06,
            "cr": 1.30,
        },
        "flyby_refs": {},
        "references": [
            {"title": "NASA JPL — NEA Scout Solar Sail Mission", "url": "https://www.jpl.nasa.gov/news/nasa-solar-sail-mission-to-chase-tiny-asteroid-after-artemis-i-launch/"},
            {"title": "VACCO — NEA Scout MiPS Propulsion", "url": "https://cubesat-propulsion.com/nea-scout-propulsion-system/"},
        ],
    },
    "ODIN": {
        "name_cn": "奥丁号 (Odin / Brokkr-2)",
        "name_en": "AstroForge Odin (IM-2 NEA Probe)",
        "country": "美国",
        "agency": "AstroForge",
        "agency_full": "AstroForge Inc.",
        "cospar_id": "2025-038D",
        "year": 2025,
        "launch_vehicle": "Falcon 9 B1083-9 (IM-2)",
        "launch_site": "肯尼迪航天中心 LC-39A",
        "orbit_type_cn": "IM-2 搭载逃逸 → 日心预测巡航轨 (Horizons -10001001)",
        "orbit_type_en": "IM-2 Rideshare Escape → Predicted Heliocentric Cruise (Horizons -10001001)",
        "primary_cn": "Odin 探测器",
        "primary_en": "Odin Probe",
        "description_cn": "AstroForge 商业近地小行星探测器（目标金属型小行星 2022 OB5），2025-02-27 随 IM-2 发射后仅短暂接收信标，于 2025-03-06 宣告失联。HPOP 基于 JPL Horizons -10001001（预测星历）重建并比对。",
        "tour_label": "IM-2 搭载逃逸 → 日心预测轨 (Horizons -10001001)",
        "c3_hist": "IM-2 搭载逃逸 (Horizons -10001001 预测轨)",
        "spacecraft": {
            "initial_mass_kg": 120.0,
            "dry_mass_kg": 119.9,
            "propellant_mass_kg": 0.1,
            "main_engine": "化学推进 (2025-03-06 宣告失联)",
            "main_thrust_n": 0.0,
            "main_isp_s": 0.0,
            "area_m2": 1.5,
            "cr": 1.30,
        },
        "flyby_refs": {},
        "references": [
            {"title": "AstroForge — Odin Mission Debrief", "url": "https://www.astroforge.com/updates-collection/odint-mission-debrief"},
        ],
    },
}


def build_small_body_packages(
    ephem: DE440Ephemeris,
    traj_dir: pathlib.Path,
    only_ids: set[str] | None = None,
) -> list[dict[str, Any]]:
    """Build flagship Small-Body Exploration mission packages (Waves 1-5, 22/22 missions)."""
    out_catalog: list[dict[str, Any]] = []
    sb_ids = (
        "DART", "HERA", "OSIRIS_REX", "STARDUST", "ROSETTA", "LUCY",
        "NEAR_SHOEMAKER", "DEEP_IMPACT", "DEEP_SPACE_1",
        "DAWN", "PSYCHE", "HAYABUSA2",
        "GIOTTO", "HAYABUSA", "TIANWEN_2",
        "ICE_ISEE3", "SAKIGAKE", "SUISEI", "CONTOUR",
        "PROCYON", "NEA_SCOUT", "ODIN",
    )
    print("9) Building Small-Body Exploration mission packages ...")
    for mid in sb_ids:
        if only_ids and mid not in only_ids:
            continue
        sp = HPOP_ROOT / "outputs" / f"{mid.lower()}_summary.json"
        vp = HPOP_ROOT / "outputs" / f"{mid.lower()}_validation.json"
        csv_path = traj_dir / f"{mid}_full.csv"
        if not sp.exists() or not csv_path.exists():
            print(f"  [SKIP] Missing data for {mid}")
            continue
        item = json.loads(sp.read_text(encoding="utf-8"))
        val = json.loads(vp.read_text(encoding="utf-8")) if vp.exists() else {}
        meta = SMALL_BODY_MISSION_META[mid]
        tr = read_voyager_csv_trajectory(csv_path, ephem=ephem)
        burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
        min_jd, max_jd = tr["start_jd"], tr["end_jd"]

        e_jds = np.linspace(min_jd, min_jd + 365.25, 96)
        j_jds = np.linspace(min_jd, min_jd + 4332.6, 144)
        s_jds = np.linspace(min_jd, min_jd + 10759.2, 180)
        helio_orbits = {
            "earth": [[round(float(c), 1) for c in ephem.earth_heliocentric_state(float(j))[0]] for j in e_jds],
            "jupiter": [[round(float(c), 1) for c in ephem.jupiter_heliocentric_state(float(j))[0]] for j in j_jds],
            "saturn": [[round(float(c), 1) for c in ephem.saturn_heliocentric_state(float(j))[0]] for j in s_jds],
        }

        flybys = item.get("flybys", {})
        benchmarks: list[dict[str, str]] = [
            {
                "metric": "地球双曲线逃逸能量 (C3)",
                "historical": meta["c3_hist"],
                "reconstructed": f"{item['c3_km2_s2']:.3f} km²/s²",
            }
        ]
        for fkey, (lbl, hist_txt) in meta["flyby_refs"].items():
            fb = flybys.get(fkey)
            if fb:
                if "alt_km" in fb:
                    rec = f"高度 {fb['alt_km']:,.1f} km ({fb['r_min_radii']:.2f} R, {fb['v_rel_kms']:.2f} km/s, {fb['ca_utc'][:16]}Z)"
                else:
                    r_km = fb.get("r_min_km", fb.get("distance_km", 0.0))
                    rec = f"{r_km:,.1f} km ({fb['v_rel_kms']:.3f} km/s, {fb['ca_utc'][:16]}Z)"
                benchmarks.append({"metric": lbl, "historical": hist_txt, "reconstructed": rec})

        hc = val.get("helio_cruise_comparison", {})
        if hc:
            scid_lbl = val.get("scid", "")
            benchmarks.append({
                "metric": f"JPL Horizons ({scid_lbl}) 全生命周期实飞比对 ({hc['n_points']} 点, {hc['span_days']:.0f} 天)",
                "historical": val.get("source", f"NASA/JPL Horizons ({scid_lbl})"),
                "reconstructed": f"中位位置误差 {hc['pos_median_km']:,.1f} km ({hc['pos_rel_median_pct']:.4f}%), 速度 RMSE {hc['vel_rmse_ms']:.2f} m/s",
            })

        prop_used = round(float(item["initial_mass_kg"]) - float(item["final_mass_kg"]), 2)
        pkg = {
            "mission_id": mid,
            "domain": "outer",
            "category": "small_body",
            "category_cn": "小天体探测",
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "country": meta["country"],
            "agency": meta["agency_full"],
            "cospar_id": meta["cospar_id"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "launch_vehicle": meta["launch_vehicle"],
            "launch_site": meta["launch_site"],
            "orbit_type_cn": meta["orbit_type_cn"],
            "orbit_type_en": meta["orbit_type_en"],
            "description_cn": meta["description_cn"],
            "converged": bool(item.get("converged", True)),
            "sun_dir_eme2000": sun_unit_vec(ephem, 0.5 * (min_jd + max_jd)),
            "solar_ephem": build_solar_ephem(ephem, min_jd, max_jd),
            "helio_orbits": helio_orbits,
            "spacecraft": meta["spacecraft"],
            "spacecraft_image": get_spacecraft_image_meta(mid),
            "metrics": {
                "tof_days": tr["tof_days"],
                "total_dv_ms": round(float(item["total_dv_ms"]), 2),
                "spacecraft_dv_ms": round(float(item["total_dv_ms"]), 2),
                "propellant_used_kg": prop_used,
                "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 1),
                "min_jupiter_km": tr["min_r_jupiter_km"],
                "min_saturn_km": tr["min_r_saturn_km"],
                "mass_initial_kg": tr["mass_initial_kg"],
                "mass_final_kg": tr["mass_final_kg"],
                "science_orbit_label": meta["tour_label"],
            },
            "benchmarks": benchmarks,
            "maneuvers": burns,
            "phases": tr["phases"],
            "references": meta["references"],
            "hpop_model": {
                "ephemeris": "JPL DE440s (日心 ICRF 全八大行星精密星历)",
                "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐，离地逃逸与地球借力段)",
                "third_bodies": "太阳、水/金/地/月/火/木/土/天/海全九天体 N 体引力摄动",
                "non_gravitational": "1/r² 太阳光压 (SRP) + 地球高层大气阻力 + 广义相对论 1PN",
                "integrator": "SciPy DOP853 (rtol=1e-11, 7D 变质量有限推力 DSM/OCM/TCM 微分修正打靶)",
            },
            "trajectory": tr["series"],
            "branches": [
                {
                    "branch_id": "primary",
                    "name_cn": meta["primary_cn"],
                    "name_en": meta["primary_en"],
                    "is_primary": True,
                    "color": "#38bdf8",
                }
            ],
        }
        (MISSIONS_OUT / f"{mid}.json").write_text(
            json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
        )
        out_catalog.append({
            "mission_id": mid,
            "domain": "outer",
            "category": "small_body",
            "category_cn": "小天体探测",
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "agency": meta["agency"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "orbit_type_cn": pkg["orbit_type_cn"],
            "tof_days": tr["tof_days"],
            "total_dv_ms": round(float(item["total_dv_ms"]), 1),
            "phase_count": len(tr["phases"]),
            "converged": bool(item.get("converged", True)),
        })
        print(f"  [OK] {mid} ({meta['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")
    return out_catalog


def read_inner_planet_csv_trajectory(
    csv_path: pathlib.Path,
    ephem: DE440Ephemeris,
    target_body: str,
) -> dict[str, Any]:
    """Read inner-planet (Mercury/Venus) CSV and emit exact schema expected by webui/app.js."""
    tgt = target_body.lower()
    rows: list[dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "utc": r["epoch_utc"],
                "jd": float(r["jd_tdb"]),
                "phase": r["phase"],
                "mass": float(r["mass_kg"]),
                "re": [float(r["x_eme2000_km"]), float(r["y_eme2000_km"]), float(r["z_eme2000_km"])],
                "ve": [float(r["vx_eme2000_kms"]), float(r["vy_eme2000_kms"]), float(r["vz_eme2000_kms"])],
                "rh": [float(r["x_helio_km"]), float(r["y_helio_km"]), float(r["z_helio_km"])],
                "vh": [float(r["vx_helio_kms"]), float(r["vy_helio_kms"]), float(r["vz_helio_kms"])],
                "rt": [float(r["x_target_km"]), float(r["y_target_km"]), float(r["z_target_km"])],
                "vt": [float(r["vx_target_kms"]), float(r["vy_target_kms"]), float(r["vz_target_kms"])],
                "r_sun": float(r["r_sun_km"]),
                "r_earth": float(r["r_earth_km"]),
                "r_moon": float(r["r_moon_km"]),
                "r_mercury": float(r["r_mercury_km"]),
                "r_venus": float(r["r_venus_km"]),
                "r_mars": float(r["r_mars_km"]),
            })
    if not rows:
        raise ValueError(f"Empty inner-planet trajectory CSV: {csv_path}")

    segments_raw: list[tuple[str, list[dict[str, Any]]]] = []
    for row in rows:
        if not segments_raw or segments_raw[-1][0] != row["phase"]:
            segments_raw.append((row["phase"], [row]))
        else:
            segments_raw[-1][1].append(row)

    phases_summary: list[dict[str, Any]] = []
    for seg_idx, (phase_name, seg_rows) in enumerate(segments_raw):
        pm = phase_meta(phase_name)
        if tgt == "mercury" and phase_name == "finite_burn_moi":
            pm = {**pm, "name_cn": "近水制动捕获 (MOI)", "name_en": "Mercury Orbit Insertion (MOI)"}
        dur_h = (seg_rows[-1]["jd"] - seg_rows[0]["jd"]) * 24.0
        dm = seg_rows[0]["mass"] - seg_rows[-1]["mass"]
        r_e_vals = [r["r_earth"] for r in seg_rows]
        r_s_vals = [r["r_sun"] for r in seg_rows]
        r_me_vals = [r["r_mercury"] for r in seg_rows]
        r_ve_vals = [r["r_venus"] for r in seg_rows]
        v_h_vals = [math.sqrt(r["vh"][0] ** 2 + r["vh"][1] ** 2 + r["vh"][2] ** 2) for r in seg_rows]
        phases_summary.append({
            "index": seg_idx,
            "phase": phase_name,
            "name_cn": pm["name_cn"],
            "name_en": pm["name_en"],
            "color": pm["color"],
            "start_utc": seg_rows[0]["utc"],
            "end_utc": seg_rows[-1]["utc"],
            "duration_h": round(dur_h, 3),
            "min_r_earth_km": round(min(r_e_vals), 2),
            "max_r_earth_km": round(max(r_e_vals), 2),
            "min_r_mercury_km": round(min(r_me_vals), 2),
            "max_r_mercury_km": round(max(r_me_vals), 2),
            "min_r_venus_km": round(min(r_ve_vals), 2),
            "max_r_venus_km": round(max(r_ve_vals), 2),
            "min_r_target_km": round(min(r_me_vals if tgt == "mercury" else r_ve_vals), 2),
            "max_r_target_km": round(max(r_me_vals if tgt == "mercury" else r_ve_vals), 2),
            "min_r_sun_au": round(min(r_s_vals) / 149_597_870.7, 3),
            "max_r_sun_au": round(max(r_s_vals) / 149_597_870.7, 3),
            "max_v_helio_kms": round(max(v_h_vals), 4),
            "mass_start_kg": round(seg_rows[0]["mass"], 2),
            "mass_end_kg": round(seg_rows[-1]["mass"], 2),
            "delta_mass_kg": round(dm, 2),
            "sample_count": len(seg_rows),
        })

    jd_arr, utc_arr, phase_idx_arr, mass_arr = [], [], [], []
    r_eme, v_eme, r_helio, v_helio, r_target, v_target = [], [], [], [], [], []
    r_earth_helio, r_mercury_helio, r_venus_helio, r_mars_helio = [], [], [], []
    r_moon_eme = []
    r_sun_arr, r_earth_arr, r_moon_arr, r_merc_arr, r_venus_arr = [], [], [], [], []

    cur_seg = 0
    for i, row in enumerate(rows):
        if i > 0 and row["phase"] != rows[i - 1]["phase"]:
            while cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg]["phase"] != row["phase"]:
                cur_seg += 1
            if cur_seg + 1 < len(phases_summary) and phases_summary[cur_seg + 1]["phase"] == row["phase"]:
                if row["jd"] >= (segments_raw[cur_seg + 1][1][0]["jd"] - 1e-9):
                    cur_seg += 1
        jd = row["jd"]
        jd_arr.append(round(jd, 7))
        utc_arr.append(row["utc"])
        phase_idx_arr.append(cur_seg)
        mass_arr.append(round(row["mass"], 2))
        r_eme.append([round(c, 1) for c in row["re"]])
        v_eme.append([round(c, 4) for c in row["ve"]])
        r_helio.append([round(c, 1) for c in row["rh"]])
        v_helio.append([round(c, 4) for c in row["vh"]])
        r_target.append([round(c, 1) for c in row["rt"]])
        v_target.append([round(c, 4) for c in row["vt"]])
        r_earth_helio.append([round(row["rh"][k] - row["re"][k], 1) for k in range(3)])
        rme_pos, _ = ephem.mercury_heliocentric_state(jd)
        rve_pos, _ = ephem.venus_heliocentric_state(jd)
        rma_pos, _ = ephem.mars_heliocentric_state(jd)
        rm_pos = ephem.moon_geocentric_pos(jd)
        r_mercury_helio.append([round(float(c), 1) for c in rme_pos])
        r_venus_helio.append([round(float(c), 1) for c in rve_pos])
        r_mars_helio.append([round(float(c), 1) for c in rma_pos])
        r_moon_eme.append([round(float(c), 1) for c in rm_pos])
        r_sun_arr.append(round(row["r_sun"], 1))
        r_earth_arr.append(round(row["r_earth"], 1))
        r_moon_arr.append(round(row["r_moon"], 1))
        r_merc_arr.append(round(row["r_mercury"], 1))
        r_venus_arr.append(round(row["r_venus"], 1))

    return {
        "raw_count": len(rows),
        "sampled_count": len(rows),
        "start_utc": rows[0]["utc"],
        "end_utc": rows[-1]["utc"],
        "start_jd": rows[0]["jd"],
        "end_jd": rows[-1]["jd"],
        "tof_days": round(rows[-1]["jd"] - rows[0]["jd"], 2),
        "min_r_earth_km": round(min(r["r_earth"] for r in rows), 1),
        "min_r_mercury_km": round(min(r["r_mercury"] for r in rows), 1),
        "min_r_venus_km": round(min(r["r_venus"] for r in rows), 1),
        "min_r_sun_au": round(min(r["r_sun"] for r in rows) / 149_597_870.7, 3),
        "mass_initial_kg": round(rows[0]["mass"], 2),
        "mass_final_kg": round(rows[-1]["mass"], 2),
        "phases": phases_summary,
        "series": {
            "jd": jd_arr,
            "utc": utc_arr,
            "phase_idx": phase_idx_arr,
            "mass_kg": mass_arr,
            "r_eme2000": r_eme,
            "v_eme2000": v_eme,
            "r_helio": r_helio,
            "v_helio": v_helio,
            "r_target": r_target,
            "v_target": v_target,
            "v_lci": v_target,
            "r_earth_helio": r_earth_helio,
            "r_mercury_helio": r_mercury_helio,
            "r_venus_helio": r_venus_helio,
            "r_mars_helio": r_mars_helio,
            "r_moon_eme2000": r_moon_eme,
            "r_sun_km": r_sun_arr,
            "r_earth_km": r_earth_arr,
            "r_moon_km": r_moon_arr,
            "r_mercury_km": r_merc_arr,
            "r_venus_km": r_venus_arr,
        },
    }


INNER_PLANET_MISSION_META: dict[str, dict[str, Any]] = {
    "MARINER_10": {
        "category": "mercury",
        "category_cn": "水星探测",
        "target_body": "mercury",
        "name_cn": "水手 10 号",
        "name_en": "Mariner 10",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL",
        "cospar_id": "1973-085A",
        "year": 1973,
        "launch_vehicle": "宇宙神-半人马座 SLV-3D",
        "launch_site": "卡纳维拉尔角 LC-36B",
        "primary_cn": "水手 10 号探测器",
        "primary_en": "Mariner 10 Probe",
        "orbit_type_cn": "金星引力借力 + 三次 2:1 共振水星飞越",
        "orbit_type_en": "Venus GA + Triple 2:1 Resonant Mercury Flybys",
        "tour_label": "金星借力 + 3 次水星飞越 (最近 327 km)",
        "description_cn": (
            "人类历史上首个实施行星引力借力飞越的深空探测器，也是首个到访水星的航天器。"
            "1973 年 11 月 3 日发射后，于 1974 年 2 月 5 日借力金星进入与水星 2:1 太阳共振轨道，"
            "先后于 1974-03-29、1974-09-21 与 1975-03-16 完成三次水星飞越（最近仅 327 km），"
            "直至 1975 年 3 月 24 日氮气姿控燃料耗尽。"
        ),
        "spacecraft": {
            "initial_mass_kg": 502.9, "dry_mass_kg": 473.9, "area_m2": 9.0, "cr": 1.35, "cd": 2.2,
            "engine_name": "222 N 联氨单组元发动机 (Isp 235 s)", "main_thrust_n": 222.0, "isp_s": 235.0,
        },
        "references": [
            {"title": "Dunne & Burgess (1978), The Voyage of Mariner 10 (NASA SP-424)", "url": "https://ntrs.nasa.gov/citations/19780025314"},
            {"title": "JPL TM 33-734 (1976), Mariner Venus-Mercury 1973 Final Report", "url": "https://ntrs.nasa.gov/citations/19760019283"},
        ],
    },
    "MESSENGER": {
        "category": "mercury",
        "category_cn": "水星探测",
        "target_body": "mercury",
        "name_cn": "信使号",
        "name_en": "MESSENGER",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JHU-APL",
        "cospar_id": "2004-030A",
        "year": 2004,
        "launch_vehicle": "德尔塔 II 7925H (Delta II 7925H)",
        "launch_site": "卡纳维拉尔角 SLC-17B",
        "primary_cn": "信使号水星轨道器",
        "primary_en": "MESSENGER Orbiter",
        "orbit_type_cn": "1 地 + 2 金 + 3 水六次借力 + 12h/8h 极轨科学轨",
        "orbit_type_en": "6-GA (1E+2V+3M) + Mercury Polar Science Orbits",
        "tour_label": "6 次借力 + 287×15,231 km 极轨 (85.2°)",
        "description_cn": (
            "人类首颗环绕水星运行的人造卫星。2004 年 8 月 3 日发射后，历时 6.6 年完成 1 次地球、"
            "2 次金星与 3 次水星共 6 次引力借力及 5 次 LEROS-1b 645 N 主发深空机动，"
            "于 2011 年 3 月 18 日捕获进入水星极轨（12 h 周期，后续通过 OCM-7/8 降至 8 h 科学轨），"
            "累计运行 4,104 圈直至 2015 年 4 月 30 日受控撞击水星表面。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1107.9, "dry_mass_kg": 500.0, "area_m2": 6.5, "cr": 1.35, "cd": 2.2,
            "engine_name": "LEROS 1b 645 N 双组元 LVA (Isp 317 s)", "main_thrust_n": 645.0, "isp_s": 317.0,
        },
        "references": [
            {"title": "Solomon et al. (2007), MESSENGER Mission Overview, Space Sci. Rev. 131:3-39", "url": "https://doi.org/10.1007/s11214-007-9247-6"},
            {"title": "McAdams et al. (2007), MESSENGER Trajectory Design, Space Sci. Rev. 131:219-246", "url": "https://doi.org/10.1007/s11214-007-9162-x"},
        ],
    },
    "BEPICOLOMBO": {
        "category": "mercury",
        "category_cn": "水星探测",
        "target_body": "mercury",
        "name_cn": "贝皮科伦坡号",
        "name_en": "BepiColombo",
        "country": "欧洲 / 日本",
        "agency": "ESA/JAXA",
        "agency_full": "ESA / JAXA",
        "cospar_id": "2018-080A",
        "year": 2018,
        "launch_vehicle": "阿丽亚娜 5 ECA (Ariane 5 ECA)",
        "launch_site": "库鲁圭亚那航天中心 ELA-3",
        "primary_cn": "BepiColombo 组合体 (MTM+MPO+Mio)",
        "primary_en": "BepiColombo Stack (MTM+MPO+Mio)",
        "orbit_type_cn": "7D T6 电推 + 9 次借力 (1E+2V+6M) + 水星多级入轨",
        "orbit_type_en": "7D QinetiQ T6 SEP + 9-GA + Mercury Capture",
        "tour_label": "9 次借力 + 2026 年水星捕获入轨",
        "description_cn": (
            "欧空局与日本 JAXA 联合研制的双轨道器水星旗舰任务，由 MTM 电推转移舱、MPO 行星轨道器"
            "与 Mio（MMO）磁层轨道器组成。2018 年 10 月 20 日发射后利用双 QinetiQ T6 离子电推"
            "（290 mN，Isp 4,300 s）配合 1 地、2 金、6 水共 9 次行星引力借力减速，于 2026 年 9 月分离 MTM，"
            "2026 年 11 月实施水星捕获入轨（MOI-1..6）并于 12 月完成 Mio 分离。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4100.0, "dry_mass_kg": 1485.0, "area_m2": 28.0, "cr": 1.35, "cd": 2.2,
            "engine_name": "2× QinetiQ T6 离子电推 (290 mN, Isp 4300 s) + MPO 400 N", "main_thrust_n": 0.290, "isp_s": 4300.0,
        },
        "references": [
            {"title": "ESA SPICE Service — BepiColombo Operational SPK (SKD v434)", "url": "https://spiftp.esac.esa.int/data/SPICE/BEPICOLOMBO/"},
            {"title": "Benkhoff et al. (2021), BepiColombo Mission Overview, Space Sci. Rev. 217:90", "url": "https://doi.org/10.1007/s11214-021-00861-4"},
        ],
    },
    "MAGELLAN": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "麦哲伦号",
        "name_en": "Magellan",
        "country": "美国",
        "agency": "NASA",
        "agency_full": "NASA / JPL / Martin Marietta",
        "cospar_id": "1989-033B",
        "year": 1989,
        "launch_vehicle": "亚特兰蒂斯号航天飞机 (STS-30 / IUS)",
        "launch_site": "肯尼迪航天中心 LC-39B",
        "primary_cn": "麦哲伦号金星雷达测绘轨器",
        "primary_en": "Magellan Venus Orbiter",
        "orbit_type_cn": "1.5 圈 Type IV 转移 + Star 48B VOI + 零推进剂大气制动",
        "orbit_type_en": "1.5-Rev Type IV + Star 48B VOI + Venus Aerobraking",
        "tour_label": "197×553 km 重力测绘极轨 (94.7 min)",
        "description_cn": (
            "人类首个成功实施行星际大气制动圆轨的探测器。1989 年 5 月 4 日由亚特兰蒂斯号航天飞机释放，"
            "经 1.5 圈 Type IV 转移后于 1990 年 8 月 10 日由 Star 48B 固体发动机实施 83 s 制动入轨"
            "（292×8,469 km 雷达测绘极轨，i=85.5°）；1993 年 5–8 月经历 730 圈零推进剂金星大气制动"
            "（等效节省 1,220 m/s Δv），圆化进入 197×553 km（94.7 min）重力测绘轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 3445.0, "dry_mass_kg": 1035.0, "area_m2": 15.0, "cr": 1.35, "cd": 2.2,
            "engine_name": "Thiokol Star 48B 固体发动机 (68.6 kN, Isp 292 s)", "main_thrust_n": 68600.0, "isp_s": 292.0,
        },
        "references": [
            {"title": "Lyons, D. T. et al. (1995), Aerobraking Magellan, Planet. Space Sci. 43:1-13", "url": "https://doi.org/10.1016/0032-0633(94)00210-I"},
            {"title": "NASA PDS Geosciences Node — Magellan Mission Archive", "url": "https://pds-geosciences.wustl.edu/missions/magellan/"},
        ],
    },
    "VENUS_EXPRESS": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星快车",
        "name_en": "Venus Express",
        "country": "欧洲",
        "agency": "ESA",
        "agency_full": "ESA / Astrium",
        "cospar_id": "2005-045A",
        "year": 2005,
        "launch_vehicle": "联盟-弗雷加特 (Soyuz-FG / Fregat)",
        "launch_site": "拜科努尔航天发射场",
        "primary_cn": "金星快车极轨探测器",
        "primary_en": "Venus Express Orbiter",
        "orbit_type_cn": "直接地金转移 + S400 捕获 + 24h 极轨科学轨",
        "orbit_type_en": "Direct Transfer + S400 VOI + 24-h Polar Science Orbit",
        "tour_label": "277×66,547 km 极轨 (24.01 h, 90.1°)",
        "description_cn": (
            "欧空局首个金星探测任务，沿用火星快车成熟平台。2005 年 11 月 9 日发射，"
            "2006 年 4 月 11 日由 400 N S400 主发实施近 50 分钟金星制动（VOI, 1,255 m/s）进入 9.1 天捕获轨，"
            "经 ALM-1..5 与 PCM-1 降轨进入 24 h 极轨科学工作轨（~250×66,550 km）。"
            "在轨工作超过 8.5 年，2014 年实施低至 129.2 km 的大气制动试验并于 2015 年初再入金星大气。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1270.0, "dry_mass_kg": 666.0, "area_m2": 10.5, "cr": 1.35, "cd": 2.2,
            "engine_name": "ArianeGroup S400 400 N 双组元主发 (Isp 319 s)", "main_thrust_n": 400.0, "isp_s": 319.0,
        },
        "references": [
            {"title": "ESA SPICE Service — Venus Express Reconstructed SPK", "url": "https://spiftp.esac.esa.int/data/SPICE/VENUS-EXPRESS/"},
            {"title": "Svedhem, H. et al. (2007), Venus Express—The First European Mission to Venus", "url": "https://doi.org/10.1016/j.pss.2007.01.013"},
        ],
    },
    "AKATSUKI": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "破晓号 (Akatsuki)",
        "name_en": "Akatsuki (PLANET-C)",
        "country": "日本",
        "agency": "JAXA",
        "agency_full": "JAXA / ISAS",
        "cospar_id": "2010-020D",
        "year": 2010,
        "launch_vehicle": "H-IIA F17",
        "launch_site": "种子岛宇宙中心 LP-1",
        "primary_cn": "破晓号金星气候轨道器",
        "primary_en": "Akatsuki (VCO) Orbiter",
        "orbit_type_cn": "VOI-1 故障逃逸 + 5 年日心救援 + 4×23N VOI-R1 入轨",
        "orbit_type_en": "VOI-1 Anomaly + 5-Yr Rescue + 92 N RCS VOI-R1",
        "tour_label": "413×439,993 km 逆行赤道轨 (修轨后 10.5 d)",
        "description_cn": (
            "深空轨控救援史上的传奇任务。2010 年 12 月首次入轨（VOI-1）时 500 N OME 主发因陶瓷喷管故障"
            "于 153 s 提前关机，探测器擦金星 569 km 飞越进入 202.3 d 日心救援轨；"
            "2011 年 10 月排放 65 kg 不可用氧化剂并以 4×23 N 姿控发动机实施 259 m/s 近日点调相及 2015 年 7 月 DV4（88.7 m/s），"
            "整整 5 年后于 2015-12-07 以 92 N RCS 完成 195.6 m/s VOI-R1 逆行捕获，稳定观测金星至 2024 年 4 月失联。"
        ),
        "spacecraft": {
            "initial_mass_kg": 517.6, "dry_mass_kg": 320.0, "area_m2": 8.0, "cr": 1.35, "cd": 2.2,
            "engine_name": "500 N OME (故障) + 4×23 N 联氨 RCS (92 N, Isp 230 s)", "main_thrust_n": 92.0, "isp_s": 230.0,
        },
        "references": [
            {"title": "JAXA DARTS PDS3 — Akatsuki (vco-v-spice-6-v1.0)", "url": "https://darts.isas.jaxa.jp/planet/project/akatsuki/"},
            {"title": "Nakamura, M. et al. (2016), AKATSUKI Returns to Venus, Earth Planets Space 68:75", "url": "https://doi.org/10.1186/s40623-016-0457-6"},
        ],
    },
    "MARINER_2": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "水手 2 号 (Mariner 2)",
        "name_en": "Mariner 2",
        "country": "美国",
        "agency": "NASA / JPL",
        "agency_full": "NASA Jet Propulsion Laboratory",
        "cospar_id": "1962-041A",
        "year": 1962,
        "launch_vehicle": "Atlas-Agena B",
        "launch_site": "卡纳维拉尔角 LC-12",
        "primary_cn": "水手 2 号金星飞越探测器",
        "primary_en": "Mariner 2 Venus Flyby Probe",
        "orbit_type_cn": "直接地-金转移 + TCM-1 + 34,886 km 金星飞越",
        "orbit_type_en": "Direct Earth–Venus Transfer + 34,886 km Flyby",
        "tour_label": "人类首次成功行星际飞越 (1962-12-14)",
        "description_cn": (
            "人类航天史上首个成功飞越另一颗行星的深空探测器。1962 年 8 月 27 日由宇宙神-阿金纳 B 火箭发射，"
            "9 月 4 日以 225 N 联氨发动机实施中途修正（TCM-1），12 月 14 日在距金星表面约 34,886 km（心距 40,938 km，"
            "与 JPL Horizons -2 实测星历偏差仅 46.6 km）飞越金星，首次微波辐射证实金星表面灼热高温且无显著内禀磁场。"
        ),
        "spacecraft": {
            "initial_mass_kg": 203.6, "dry_mass_kg": 192.0, "area_m2": 4.2, "cr": 1.35, "cd": 2.2,
            "engine_name": "JPL 50-lbf (225 N) 单组元联氨中途修正发动机", "main_thrust_n": 225.0, "isp_s": 235.0,
        },
        "references": [
            {"title": "NASA/JPL Horizons — Mariner 2 Reconstructed Trajectory (-2)", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "NASA SP-59 (1965), Mariner-Venus 1962 Final Project Report", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1962-041A"},
        ],
    },
    "MARINER_5": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "水手 5 号 (Mariner 5)",
        "name_en": "Mariner 5",
        "country": "美国",
        "agency": "NASA / JPL",
        "agency_full": "NASA Jet Propulsion Laboratory",
        "cospar_id": "1967-060A",
        "year": 1967,
        "launch_vehicle": "Atlas-Agena D",
        "launch_site": "卡纳维拉尔角 LC-12",
        "primary_cn": "水手 5 号金星飞越探测器",
        "primary_en": "Mariner 5 Venus Flyby Probe",
        "orbit_type_cn": "直接地-金转移 + 金星近距无线电掩星飞越",
        "orbit_type_en": "Direct Transfer + Close Venus Radio Occultation Flyby",
        "tour_label": "近距夜侧飞越 + S 波段无线电掩星 (1967-10-19)",
        "description_cn": (
            "由水手 4 号火星备份星改装而成。1967 年 6 月 14 日发射，6 月 19 日实施中途修正，"
            "10 月 19 日（苏联金星 4 号进入大气次日）以约 3,228–3,990 km 高度近距飞越金星夜侧，"
            "通过 S 波段无线电掩星首次精确反演金星超折射致密二氧化碳大气与电离层剖面，并借力进入内日心轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 244.9, "dry_mass_kg": 231.0, "area_m2": 4.4, "cr": 1.35, "cd": 2.2,
            "engine_name": "JPL 50-lbf (225 N) 单组元联氨中途修正发动机", "main_thrust_n": 225.0, "isp_s": 235.0,
        },
        "references": [
            {"title": "NASA SP-190 (1969), Mariner-Venus 1967 Final Project Report", "url": "https://science.nasa.gov/mission/mariner-5/"},
            {"title": "Kliore et al. (1967), Mariner V S-Band Radio Occultation, Science 158:1683", "url": "https://doi.org/10.1126/science.158.3809.1683"},
        ],
    },
    "PIONEER_VENUS_1": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "先驱者金星 1 号 (Pioneer Venus 1)",
        "name_en": "Pioneer Venus 1 (Orbiter)",
        "country": "美国",
        "agency": "NASA Ames",
        "agency_full": "NASA Ames Research Center",
        "cospar_id": "1978-051A",
        "year": 1978,
        "launch_vehicle": "Atlas-Centaur SLV-3D",
        "launch_site": "卡纳维拉尔角 LC-36A",
        "primary_cn": "先驱者金星 1 号极轨轨道器",
        "primary_en": "Pioneer Venus Orbiter (Pioneer 12)",
        "orbit_type_cn": "II 类地-金转移 + Star 24 固体 VOI + 24h 极轨雷达轨",
        "orbit_type_en": "Type-II Transfer + Star 24 SRM VOI + 24h Polar Radar Orbit",
        "tour_label": "179×66,899 km 24h 极轨 (服役近 14 年)",
        "description_cn": (
            "美国首颗长期环金星科学轨道器（亦称先驱者 12 号）。1978 年 5 月 20 日发射，"
            "12 月 4 日点燃 Star 24 固体火箭发动机（17.8 kN）制动进入 24 小时大椭圆极轨（i≈104–106°），"
            "随后将近金点精修至约 179 km 开展全球雷达测高与高层电离层探测，连续在轨运行近 14 年直至 1992 年 10 月坠入大气烧毁。"
        ),
        "spacecraft": {
            "initial_mass_kg": 553.0, "dry_mass_kg": 342.0, "area_m2": 4.9, "cr": 1.30, "cd": 2.2,
            "engine_name": "Thiokol Star 24 固体 VOI (17.8 kN) + 2×4.4 N 联氨 RCS", "main_thrust_n": 17800.0, "isp_s": 287.0,
        },
        "references": [
            {"title": "NASA NSSDCA — Pioneer Venus Orbiter (1978-051A)", "url": "https://nssdc.gsfc.nasa.gov/planetary/pioneer_venus.html"},
            {"title": "Colin, L. (1980), The Pioneer Venus Program, JGR 85(A13):7575-7598", "url": "https://doi.org/10.1029/JA085iA13p07575"},
        ],
    },
    "IKAROS": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "伊卡洛斯号 (IKAROS)",
        "name_en": "IKAROS Solar Sail",
        "country": "日本",
        "agency": "JAXA",
        "agency_full": "JAXA / ISAS",
        "cospar_id": "2010-020E",
        "year": 2010,
        "launch_vehicle": "H-IIA F17 (与破晓号同箭)",
        "launch_site": "种子岛宇宙中心 LP-1",
        "primary_cn": "IKAROS 星际太阳帆演示器",
        "primary_en": "IKAROS Interplanetary Solar Sail",
        "orbit_type_cn": "14×14 m 聚酰亚胺太阳帆光子连续推进 + 金星飞越",
        "orbit_type_en": "14×14 m Polyimide Solar Sail Photonic Propulsion + Venus Flyby",
        "tour_label": "人类首个星际太阳帆 (1.14 mN 光压 · 累计 103.9 m/s)",
        "description_cn": (
            "人类首个成功在行星际空间展开并实现光子推进与液晶变反射率姿控的太阳帆探测器。"
            "2010 年 5 月 20 日随破晓号同箭发射，6 月 9 日离心展开 14×14 m（196 m²）超薄聚酰亚胺帆面，"
            "依靠约 1.14 mN 持续太阳光压在半年内累计获得 ~103.9 m/s 无工质 Δv，于 2010 年 12 月 8 日距金星约 80,416 km 成功飞越。"
        ),
        "spacecraft": {
            "initial_mass_kg": 307.0, "dry_mass_kg": 295.0, "area_m2": 196.0, "cr": 1.28, "cd": 2.2,
            "engine_name": "14×14 m 太阳光压帆 (1.14 mN @ 1 AU) + 2 N RCS", "main_thrust_n": 2.0, "isp_s": 210.0,
        },
        "references": [
            {"title": "Tsuda, Y. et al. (2011), Flight status of IKAROS, Acta Astronautica 69:833-840", "url": "https://doi.org/10.1016/j.actaastro.2011.06.005"},
            {"title": "JAXA ISAS IKAROS Operations Report (Venus Flyby 80,800 km)", "url": "https://www.isas.jaxa.jp/home/IKAROS-blog/?itemid=783"},
        ],
    },
    "VENERA_7": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 7 号 (Venera 7)",
        "name_en": "Venera 7",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金设计局 (NPO Lavochkin)",
        "cospar_id": "1970-060A",
        "year": 1970,
        "launch_vehicle": "闪电-M (Molniya-M / Blok L)",
        "launch_site": "拜科努尔发射场 Site 31/6",
        "primary_cn": "金星 7 号 3V 探测器与耐压着陆球",
        "primary_en": "Venera 7 (3V Bus & Titanium Lander)",
        "orbit_type_cn": "地-金直接转移 + 135 km 陡峭再入界面 (首次地外行星软着陆)",
        "orbit_type_en": "Direct Earth–Venus Transfer + 135 km Atmospheric Entry (First Planetary Soft Landing)",
        "tour_label": "人类首次地外行星软着陆 (11.5 km/s 再入 · 23 min 回传)",
        "description_cn": (
            "人类首个在另一颗行星表面实现软着陆并成功回传实测数据的探测器（3V No. 630）。"
            "1970 年 8 月 17 日由闪电-M 火箭发射，经 10 月与 11 月两次 KDU-414 中途修正后，"
            "于 1970 年 12 月 15 日以 11.5 km/s 陡峭再入金星夜面大气，500 kg 钛合金耐压着陆球软着陆于 5°S, 351°E，持续回传 23 分钟表面温度（475 °C）与气压（92 bar）数据。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1180.0, "dry_mass_kg": 1145.0, "area_m2": 6.5, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Siddiqi, A. A. (2018), Beyond Earth, NASA SP-2018-4041 (Venera 7)", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Drew Ex Machina: Venera 7 — The First Landing on Another Planet", "url": "https://www.drewexmachina.com/2020/12/15/venera-7-the-first-landing-on-another-planet/"},
        ],
    },
    "VENERA_9": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 9 号 (Venera 9)",
        "name_en": "Venera 9",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金设计局 (NPO Lavochkin)",
        "cospar_id": "1975-050A",
        "year": 1975,
        "launch_vehicle": "质子-K / Blok D",
        "launch_site": "拜科努尔发射场 Site 81/23",
        "primary_cn": "金星 9 号 4V-1 轨道器（含 1,560 kg 着陆舱分离）",
        "primary_en": "Venera 9 (4V-1 Orbiter + Descent Module Release)",
        "orbit_type_cn": "地-金转移 + 着陆舱分离偏转 + 48.3 h 环金星科学轨道",
        "orbit_type_en": "Earth–Venus Transfer + Lander Sep/Deflection + 48.3 h Venus Science Orbit",
        "tour_label": "首颗金星轨道器 (1,510×112,200 km · 首张表面全景)",
        "description_cn": (
            "人类第一颗环绕金星运行的人造卫星（4V-1 No. 660），并首次传回另一颗行星表面的全景照片。"
            "1975 年 6 月 8 日由质子-K/D 发射，10 月 20 日在抵达金星前两天释放 1,560 kg 球形着陆舱并执行轨道器偏转机动，"
            "10 月 22 日 KTDU-425A 点火入轨（1,501×112,197 km，周期 48.31 h，倾角 33.9°），为表面工作 53 分钟的着陆器提供实时中继。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4936.0, "dry_mass_kg": 2231.0, "area_m2": 14.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "RussianSpaceWeb: Venera-9 and Venera-10 (4V-1 No. 660) Mission & Maneuver Log", "url": "https://www.russianspaceweb.com/venera75.html"},
            {"title": "Drew Ex Machina: Venera 9 and 10 to Venus (1975)", "url": "https://www.drewexmachina.com/2015/10/22/venera-9-and-10-to-venus/"},
        ],
    },
    "VENERA_15": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 15 号 (Venera 15)",
        "name_en": "Venera 15",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金设计局 (NPO Lavochkin)",
        "cospar_id": "1983-053A",
        "year": 1983,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 200/39",
        "primary_cn": "金星 15 号 4V-2 合成孔径雷达极轨测绘器",
        "primary_en": "Venera 15 (4V-2 Polyus-V SAR Polar Orbiter)",
        "orbit_type_cn": "地-金转移 + KTDU-425A 极轨捕获 (24 h 92.5° SAR 测绘轨)",
        "orbit_type_en": "Earth–Venus Transfer + KTDU-425A Polar Capture (24 h 92.5° SAR Orbit)",
        "tour_label": "首颗金星 SAR 雷达测绘器 (24 h 极轨 · 1–2 km 分辨率)",
        "description_cn": (
            "人类首颗专门用于穿透金星浓密云层开展合成孔径雷达（Polyus-V SAR）地形测绘的极轨探测器（4V-2 No. 860）。"
            "1983 年 6 月 2 日由质子-K/D-1 发射，取消着陆舱改配加长储箱（2,443 kg 推进剂）与 6 m×1.4 m 抛物面雷达天线，"
            "10 月 10 日进入 24 小时近极轨（1,028×66,028 km，倾角 92.5°），在 8 个月内以 1–2 km 分辨率完成金星北纬 30° 以北地形测绘。"
        ),
        "spacecraft": {
            "initial_mass_kg": 5250.0, "dry_mass_kg": 2807.0, "area_m2": 16.5, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "NASA PDS/PPI Archive: Venera 15 & 16 Mission Profile", "url": "https://search-pdsppi.igpp.ucla.edu/mission/VENERA_15_AND_16"},
            {"title": "NSSDCA Dataset PSPG-00456: Venera 15/16 Radar Image Mosaics", "url": "https://nssdc.gsfc.nasa.gov/nmc/dataset/display.action?id=PSPG-00456"},
        ],
    },
    "VEGA_1": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "维加 1 号 (Vega 1)",
        "name_en": "Vega 1",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin / IKI",
        "agency_full": "苏联拉沃契金设计局 / IKI (多国合作)",
        "cospar_id": "1984-125A",
        "year": 1984,
        "launch_vehicle": "质子-K / Blok D",
        "launch_site": "拜科努尔发射场 Site 200/39",
        "primary_cn": "维加 1 号 5VK 彗星飞越母船（含金星着陆/气球释放）",
        "primary_en": "Vega 1 (5VK Venus Carrier & 1P/Halley Flyby Probe)",
        "orbit_type_cn": "金星着陆与热气球释放 + 44,080 km 金星引力借力 → 1P/哈雷彗星飞越",
        "orbit_type_en": "Venus Lander/Balloon Release + Venus GA (44,080 km) → 1P/Halley Flyby (8,219 km)",
        "tour_label": "金星气球+着陆 + 引力借力 79.2 km/s 飞越哈雷彗星",
        "description_cn": (
            "苏联极具传奇色彩的“金星-哈雷”双目标深空旗舰任务（5VK No. 901）。1984 年 12 月 15 日发射，"
            "1985 年 6 月 9 日释放 1,500 kg 金星着陆/气球组合体（21 kg 氦气球在 54 km 云层漂浮 48 小时）并偏转飞越金星（最近距 ~44,080 km），"
            "借力转入赴哈雷彗星轨道，于 1986 年 3 月 6 日以 79.23 km/s 相对速度在 8,219 km（历史 8,889 km）近距飞越 1P/哈雷彗星，首次拍到彗核真容。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4840.0, "dry_mass_kg": 2415.0, "area_m2": 18.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "JPL TDA Progress Report 42-93: VEGA Venus Flyby & Pathfinder Navigation", "url": "https://tmo.jpl.nasa.gov/progress_report/42-93/93Y.PDF"},
            {"title": "NASA NTRS 19870005923: VEGA Pathfinder Navigation for 1P/Halley Encounter", "url": "https://ntrs.nasa.gov/api/citations/19870005923/downloads/19870005923.pdf?attachment=true"},
        ],
    },
    "PIONEER_VENUS_2": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "先驱者金星 2 号 (Pioneer Venus 2)",
        "name_en": "Pioneer Venus 2 (Multiprobe)",
        "country": "美国",
        "agency": "NASA / Ames",
        "agency_full": "美国国家航空航天局艾姆斯研究中心 (NASA Ames)",
        "cospar_id": "1978-078A",
        "year": 1978,
        "launch_vehicle": "宇宙神-半人马座 SLV-3D",
        "launch_site": "卡纳维拉尔角 LC-36A",
        "primary_cn": "先驱者金星 2 号多探头运载母船 (1 大 3 小 4 路大气探头)",
        "primary_en": "Pioneer Venus 2 Multiprobe Bus (1 Large + 3 Small Probes)",
        "orbit_type_cn": "金星多点大气进入 (4 探头分时释放 + 母船无防热盾再入)",
        "orbit_type_en": "Multi-Point Venus Atmospheric Entry (4 Probes + Bus Entry)",
        "tour_label": "4 路探头多点齐射 + 母船减速 11.58 km/s 再入金星大气",
        "description_cn": (
            "美国 NASA 艾姆斯研究中心研制的金星多探头大气探测任务（Pioneer 13 / COSPAR 1978-078A）。1978 年 8 月 8 日发射，"
            "11 月 16 日与 20 日先后释放 1 颗 315 kg 大型探头与 3 颗各 90 kg 小型探头，母船随后执行减速制动机动拉大进入时差，"
            "于 1978 年 12 月 9 日五箭齐发进入金星昼夜半球不同纬度大气（母船 135 km 界面速度 11.58 km/s，倾角 -35.6°），"
            "完整测绘了金星云层与大气热力学剖面。"
        ),
        "spacecraft": {
            "initial_mass_kg": 904.0, "dry_mass_kg": 290.0, "area_m2": 5.0, "cr": 1.25, "cd": 2.2,
            "engine_name": "7×4.4 N Hydrazine Thruster Cluster (30.8 N, Isp 220 s)", "main_thrust_n": 30.8, "isp_s": 220.0,
        },
        "references": [
            {"title": "NASA SP-461: Pioneer Venus (Fimmel, Colin & Burgess, 1983)", "url": "https://ntrs.nasa.gov/citations/19830016169"},
            {"title": "NSSDCA Master Catalog: Pioneer Venus Multiprobe Bus (1978-078A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1978-078A"},
        ],
    },
    "SHIN_EN": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "深渊号 (SHIN'EN / UNITEC-1)",
        "name_en": "SHIN'EN (UNITEC-1)",
        "country": "日本",
        "agency": "UNISEC / Kagoshima Univ.",
        "agency_full": "日本大学空间工程联合体 (UNISEC)",
        "cospar_id": "2010-020F",
        "year": 2010,
        "launch_vehicle": "H-IIA F17 (同箭搭载)",
        "launch_site": "种子岛宇宙中心 LA-Y1",
        "primary_cn": "深渊号 20 kg 高校深空技术试验微卫星（无动力纯弹道）",
        "primary_en": "SHIN'EN / UNITEC-1 20 kg University Deep-Space Probe",
        "orbit_type_cn": "无动力纯弹道赴金星日心转移 (0.72 × 1.08 AU)",
        "orbit_type_en": "Unpowered Ballistic Heliocentric Venus Transfer (0.72 × 1.08 AU)",
        "tour_label": "人类首颗高校深空微小卫星 · 20 kg 无动力弹道赴金星",
        "description_cn": (
            "日本大学空间工程联合体（UNISEC）20 余所高校联合研制的人类首颗高校深空探测器（UNITEC-1 / COSPAR 2010-020F），"
            "整星质量仅 20 kg、无推进系统。2010 年 5 月 20 日随晓号与伊卡洛斯号同箭由 H-IIA F17 发射进入赴金星日心转移轨道，"
            "在距地约 320,000 km 处（5 月 21 日）完成最后一次有效信标通信后失联，沿 0.721 × 1.083 AU 纯弹道轨道于 2010 年 12 月飞越金星附近。"
        ),
        "spacecraft": {
            "initial_mass_kg": 20.0, "dry_mass_kg": 20.0, "area_m2": 0.60, "cr": 1.30, "cd": 2.2,
            "engine_name": "None (Passive Ballistic, 0 N)", "main_thrust_n": 0.0, "isp_s": 1.0,
        },
        "references": [
            {"title": "UNISEC / IAA: UNITEC-1 (SHIN'EN) Deep Space Competition Flight Results", "url": "https://www.unisec.jp/unitec-1/en/"},
            {"title": "NSSDCA Master Catalog: UNITEC-1 / Shin'en (2010-020F)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=2010-020F"},
        ],
    },
    "VENERA_13": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 13 号 (Venera 13)",
        "name_en": "Venera 13",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1981-106A",
        "year": 1981,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 200/39",
        "primary_cn": "金星 13 号 4V-1M 飞越中继母船（含首张彩色全景着陆器）",
        "primary_en": "Venera 13 (4V-1M Flyby Relay Bus & Color Panorama Lander)",
        "orbit_type_cn": "着陆器分离偏转 + 36,574 km 金星中继飞越 → 日心巡航",
        "orbit_type_en": "Lander Separation + 36,574 km Venus Relay Flyby → Heliocentric",
        "tour_label": "36,574 km 金星中继飞越 · 回传 127 分钟首张金星彩色全景",
        "description_cn": (
            "苏联第四代 4V-1M 金星飞越中继与着陆探测任务（No. 760 / COSPAR 1981-106A）。1981 年 10 月 30 日发射，"
            "经两次 KTDU-425A 中途修正后，于 1982 年 2 月 27 日释放 1,600 kg 着陆舱并执行偏转机动，3 月 1 日以 36,574 km（历史 ~36,000 km）"
            "飞越金星充当高速数据中继；着陆器在菲比高原东侧（7.5°S, 303°E）顶住 457 °C / 89 bar 极端环境工作 127 分钟，"
            "拍下人类首张金星表面彩色全景图并首次钻取分析金星岩石样本。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4397.8, "dry_mass_kg": 1643.72, "area_m2": 14.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "NSSDCA Master Catalog: Venera 13 Flyby Bus (1981-106A) & Descent Craft", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1981-106A"},
            {"title": "Surkov et al., 1984: New Data on the Composition of Venusian Rocks (Venera 13/14)", "url": "https://doi.org/10.1029/JB089iS02p0B393"},
        ],
    },
    "VEGA_2": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "维加 2 号 (Vega 2)",
        "name_en": "Vega 2",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin / IKI",
        "agency_full": "苏联拉沃契金设计局 / IKI (多国合作)",
        "cospar_id": "1984-128A",
        "year": 1984,
        "launch_vehicle": "质子-K / Blok D",
        "launch_site": "拜科努尔发射场 Site 200/39",
        "primary_cn": "维加 2 号 5VK 彗星飞越母船（含金星着陆/气球释放）",
        "primary_en": "Vega 2 (5VK Venus Carrier & 1P/Halley Flyby Probe)",
        "orbit_type_cn": "金星着陆与热气球释放 + 29,550 km 金星引力借力 → 1P/哈雷飞越",
        "orbit_type_en": "Venus Lander/Balloon Release + Venus GA (29,550 km) → 1P/Halley Flyby (8,801 km)",
        "tour_label": "金星气球+着陆 + 引力借力 76.8 km/s 飞越哈雷彗星",
        "description_cn": (
            "苏联“金星-哈雷”双目标姊妹旗舰任务（5VK No. 902 / COSPAR 1984-128A）。1984 年 12 月 21 日发射，"
            "1985 年 6 月 13 日释放 1,500 kg 金星着陆/热气球组合体后偏转飞越金星（最近距 29,550 km，历史 30,500 km），"
            "借力奔赴 1P/哈雷彗星；于 1986 年 3 月 9 日以 76.785 km/s（历史 76.8 km/s）在 8,801 km（历史 8,030 km）近距掠过彗核，"
            "获取高清晰度彗核光学图像与尘埃质谱，并为欧洲乔托号提供关键“探路者”光学导航基准。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4840.0, "dry_mass_kg": 2415.0, "area_m2": 18.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "JPL TDA Progress Report 42-93: VEGA Venus Flyby & Pathfinder Navigation", "url": "https://tmo.jpl.nasa.gov/progress_report/42-93/93Y.PDF"},
            {"title": "NASA NTRS 19870005923: VEGA Pathfinder Navigation for 1P/Halley Encounter", "url": "https://ntrs.nasa.gov/api/citations/19870005923/downloads/19870005923.pdf?attachment=true"},
        ],
    },
    "VENERA_10": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 10 号 (Venera 10)",
        "name_en": "Venera 10",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1975-054A",
        "year": 1975,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 81/24",
        "primary_cn": "金星 10 号 4V-1 轨道器（含全景着陆舱分离）",
        "primary_en": "Venera 10 (4V-1 Venus Orbiter & Surface Panorama Lander)",
        "orbit_type_cn": "着陆舱分离偏转 + VOI 捕获 → 1,555×113,002 km 环金星 48.8 h 轨道",
        "orbit_type_en": "Lander Separation + VOI Capture → 1,555×113,002 km (48.8 h) Venus Orbit",
        "tour_label": "第二颗金星轨道器 (48.8 h) · 65 分钟表面岩石全景回传",
        "description_cn": (
            "苏联 4V-1 系列第二颗金星轨道器与全景着陆姊妹任务（No. 661 / COSPAR 1975-054A）。1975 年 6 月 14 日发射，"
            "经两次 KTDU-425A 中途修正后于 10 月 23 日释放 1,560 kg 着陆舱，轨道器随即执行偏转与 10 月 25 日 VOI 制动，"
            "进入 1,555×113,002 km、倾角 29.4°、周期 48.8 h 的环金星轨道（历史 1,620×113,000 km / 49.4 h / 29.5°）；"
            "着陆器在 15.42°N, 291.51°E 成功软着陆并回传 65 分钟玄武岩平原全景与实测气象数据。"
        ),
        "spacecraft": {
            "initial_mass_kg": 5033.0, "dry_mass_kg": 2230.0, "area_m2": 14.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 10", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "NSSDCA Master Catalog: Venera 10 Orbiter (1975-054A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1975-054A"},
        ],
    },
    "VENERA_11": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 11 号 (Venera 11)",
        "name_en": "Venera 11",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1978-084A",
        "year": 1978,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 81/23",
        "primary_cn": "金星 11 号 4V-1 飞越中继母船（含着陆器与 Signe-2MZ1 伽马暴仪）",
        "primary_en": "Venera 11 (4V-1 Flyby Relay Bus, Lander & Signe-2MZ1)",
        "orbit_type_cn": "着陆器分离偏转 + 35,506 km 金星中继飞越 + 350 m/s 日心变轨",
        "orbit_type_en": "Lander Separation + 35,506 km Venus Relay Flyby + 350 m/s Heliocentric Burn",
        "tour_label": "35,506 km 金星中继飞越 · 首次探测金星雷电声学信号",
        "description_cn": (
            "苏联 4V-1 飞越中继架构首发任务（No. 360 / COSPAR 1978-084A）。1978 年 9 月 9 日发射，"
            "12 月 23 日释放 1,645 kg 着陆舱后偏转机动，12 月 25 日以 35,506 km（历史 ~35,000 km）飞越金星中继数据；"
            "着陆器在 14°S, 299°E 工作 95 分钟，首次测得金星大气高频闪电与雷声信号；母船于 1979 年 2 月 7 日执行约 350 m/s 日心变轨，"
            "开展苏法合作 Signe-2MZ1 深空伽马射线暴三角定位观测直至 1980 年 2 月。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4447.3, "dry_mass_kg": 1600.0, "area_m2": 14.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 11", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "NSSDCA Master Catalog: Venera 11 (1978-084A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1978-084A"},
        ],
    },
    "VENERA_12": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 12 号 (Venera 12)",
        "name_en": "Venera 12",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1978-086A",
        "year": 1978,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 81/24",
        "primary_cn": "金星 12 号 4V-1 飞越中继母船（110 分钟表面续航着陆器）",
        "primary_en": "Venera 12 (4V-1 Flyby Relay Bus & 110-min Surface Lander)",
        "orbit_type_cn": "着陆器分离偏转 + 35,609 km 金星中继飞越 + 350 m/s 日心变轨",
        "orbit_type_en": "Lander Separation + 35,609 km Venus Relay Flyby + 350 m/s Heliocentric Burn",
        "tour_label": "35,609 km 金星飞越 · 着陆器 110 分钟续航与大气质谱分析",
        "description_cn": (
            "金星 11 号姊妹探测器（4V-1 No. 361 / COSPAR 1978-086A），1978 年 9 月 14 日发射却以更快转移轨道提前四天抵达金星。"
            "12 月 19 日释放 1,645 kg 着陆舱，12 月 21 日母船以 35,609 km（历史 ~35,000 km）中继飞越；"
            "着陆器在 7°S, 294°E 创下当时 110 分钟表面工作纪录并记录超过千次金星放电脉冲；母船于 1979 年 2 月 5 日变轨 350 m/s "
            "继续执行日心伽马暴联测与太阳风探测直至 1980 年 4 月。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4457.9, "dry_mass_kg": 1600.0, "area_m2": 14.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 12", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "NSSDCA Master Catalog: Venera 12 (1978-086A)", "url": "https://nssdc.gsfc.nasa.gov/nmc/spacecraft/display.action?id=1978-086A"},
        ],
    },
    "VENERA_14": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 14 号 (Venera 14)",
        "name_en": "Venera 14",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1981-110A",
        "year": 1981,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 200/39",
        "primary_cn": "金星 14 号 4V-1M 飞越中继母船（含彩色玄武岩钻探着陆器）",
        "primary_en": "Venera 14 (4V-1M Flyby Relay Bus & Basalt Drill Lander)",
        "orbit_type_cn": "着陆器分离偏转 + 36,577 km 金星中继飞越 → 日心巡航",
        "orbit_type_en": "Lander Separation + 36,577 km Venus Relay Flyby → Heliocentric",
        "tour_label": "36,577 km 金星飞越 · 57 分钟拉斑玄武岩钻探与彩色全景",
        "description_cn": (
            "金星 13 号 4V-1M 姊妹任务（No. 761 / COSPAR 1981-110A）。1981 年 11 月 4 日发射，经两次 KTDU-425A 中途修正后于 "
            "1982 年 3 月 3 日释放 1,643.7 kg 着陆舱并偏转进入 36,577 km（历史 ~36,000 km）金星中继飞越；"
            "着陆器于 3 月 5 日在 13.055°S, 310.19°E 软着陆，在 465 °C / 94 bar 极端环境中工作 57 分钟，"
            "回传高清晰度彩色表面全景并完成与地球洋中脊拉斑玄武岩高度相似的岩石 X 射线荧光光谱分析。"
        ),
        "spacecraft": {
            "initial_mass_kg": 4394.5, "dry_mass_kg": 1632.71, "area_m2": 14.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "NASA HEASARC: Venera 13 & 14 Mission Summary (1981-110A)", "url": "https://heasarc.gsfc.nasa.gov/docs/heasarc/missions/venera1314.html"},
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 14", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    "VENERA_16": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 16 号 (Venera 16)",
        "name_en": "Venera 16",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1983-054A",
        "year": 1983,
        "launch_vehicle": "质子-K / Blok D-1",
        "launch_site": "拜科努尔发射场 Site 200/40",
        "primary_cn": "金星 16 号 4V-2 Polyus-V 合成孔径雷达极轨测绘器",
        "primary_en": "Venera 16 (4V-2 Polyus-V SAR Polar Mapping Orbiter)",
        "orbit_type_cn": "双次中途修正 + VOI 捕获 → 1,028×66,028 km 24 h 近极轨 SAR 测绘轨",
        "orbit_type_en": "2×TCM + VOI Capture → 1,028×66,028 km (24 h, 91.9°) Polar SAR Orbit",
        "tour_label": "1,028×66,028 km 极轨双星协同 SAR 测绘（与金星 15 号经度错位 4°）",
        "description_cn": (
            "苏联 4V-2 合成孔径雷达双星极轨测绘计划的姊妹星（No. 861 / COSPAR 1983-054A）。1983 年 6 月 7 日发射，"
            "以加长推进剂贮箱与 6×1.4 m Polyus-V 合成孔径雷达取代着陆舱，10 月 14 日经 KTDU-425A 制动精确进入 "
            "1,028×66,028 km、周期 24.1 h、倾角 91.9° 的近极轨（与历史 PDS 基准误差 <0.5 km），"
            "与金星 15 号保持约 4° 轨道面经度错位协同完成北纬 30° 以北 1–2 km 分辨率全球首幅高精金星雷达地形图。"
        ),
        "spacecraft": {
            "initial_mass_kg": 5300.0, "dry_mass_kg": 2807.0, "area_m2": 16.5, "cr": 1.30, "cd": 2.2,
            "engine_name": "KTDU-425A (18.89 kN, Isp 315 s)", "main_thrust_n": 18890.0, "isp_s": 315.0,
        },
        "references": [
            {"title": "NASA PDS/PPI Archive: Venera 15 & 16 Polar SAR Mission Profile", "url": "https://pds-ppi.igpp.ucla.edu/"},
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 16", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
        ],
    },
    "VENERA_4": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 4 号 (Venera 4)",
        "name_en": "Venera 4",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1967-058A",
        "year": 1967,
        "launch_vehicle": "闪电-M (8K78M) / Blok L",
        "launch_site": "拜科努尔发射场 Site 1/5",
        "primary_cn": "金星 4 号 1V 大气原位探测器",
        "primary_en": "Venera 4 (1V No. 310 Atmospheric Entry Probe)",
        "orbit_type_cn": "日心转移 + KDU-414 中途修正 → 金星夜面直接再入（10.7 km/s）",
        "orbit_type_en": "Heliocentric Transfer + KDU-414 TCM → Direct Nightside Entry (10.7 km/s)",
        "tour_label": "1967-10-18 金星夜面再入，回传 93 min 人类首次地外行星大气原位数据",
        "description_cn": (
            "人类历史上首个成功进入另一颗行星大气层并回传原位探测数据的探测器（1V No. 310 / COSPAR 1967-058A）。"
            "1967 年 6 月 12 日发射，7 月 29 日执行单次 KDU-414 中途修正，10 月 18 日在距金星 44,800 km 处释放 "
            "383 kg 球形降落舱，以 10.7 km/s 速度直接再入金星夜面（19°N, 38°E），持续回传 93 分钟温度与气压数据直至约 26 km 高度。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1106.0, "dry_mass_kg": 1051.0, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 4", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Drew Ex Machina: Venera 4 (2017)", "url": "https://www.drewexmachina.com/2017/10/21/venera-4-probing-the-atmosphere-of-venus/"},
        ],
    },
    "VENERA_5": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 5 号 (Venera 5)",
        "name_en": "Venera 5",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1969-001A",
        "year": 1969,
        "launch_vehicle": "闪电-M (8K78M) / Blok L",
        "launch_site": "拜科努尔发射场 Site 1/5",
        "primary_cn": "金星 5 号 2V 强化耐压大气探测器",
        "primary_en": "Venera 5 (2V No. 330 Reinforced Atmospheric Probe)",
        "orbit_type_cn": "日心转移 + KDU-414 中途修正 → 金星夜面直接再入（11.2 km/s）",
        "orbit_type_en": "Heliocentric Transfer + KDU-414 TCM → Direct Nightside Entry (11.2 km/s)",
        "tour_label": "1969-05-16 强化 405 kg 降落舱再入金星夜面，53 min 下探至 ~18 km",
        "description_cn": (
            "苏联 2V 强化型金星大气探测双星首星（No. 330 / COSPAR 1969-001A）。1969 年 1 月 5 日发射，"
            "3 月中旬执行单次 KDU-414 中途修正，5 月 16 日释放 405 kg 强化耐压舱并以 11.19 km/s 进入金星夜面（3°S, 18°E），"
            "利用缩小至 2.8 m 的主伞快速下坠，持续回传 53 分钟数据至约 18 km 高度（320–327 °C, 26–27 bar）。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1130.0, "dry_mass_kg": 1095.0, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Siddiqi (2018) Beyond Earth, NASA SP-2018-4041: Venera 5", "url": "https://www.nasa.gov/wp-content/uploads/2018/09/beyond-earth-tagged.pdf"},
            {"title": "Drew Ex Machina: Venera 5 & 6 (2019)", "url": "https://www.drewexmachina.com/2019/05/16/venera-5-6-diving-towards-the-surface-of-venus/"},
        ],
    },
    "VENERA_6": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 6 号 (Venera 6)",
        "name_en": "Venera 6",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1969-002A",
        "year": 1969,
        "launch_vehicle": "闪电-M (8K78M) / Blok L",
        "launch_site": "拜科努尔发射场 Site 1/5",
        "primary_cn": "金星 6 号 2V 双星协同大气探测器",
        "primary_en": "Venera 6 (2V No. 331 Paired Atmospheric Probe)",
        "orbit_type_cn": "日心转移 + KDU-414 中途修正 → 金星夜面直接再入（11.2 km/s）",
        "orbit_type_en": "Heliocentric Transfer + KDU-414 TCM → Direct Nightside Entry (11.2 km/s)",
        "tour_label": "1969-05-17 与金星 5 号相距 ~300 km 协同再入金星夜面（51 min）",
        "description_cn": (
            "苏联 2V 强化型金星大气探测双星姊妹星（No. 331 / COSPAR 1969-002A）。紧随金星 5 号于 1969 年 1 月 10 日发射，"
            "3 月 16 日执行 KDU-414 中途修正（37.4 m/s），5 月 17 日在距金星 25,000 km 处释放 405 kg 降落舱，"
            "在距金星 5 号着陆走廊约 300 km 的东南侧（5°S, 23°E）再入并回传约 51 分钟大气剖面数据至 27 bar / 320 °C。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1130.0, "dry_mass_kg": 1095.0, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Space-40 Database: 1969-002A Venera 6", "url": "https://www.lib.cas.cz/space.40/1969/002A.HTM"},
            {"title": "Drew Ex Machina: Venera 5 & 6 (2019)", "url": "https://www.drewexmachina.com/2019/05/16/venera-5-6-diving-towards-the-surface-of-venus/"},
        ],
    },
    "VENERA_8": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 8 号 (Venera 8)",
        "name_en": "Venera 8",
        "country": "苏联",
        "agency": "USSR / NPO Lavochkin",
        "agency_full": "苏联拉沃契金科研生产联合体 (NPO Lavochkin)",
        "cospar_id": "1972-021A",
        "year": 1972,
        "launch_vehicle": "闪电-M (8K78M) / Blok L",
        "launch_site": "拜科努尔发射场 Site 31/6",
        "primary_cn": "金星 8 号 3V 昼面软着陆器",
        "primary_en": "Venera 8 (3V No. 670 Dayside Surface Lander)",
        "orbit_type_cn": "日心转移 + KDU-414 中途修正 → 金星昼面直接再入软着陆（11.6 km/s）",
        "orbit_type_en": "Heliocentric Transfer + KDU-414 TCM → Direct Dayside Entry & Landing (11.6 km/s)",
        "tour_label": "1972-07-22 人类首次金星昼面软着陆，表面工作 50 min 11 s",
        "description_cn": (
            "人类首次成功在金星昼面（晨昏线附近瓦西里萨高地 10.70°S, 335.25°E）实施软着陆并完整测定地表光照与岩性的探测器"
            "（3V No. 670 / COSPAR 1972-021A）。1972 年 3 月 27 日发射，4 月 6 日完成中途修正，7 月 22 日以 11.6 km/s 再入，"
            "预冷至 -15 °C 的 495 kg 着陆舱在 470 °C、93 bar 酷热高压地表工作 50 分 11 秒。"
        ),
        "spacecraft": {
            "initial_mass_kg": 1184.0, "dry_mass_kg": 1149.0, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Space-40 Database: 1972-021A Venera 8", "url": "https://www.lib.cas.cz/space.40/1972/021A.HTM"},
            {"title": "Drew Ex Machina: Venera 8 (2022)", "url": "https://www.drewexmachina.com/2022/07/22/venera-8-the-first-characterization-of-the-surface-of-venus/"},
        ],
    },
    "VENERA_1": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 1 号 (Venera 1)",
        "name_en": "Venera 1",
        "country": "苏联",
        "agency": "USSR / OKB-1",
        "agency_full": "苏联第一设计局 (OKB-1)",
        "cospar_id": "1961-003A",
        "year": 1961,
        "launch_vehicle": "闪电号 (Molniya 8K78)",
        "launch_site": "拜科努尔发射场 Site 1/5",
        "primary_cn": "金星 1 号 1VA 无动力飞越探测器",
        "primary_en": "Venera 1 (1VA No. 2 Passive Flyby Probe)",
        "orbit_type_cn": "无中途修正日心弹道转移 → ~100,000 km 静默金星飞越 → 日心轨道",
        "orbit_type_en": "Unpowered Heliocentric Transfer → ~100,000 km Silent Venus Flyby → Heliocentric",
        "tour_label": "1961-05-19 人类首个行星际飞越探测器（~100,000 km 静默飞越）",
        "description_cn": (
            "人类发射的首个飞往另一颗行星的探测器（1VA No. 2 / COSPAR 1961-003A）。1961 年 2 月 12 日发射，"
            "2 月 19 日在距地 190 万公里处最后一次通信后失联（KDU-414 发动机未点火）。"
            "5 月 19 日以约 100,000 km 距离静默飞越金星并进入 0.718 × 1.019 AU 日心轨道。"
        ),
        "spacecraft": {
            "initial_mass_kg": 643.5, "dry_mass_kg": 643.4, "area_m2": 4.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (unfired, passive flyby)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Space-40 Database: 1961-003A Venera 1", "url": "https://www.lib.cas.cz/space.40/1961/003A.HTM"},
            {"title": "Drew Ex Machina: Venera 1 (2016)", "url": "https://www.drewexmachina.com/2016/02/12/venera-1-the-first-venus-mission-attempt/"},
        ],
    },
    "ZOND_1": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "探测器 1 号 (Zond 1)",
        "name_en": "Zond 1",
        "country": "苏联",
        "agency": "USSR / OKB-1",
        "agency_full": "苏联第一设计局 (OKB-1)",
        "cospar_id": "1964-016D",
        "year": 1964,
        "launch_vehicle": "闪电号 (Molniya 8K78M)",
        "launch_site": "拜科努尔发射场 Site 1",
        "primary_cn": "Zond 1 (3MV-1 No. 4) 金星飞越/着陆母船",
        "primary_en": "Zond 1 (3MV-1 No. 4 Venus Probe)",
        "orbit_type_cn": "日心转移 + KDU-414 中途修正 → ~100,000 km 静默金星飞越 → 日心轨道",
        "orbit_type_en": "Heliocentric Transfer + KDU-414 MCC → ~100,000 km Silent Venus Flyby → Heliocentric",
        "tour_label": "1964-07-19 携带 290 kg 降落舱静默飞越金星（~101,763 km）",
        "description_cn": (
            "苏联早期 3MV-1 平台金星探测器（COSPAR 1964-016D），携 290 kg 球形降落舱于 1964 年 4 月 2 日发射。"
            "途中实施 4 月 3 日及 5 月 14 日两次修正（后者欠量约 20 m/s），5 月下旬失联；"
            "7 月 19 日携未分离降落舱在距金星约 100,000–110,000 km 处静默飞越。"
        ),
        "spacecraft": {
            "initial_mass_kg": 948.0, "dry_mass_kg": 893.0, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Space-40 Database: 1964-016D Zond 1", "url": "https://www.lib.cas.cz/space.40/1964/016D.HTM"},
            {"title": "Drew Ex Machina: Zond 1 (2020)", "url": "https://www.drewexmachina.com/2020/04/02/zond-1-the-first-lander-sent-to-venus/"},
        ],
    },
    "VENERA_2": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 2 号 (Venera 2)",
        "name_en": "Venera 2",
        "country": "苏联",
        "agency": "USSR / OKB-1",
        "agency_full": "苏联第一设计局 (OKB-1)",
        "cospar_id": "1965-091A",
        "year": 1965,
        "launch_vehicle": "闪电-M (Molniya-M 8K78M)",
        "launch_site": "拜科努尔发射场 Site 31/6",
        "primary_cn": "金星 2 号 3MV-4 无动力昼面飞越探测器",
        "primary_en": "Venera 2 (3MV-4 No. 4 Flyby Probe)",
        "orbit_type_cn": "无中途修正日心转移 → ~23,950 km 金星昼面静默飞越 → 日心轨道",
        "orbit_type_en": "Unpowered Transfer (MCC Canceled) → ~23,950 km Venus Flyby → Heliocentric",
        "tour_label": "1966-02-27 免修正精准直瞄飞越金星（22,433 km HPOP / ~24,000 km 实测）",
        "description_cn": (
            "苏联 3MV-4 平台金星飞越探测器（COSPAR 1965-091A）。1965 年 11 月 12 日发射，"
            "因初始入轨精度已足以在 40,000 km 内飞越金星而取消中途修正。"
            "因过热故障于 1966 年 2 月 27 日近心点前失联，以 23,810–24,000 km 距离静默飞越金星。"
        ),
        "spacecraft": {
            "initial_mass_kg": 963.0, "dry_mass_kg": 962.9, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (unfired, MCC canceled)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Space-40 Database: 1965-091A Venera 2", "url": "https://www.lib.cas.cz/space.40/1965/091A.HTM"},
            {"title": "Drew Ex Machina: Venera 2 & 3 (2016)", "url": "https://www.drewexmachina.com/2016/03/01/venera-2-3-touching-the-face-of-venus/"},
        ],
    },
    "VENERA_3": {
        "category": "venus",
        "category_cn": "金星探测",
        "target_body": "venus",
        "name_cn": "金星 3 号 (Venera 3)",
        "name_en": "Venera 3",
        "country": "苏联",
        "agency": "USSR / OKB-1",
        "agency_full": "苏联第一设计局 (OKB-1)",
        "cospar_id": "1965-092A",
        "year": 1965,
        "launch_vehicle": "闪电-M (Molniya-M 8K78M)",
        "launch_site": "拜科努尔发射场 Site 31/6",
        "primary_cn": "金星 3 号 3MV-3 撞击/着陆探测器",
        "primary_en": "Venera 3 (3MV-3 No. 1 First Planetary Impactor)",
        "orbit_type_cn": "日心转移 + KDU-414 中途修正 → 金星大气直接再入撞击（11.2 km/s）",
        "orbit_type_en": "Heliocentric Transfer + KDU-414 MCC → Direct Venus Atmospheric Impact (11.2 km/s)",
        "tour_label": "1966-03-01 人类首个撞击另一颗行星的航天器",
        "description_cn": (
            "人类首个撞击另一颗行星表面的航天器（3MV-3 No. 1 / COSPAR 1965-092A）。1965 年 11 月 16 日发射，"
            "12 月 26 日完成 19.68 m/s 中途修正。1966 年 2 月中旬通信中断，"
            "3 月 1 日 06:56:26 UTC 携 383 kg 球形降落舱再入并撞击金星夜面晨昏线附近（20°S–20°N, 60°E–80°E）。"
        ),
        "spacecraft": {
            "initial_mass_kg": 960.0, "dry_mass_kg": 905.0, "area_m2": 6.0, "cr": 1.30, "cd": 2.2,
            "engine_name": "KDU-414 (1,960 N, Isp 272 s)", "main_thrust_n": 1960.0, "isp_s": 272.0,
        },
        "references": [
            {"title": "Space-40 Database: 1965-092A Venera 3", "url": "https://www.lib.cas.cz/space.40/1965/092A.HTM"},
            {"title": "Drew Ex Machina: Venera 2 & 3 (2016)", "url": "https://www.drewexmachina.com/2016/03/01/venera-2-3-touching-the-face-of-venus/"},
        ],
    },
}


def build_inner_planet_packages(
    ephem: DE440Ephemeris,
    traj_dir: pathlib.Path,
    only_ids: set[str] | None = None,
) -> list[dict[str, Any]]:
    """Build Mercury & Venus Wave 1–7 mission packages (domain='inner', 28/28 Venus + 3/3 Mercury)."""
    out_catalog: list[dict[str, Any]] = []
    inner_ids = (
        "MARINER_10", "MESSENGER", "BEPICOLOMBO",
        "VENERA_1", "MARINER_2", "ZOND_1", "VENERA_2", "VENERA_3",
        "MARINER_5", "VENERA_4", "VENERA_5", "VENERA_6", "VENERA_7", "VENERA_8",
        "VENERA_9", "VENERA_10",
        "PIONEER_VENUS_1", "PIONEER_VENUS_2", "VENERA_11", "VENERA_12",
        "VENERA_13", "VENERA_14", "VENERA_15", "VENERA_16",
        "VEGA_1", "VEGA_2", "MAGELLAN", "VENUS_EXPRESS", "AKATSUKI", "IKAROS", "SHIN_EN",
    )
    print("10) Building Inner-Planet (Mercury & Venus) mission packages ...")
    for mid in inner_ids:
        if only_ids and mid not in only_ids:
            continue
        sp = HPOP_ROOT / "outputs" / f"{mid.lower()}_summary.json"
        vp = HPOP_ROOT / "outputs" / f"{mid.lower()}_validation.json"
        csv_path = traj_dir / f"{mid}_full.csv"
        if not sp.exists() or not csv_path.exists():
            print(f"  [SKIP] Missing data for {mid}")
            continue
        item = json.loads(sp.read_text(encoding="utf-8"))
        val = json.loads(vp.read_text(encoding="utf-8")) if vp.exists() else {}
        meta = INNER_PLANET_MISSION_META[mid]
        tgt = meta["target_body"]
        r_tgt_body = R_MERCURY if tgt == "mercury" else R_VENUS
        tr = read_inner_planet_csv_trajectory(csv_path, ephem=ephem, target_body=tgt)
        burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
        min_jd, max_jd = tr["start_jd"], tr["end_jd"]

        me_jds = np.linspace(min_jd, min_jd + 87.97, 96)
        ve_jds = np.linspace(min_jd, min_jd + 224.70, 96)
        e_jds = np.linspace(min_jd, min_jd + 365.25, 112)
        helio_orbits = {
            "mercury": [[round(float(c), 1) for c in ephem.mercury_heliocentric_state(float(j))[0]] for j in me_jds],
            "venus": [[round(float(c), 1) for c in ephem.venus_heliocentric_state(float(j))[0]] for j in ve_jds],
            "earth": [[round(float(c), 1) for c in ephem.earth_heliocentric_state(float(j))[0]] for j in e_jds],
        }

        benchmarks: list[dict[str, str]] = []
        if "benchmarks" in val and isinstance(val["benchmarks"], list):
            for b in val["benchmarks"]:
                benchmarks.append({
                    "metric": str(b.get("metric", "")),
                    "historical": str(b.get("historical", "")),
                    "reconstructed": str(b.get("reconstructed", "")),
                })
        elif "arcs" in val and isinstance(val["arcs"], list):
            benchmarks.append({
                "metric": "地球双曲线逃逸能量 (C3)",
                "historical": f"{val.get('mission_benchmarks', {}).get('launch_c3_ref_km2s2', item.get('c3_km2_s2'))} km²/s²",
                "reconstructed": f"{item.get('c3_km2_s2', 0.0):.3f} km²/s²",
            })
            for a in val["arcs"]:
                if a.get("status") == "ok":
                    benchmarks.append({
                        "metric": f"{a['label']} ({a['frame']}, {a['n_samples']} 点)",
                        "historical": val.get("primary_reference_source", "Agency SPICE SPK"),
                        "reconstructed": f"RMSE {a['pos_rmse_km']:,.1f} km (中位 {a['pos_median_km']:,.1f} km), 速度 RMSE {a['vel_rmse_ms']:.2f} m/s",
                    })
        elif "helio_cruise_comparison" in val:
            hc = val["helio_cruise_comparison"]
            benchmarks.append({
                "metric": f"日心全周期实测对比 ({hc['n_points']} 点, {hc['span_days']:.0f} 天)",
                "historical": val.get("source", "ESA SPICE SPK"),
                "reconstructed": f"中位误差 {hc['pos_median_km']:,.1f} km ({hc['pos_rel_median_pct']:.4f}%), 速度 RMSE {hc['vel_rmse_ms']:.2f} m/s",
            })
            for fk, fb in val.get("flyby_comparisons", {}).items():
                if isinstance(fb, dict) and "ref_alt_km" in fb:
                    benchmarks.append({
                        "metric": f"飞越 {fk.upper()}",
                        "historical": f"{fb['ref_alt_km']:,.1f} km ({fb['ref_v_rel_kms']:.3f} km/s)",
                        "reconstructed": f"{fb['hpop_alt_km']:,.1f} km ({fb['hpop_v_rel_kms']:.3f} km/s, Δh={fb['alt_err_km']:+.1f} km)",
                    })

        prop_used = round(float(item["initial_mass_kg"]) - float(item["final_mass_kg"]), 2)
        min_alt_key = "min_mercury_alt_km" if tgt == "mercury" else "min_venus_alt_km"
        min_tgt_r = tr["min_r_mercury_km"] if tgt == "mercury" else tr["min_r_venus_km"]
        metrics: dict[str, Any] = {
            "tof_days": tr["tof_days"],
            "total_dv_ms": round(float(item["total_dv_ms"]), 2),
            "spacecraft_dv_ms": round(float(item["total_dv_ms"]), 2),
            "propellant_used_kg": prop_used,
            "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 1),
            min_alt_key: round(min_tgt_r - r_tgt_body, 1),
            "min_sun_au": tr["min_r_sun_au"],
            "mass_initial_kg": tr["mass_initial_kg"],
            "mass_final_kg": tr["mass_final_kg"],
            "science_orbit_label": meta["tour_label"],
        }
        pkg = {
            "mission_id": mid,
            "domain": "inner",
            "category": meta["category"],
            "category_cn": meta["category_cn"],
            "target_body": tgt,
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "country": meta["country"],
            "agency": meta["agency_full"],
            "cospar_id": meta["cospar_id"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "launch_vehicle": meta["launch_vehicle"],
            "launch_site": meta["launch_site"],
            "orbit_type_cn": meta["orbit_type_cn"],
            "orbit_type_en": meta["orbit_type_en"],
            "description_cn": meta["description_cn"],
            "converged": bool(item.get("converged", True)),
            "sun_dir_eme2000": sun_unit_vec(ephem, 0.5 * (min_jd + max_jd)),
            "solar_ephem": build_solar_ephem(ephem, min_jd, max_jd),
            "helio_orbits": helio_orbits,
            "spacecraft": meta["spacecraft"],
            "spacecraft_image": get_spacecraft_image_meta(mid),
            "metrics": metrics,
            "benchmarks": benchmarks,
            "maneuvers": burns,
            "phases": tr["phases"],
            "references": meta["references"],
            "hpop_model": {
                "ephemeris": "JPL DE440s (日心 ICRF 全八大行星精密星历)",
                "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐，离地逃逸与地球借力段)",
                "target_gravity": "HgM005 J2 (IAU 2015 水星极轴)" if tgt == "mercury" else "MGNP180U J2 (IAU 2015 金星逆行极轴)",
                "third_bodies": "太阳、水/金/地/月/火/木/土/天/海全九天体 N 体引力摄动",
                "non_gravitational": "圆锥影太阳光压 (SRP) + 1PN 广义相对论" + (" + VIRA 平滑金星大气阻力" if tgt == "venus" else ""),
                "integrator": "SciPy DOP853 (rtol=1e-11, 7D 变质量有限推力)",
            },
            "trajectory": tr["series"],
            "branches": [
                {
                    "branch_id": "primary",
                    "name_cn": meta["primary_cn"],
                    "name_en": meta["primary_en"],
                    "is_primary": True,
                    "color": "#f59e0b" if tgt == "venus" else "#cbd5e1",
                }
            ],
        }
        (MISSIONS_OUT / f"{mid}.json").write_text(
            json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
        )
        out_catalog.append({
            "mission_id": mid,
            "domain": "inner",
            "category": meta["category"],
            "category_cn": meta["category_cn"],
            "name_cn": meta["name_cn"],
            "name_en": meta["name_en"],
            "agency": meta["agency"],
            "year": meta["year"],
            "launch_utc": item["launch_utc"],
            "orbit_type_cn": pkg["orbit_type_cn"],
            "tof_days": tr["tof_days"],
            "total_dv_ms": round(float(item["total_dv_ms"]), 1),
            "phase_count": len(tr["phases"]),
            "converged": bool(item.get("converged", True)),
        })
        print(f"  [OK] {mid} ({meta['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")
    return out_catalog


def build_danuri_package(ephem: DE440Ephemeris, traj_dir: pathlib.Path) -> list[dict[str, Any]]:
    """Build Danuri (KPLO, South Korea) BLT + 3-burn LOI lunar mission package."""
    sp = HPOP_ROOT / "outputs" / "danuri_summary.json"
    vp = HPOP_ROOT / "outputs" / "danuri_validation.json"
    csv_path = traj_dir / "DANURI_full.csv"
    if not sp.exists() or not csv_path.exists():
        return []
    print("8b) Building Danuri (KPLO) BLT lunar mission package ...")
    item = json.loads(sp.read_text(encoding="utf-8"))
    val = json.loads(vp.read_text(encoding="utf-8")).get("DANURI", {}) if vp.exists() else {}
    tr = read_csv_trajectory(csv_path, max_points=4500, ephem=ephem)
    burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
    mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
    sun_dir = sun_unit_vec(ephem, mid_jd)
    branches = _discover_branches(traj_dir, "DANURI", ephem, "赏月号 (Danuri / KPLO)", "Danuri (KPLO)")
    d_min_jd, d_max_jd = _jd_span_with_branches(tr, branches)

    benchmarks: list[dict[str, str]] = [
        {
            "metric": "BLT / WSB 远地点 (日地 L1 弱稳定边界)",
            "historical": "~1,550,000 km (KARI / JPL Horizons -155)",
            "reconstructed": f"{item['blt_apogee_km']:,.1f} km ({item['blt_apogee_km']/1e6:.3f}M km)",
        },
        {
            "metric": "三次近月制动总 Δv (LOI-1 + LOI-2 + LOI-4)",
            "historical": "661.1 m/s (LOI-1 143.8 / LOI-2 260.1 / LOI-4 257.2 m/s, KARI)",
            "reconstructed": f"{item['loi_total_dv_ms']:.2f} m/s (LOI-1 {item['loi1']['dv_ms']} / LOI-2 {item['loi2']['dv_ms']} / LOI-4 {item['loi4']['dv_ms']} m/s)",
        },
        {
            "metric": "最终环月极轨科学轨",
            "historical": "~100 km 圆极轨 (T ≈ 118 min, KARI)",
            "reconstructed": f"{item['loi4']['hp_km']}×{item['loi4']['ha_km']} km (T = {item['loi4']['period_h']*60:.1f} min, i = {item['loi4']['inc_deg']}°)",
        },
    ]
    blt_val = val.get("blt_transfer_comparison", {})
    if blt_val:
        benchmarks.append({
            "metric": f"JPL Horizons (-155) 134 天 BLT 转移段实飞比对 ({blt_val['overlap_points']} 点)",
            "historical": val.get("source", "NASA/JPL Horizons (-155)"),
            "reconstructed": f"中位相对误差 {blt_val['pos_rel_median_pct']:.4f}%, 位置 RMSE {blt_val['pos_rmse_km']:,.1f} km, 速度 RMSE {blt_val['vel_rmse_ms']:.2f} m/s",
        })

    sc_meta = {
        "initial_mass_kg": 678.0,
        "dry_mass_kg": 418.0,
        "area_m2": 6.5,
        "cr": 1.3,
        "cd": 2.2,
        "engine_name": "4×30 N 联氨轨控发动机 OMT (120 N, Isp 225 s 工程估算) + 4×5 N ACT",
        "main_thrust_n": 120.0,
        "isp_s": 225.0,
    }
    pkg = {
        "mission_id": "DANURI",
        "category": "intl_lunar",
        "category_cn": "国际探月",
        "name_cn": "赏月号 (Danuri / KPLO)",
        "name_en": "Danuri (KPLO)",
        "country": "韩国",
        "agency": "KARI / KASA",
        "cospar_id": "2022-094A",
        "year": 2022,
        "launch_utc": item["launch_utc"],
        "launch_vehicle": "猎鹰 9 号 (Falcon 9 Block 5, F9-169)",
        "launch_site": "美国卡纳维拉尔角 SLC-40",
        "orbit_type_cn": "日地 L1 弱稳定边界弹道月球转移 (BLT, 155 万 km) + 3 次 LOI + 100 km 极轨科学轨",
        "orbit_type_en": "Sun-Earth L1 WSB Ballistic Lunar Transfer (1.55M km) + 3-Burn LOI + 100 km Polar Orbit",
        "description_cn": (
            "韩国首个深空与月球探测任务（KPLO 赏月号）。2022 年 8 月 4 日搭乘 Falcon 9 发射，采用低能弱稳定边界"
            "弹道月球转移（BLT）飞抵距地约 155 万公里的日地 L1 区域后返月，并于 2022 年 12 月通过 4×30 N 推力器"
            "执行 3 次合并近月制动（LOI-1/2/4）进入 100 km 极轨科学探测轨道。HPOP 模型与 JPL Horizons (-155) 实飞"
            "星历 134 天 BLT 转移段 535 点比对中位相对误差仅 0.61%，速度 RMSE 8.21 m/s。"
        ),
        "converged": bool(item["converged"]),
        "sun_dir_eme2000": sun_dir,
        "solar_ephem": build_solar_ephem(ephem, d_min_jd, d_max_jd),
        "spacecraft": sc_meta,
        "spacecraft_image": get_spacecraft_image_meta("DANURI"),
        "metrics": {
            "tof_days": item["total_tof_days"],
            "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
            "spacecraft_dv_ms": round(item["spacecraft_dv_ms"], 1),
            "propellant_used_kg": round(item["propellant_used_kg"], 2),
            "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
            "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
            "mass_initial_kg": 678.0,
            "mass_final_kg": item["final_mass_kg"],
        },
        "benchmarks": benchmarks,
        "maneuvers": burns,
        "phases": tr["phases"],
        "references": [
            {"title": "NASA/JPL Horizons System: Danuri / KPLO (-155) Reconstructed Ephemeris", "url": "https://ssd.jpl.nasa.gov/horizons/"},
            {"title": "KARI / KASA: Korea Pathfinder Lunar Orbiter (Danuri) Mission Overview", "url": "https://www.kari.re.kr/eng/sub03_07_01.do"},
            {"title": "NASA Science: Korea Pathfinder Lunar Orbiter (Danuri)", "url": "https://science.nasa.gov/mission/kplo/"},
        ],
        "hpop_model": {
            "ephemeris": "JPL DE440s (EME2000/ICRF)",
            "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
            "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
            "third_bodies": "太阳、月球、金星、火星、木星、土星",
            "non_gravitational": "双锥形本影/半影太阳光压 + US76 大气阻力 (<1000 km) + 地球 1PN 相对论",
            "integrator": "SciPy DOP853 (7D 变质量有限推力)",
        },
        "trajectory": tr["series"],
        "branches": branches,
    }
    (MISSIONS_OUT / "DANURI.json").write_text(
        json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
    )
    print(f"  [OK] DANURI (赏月号): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")
    return [{
        "mission_id": "DANURI",
        "category": "intl_lunar",
        "category_cn": "国际探月",
        "name_cn": pkg["name_cn"],
        "name_en": pkg["name_en"],
        "agency": pkg["agency"],
        "year": 2022,
        "launch_utc": item["launch_utc"],
        "orbit_type_cn": pkg["orbit_type_cn"],
        "tof_days": item["total_tof_days"],
        "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
        "phase_count": len(tr["phases"]),
        "converged": bool(item["converged"]),
    }]


def build_chandrayaan1_package(ephem: DE440Ephemeris, traj_dir: pathlib.Path) -> list[dict[str, Any]]:
    """Build ISRO Chandrayaan-1 (2008) multi-apogee raising + 5-burn LOI/LBN polar lunar package."""
    sp = HPOP_ROOT / "outputs" / "chandrayaan1_summary.json"
    csv_path = traj_dir / "CHANDRAYAAN_1_full.csv"
    if not sp.exists() or not csv_path.exists():
        return []
    print("8c) Building Chandrayaan-1 (ISRO 2008) multi-apogee raising lunar mission package ...")
    item = json.loads(sp.read_text(encoding="utf-8"))
    tr = read_csv_trajectory(csv_path, max_points=4500, ephem=ephem)
    burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
    mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
    sun_dir = sun_unit_vec(ephem, mid_jd)
    branches = _discover_branches(traj_dir, "CHANDRAYAAN_1", ephem, "月船一号 (Chandrayaan-1)", "Chandrayaan-1")
    d_min_jd, d_max_jd = _jd_span_with_branches(tr, branches)

    benchmarks: list[dict[str, str]] = [
        {
            "metric": "5 次近地点地球调相总 Δv (EBN-1..5)",
            "historical": "1,031.33 m/s (Space India 2008 / Vighnesam 2009)",
            "reconstructed": f"{item['ebn_total_dv_ms']:.2f} m/s (440 N LAM 7D 有限推力)",
        },
        {
            "metric": "5 次环月捕获与降轨总 Δv (LOI + LBN-1..4)",
            "historical": "890.49 m/s (LBN-2 448.08 / LBN-4 32.14 m/s)",
            "reconstructed": f"{item['loi_lbn_total_dv_ms']:.2f} m/s (LBN-2 447.64 / LBN-4 33.44 m/s)",
        },
        {
            "metric": "100 km 环月极轨科学轨 + MIP (34 kg) 分离",
            "historical": "102 × 103 km, i ≈ 90° (ISRO OD)",
            "reconstructed": f"{item['science_100km_hp_km']:.1f} × {item['science_100km_ha_km']:.1f} km (i = {item['science_100km_inc_deg']:.2f}°)",
        },
        {
            "metric": "2009 年 5 月热控抬轨 (100 → 200 km)",
            "historical": "200 × 200 km 圆极轨 (2009-05-19, ISRO)",
            "reconstructed": f"{item['science_200km_hp_km']:.1f} × {item['science_200km_ha_km']:.1f} km (双次霍曼抬轨 44.44 m/s)",
        },
        {
            "metric": "公开星历排查记录",
            "historical": "JPL Horizons (-86) / NAIF PDS / ISRO PRADAN",
            "reconstructed": "Horizons (-86) 仅含 2016–2022 雷达重发现弧段，无 2008–2009 运行星历；按 ISRO Space India (2008) & ISSFD 2009 精密定轨基准标定",
        },
    ]

    sc_meta = {
        "initial_mass_kg": 1380.0,
        "dry_mass_kg": 526.0,
        "area_m2": 5.5,
        "cr": 1.3,
        "cd": 2.2,
        "engine_name": "ISRO 440 N 液体远地点发动机 LAM (MON-3/MMH, Isp 315 s) + 8×22 N AOCS",
        "main_thrust_n": 440.0,
        "isp_s": 315.0,
    }
    pkg = {
        "mission_id": "CHANDRAYAAN_1",
        "category": "intl_lunar",
        "category_cn": "国际探月",
        "name_cn": "月船一号 (Chandrayaan-1)",
        "name_en": "Chandrayaan-1",
        "country": "印度",
        "agency": "ISRO",
        "cospar_id": "2008-052A",
        "year": 2008,
        "launch_utc": item["launch_utc"],
        "launch_vehicle": "PSLV-C11 (PSLV-XL)",
        "launch_site": "印度萨迪什·达万航天中心 SLP",
        "orbit_type_cn": "5 次近地点变轨调相 (EBN-1..5) + 5 次环月降轨 + 100/200 km 极轨 + MIP 撞击器",
        "orbit_type_en": "5-Burn Apogee Raising (EBN-1..5) + 5-Burn Lunar Capture + 100/200 km Polar Orbit + MIP",
        "description_cn": (
            "印度首次月球探测任务（ISRO 月船一号），通过 M³ 光谱仪首次确认月球表面水冰分子存在。"
            "2008 年 10 月 22 日由 PSLV-C11 送入 254×22,933 km 地球同步转移轨，随后依靠 440 N LAM 主发动机"
            "完成 5 次近地点调相抬轨（EBN-1..5）飞向月球，11 月 8 日执行 LOI 与 4 次环月降轨（LBN-1..4）进入 "
            "100 km 极轨并释放 34 kg 月球撞击器（MIP）撞击沙克尔顿撞击坑，2009 年 5 月因热控需求抬轨至 200 km。"
            "HPOP 基于 Vighnesam (ISSFD 2009) 精密入轨定轨矢量完整复现全阶段 12 次 7D 有限推力机动。"
        ),
        "converged": bool(item["converged"]),
        "sun_dir_eme2000": sun_dir,
        "solar_ephem": build_solar_ephem(ephem, d_min_jd, d_max_jd),
        "spacecraft": sc_meta,
        "spacecraft_image": get_spacecraft_image_meta("CHANDRAYAAN_1"),
        "metrics": {
            "tof_days": item["total_tof_days"],
            "total_dv_ms": round(item["total_dv_ms"], 1),
            "spacecraft_dv_ms": round(item["total_dv_ms"], 1),
            "propellant_used_kg": round(item["propellant_used_kg"], 2),
            "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
            "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
            "mass_initial_kg": 1380.0,
            "mass_final_kg": item["final_mass_kg"],
        },
        "benchmarks": benchmarks,
        "maneuvers": burns,
        "phases": tr["phases"],
        "references": [
            {"title": "Vighnesam, N. V. et al. (2009), Orbit Determination for Chandrayaan-1, ISSFD 2009", "url": "https://issfd.org/ISSFD_2009/OrbitDeterminationII/Vighnesam1.pdf"},
            {"title": "ISRO Space India (2008), Chandrayaan-1 Special Issue: Complete Burn Log", "url": "https://www.isro.gov.in/media_isro/pdf/ResourcesPdf/SpaceIndia/publication(6).pdf"},
            {"title": "ISRO ISSDC: Chandrayaan-1 Mission & Spacecraft Overview", "url": "https://www.issdc.gov.in/docs/ch1/Chandrayaan-1.pdf"},
        ],
        "hpop_model": {
            "ephemeris": "JPL DE440s (EME2000/ICRF)",
            "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
            "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
            "third_bodies": "太阳、月球、金星、火星、木星、土星",
            "non_gravitational": "双锥形本影/半影太阳光压 + US76 大气阻力 (<1000 km) + 地球 1PN 相对论",
            "integrator": "SciPy DOP853 (7D 变质量有限推力)",
        },
        "trajectory": tr["series"],
        "branches": branches,
    }
    (MISSIONS_OUT / "CHANDRAYAAN_1.json").write_text(
        json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
    )
    print(f"  [OK] CHANDRAYAAN_1 (月船一号): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")
    return [{
        "mission_id": "CHANDRAYAAN_1",
        "category": "intl_lunar",
        "category_cn": "国际探月",
        "name_cn": pkg["name_cn"],
        "name_en": pkg["name_en"],
        "agency": pkg["agency"],
        "year": 2008,
        "launch_utc": item["launch_utc"],
        "orbit_type_cn": pkg["orbit_type_cn"],
        "tof_days": item["total_tof_days"],
        "total_dv_ms": round(item["total_dv_ms"], 1),
        "phase_count": len(tr["phases"]),
        "converged": bool(item["converged"]),
    }]


def build_wave_packages(
    ephem: DE440Ephemeris,
    traj_dir: pathlib.Path,
    only_ids: set[str] | None = None,
) -> list[dict[str, Any]]:
    """Build Mars Wave 1, Solar/L1-L2 Wave 1, Solar/Helio Wave 2 & Lunar Modern Wave 1 packages (56 missions)."""
    out_catalog: list[dict[str, Any]] = []
    batch_map = {
        "mars_wave1": ("outer", "mars", "火星探测", "火星转移/飞掠重构轨", "Mars Transfer / Flyby", "#ef4444"),
        "solar_l1_l2_wave1": ("outer", "solar_helio", "太阳 / 深空天文台", "日地 L1/L2 或日心科学轨", "Sun-Earth L1/L2 / Helio Science", "#f59e0b"),
        "solar_helio_wave2": ("outer", "solar_helio", "太阳 / 深空天文台", "经典日心 / L1-L2 巡航轨", "Classic Helio / L1-L2 Cruise", "#10b981"),
        "lunar_modern_wave1": (None, "intl_lunar", "国际探月", "现代商业/立方星探月轨", "Modern Commercial / CubeSat Lunar", "#38bdf8"),
    }
    print("11) Building Wave packages (Mars / Solar / Modern Lunar, 56 missions) ...")
    summaries = sorted((HPOP_ROOT / "outputs").glob("*_summary.json"))
    for sp in summaries:
        item = json.loads(sp.read_text(encoding="utf-8"))
        if not isinstance(item, dict):
            continue
        batch = item.get("batch")
        if batch not in batch_map:
            continue
        mid = item["mission_id"]
        if only_ids and mid not in only_ids:
            continue
        csv_path = traj_dir / f"{mid}_full.csv"
        if not csv_path.exists():
            print(f"  [SKIP] Missing CSV for {mid}")
            continue
        vp = HPOP_ROOT / "outputs" / f"{mid.lower()}_validation.json"
        val = json.loads(vp.read_text(encoding="utf-8")) if vp.exists() else {}
        domain, cat, cat_cn, orbit_cn, orbit_en, color = batch_map[batch]
        tr = read_voyager_csv_trajectory(csv_path, ephem=ephem)
        min_jd, max_jd = tr["start_jd"], tr["end_jd"]
        e_jds = np.linspace(min_jd, min_jd + 365.25, 96)
        j_jds = np.linspace(min_jd, min_jd + 4332.6, 128)
        helio_orbits = {
            "earth": [[round(float(c), 1) for c in ephem.earth_heliocentric_state(float(j))[0]] for j in e_jds],
            "jupiter": [[round(float(c), 1) for c in ephem.jupiter_heliocentric_state(float(j))[0]] for j in j_jds],
        }
        hz_val = item.get("horizons_validation") or val
        benchmarks: list[dict[str, str]] = []
        if hz_val.get("compared"):
            benchmarks.append({
                "metric": f"JPL Horizons 分段定轨残差 ({hz_val.get('n_arcs', '?')} 弧段)",
                "historical": str(hz_val.get("source", "JPL Horizons")),
                "reconstructed": (
                    f"位置 RMSE {hz_val.get('arc_pos_rmse_km', 0):,.2f} km "
                    f"(最大 {hz_val.get('arc_pos_max_km', 0):,.2f} km), "
                    f"速度 RMSE {hz_val.get('arc_vel_rmse_ms', 0):.3f} m/s"
                ),
            })
        else:
            benchmarks.append({
                "metric": "公开实测星历排查结论",
                "historical": "Horizons 无可用星历记录 / 需后续接入 NAIF SPK",
                "reconstructed": str(item.get("notes", "DE440s DOP853 弹道重构")),
            })
        dv_val = float(item.get("inferred_arc_dv_sum_ms", item.get("total_dv_ms", 0.0)))
        wet_kg = float(item.get("initial_mass_kg", tr.get("mass_initial_kg", 0.0)))
        dry_kg = float(item.get("dry_mass_kg", 0.0))
        fin_kg = float(item.get("final_mass_kg", tr.get("mass_final_kg", wet_kg)))
        year = int(str(item.get("launch_utc", "2000"))[:4])
        pkg: dict[str, Any] = {
            "mission_id": mid,
            "category": cat,
            "category_cn": cat_cn,
            "name_cn": item.get("name_cn", mid),
            "name_en": item.get("name_en", mid),
            "agency": item.get("agency", ""),
            "cospar_id": item.get("cospar_id", ""),
            "year": year,
            "launch_utc": item.get("launch_utc", ""),
            "orbit_type_cn": orbit_cn,
            "orbit_type_en": orbit_en,
            "description_cn": (
                f"{item.get('name_cn', mid)}（{item.get('agency', '')}，{year}）："
                f"基于 DE440s / DOP853 统一高精度力学模型重构的轨迹数据。"
                + (f" 对齐 {hz_val.get('source')}，位置 RMSE {hz_val.get('arc_pos_rmse_km', 0):,.2f} km。" if hz_val.get("compared") else " 当前为弹道重构版本，待后续接入更多 NAIF/PDS SPK 对比。")
            ),
            "converged": bool(item.get("converged", True)),
            "sun_dir_eme2000": sun_unit_vec(ephem, 0.5 * (min_jd + max_jd)),
            "solar_ephem": build_solar_ephem(ephem, min_jd, max_jd),
            "helio_orbits": helio_orbits,
            "spacecraft": {
                "wet_mass_kg": wet_kg,
                "dry_mass_kg": dry_kg,
                "final_mass_kg": fin_kg,
                "source": str(hz_val.get("source", "Mission Dossier / DE440s")),
            },
            "spacecraft_image": get_spacecraft_image_meta(mid),
            "metrics": {
                "tof_days": round(float(item.get("total_tof_days", tr["tof_days"])), 2),
                "total_dv_ms": round(dv_val, 2),
                "spacecraft_dv_ms": round(dv_val, 2),
                "propellant_used_kg": round(max(0.0, wet_kg - fin_kg), 2),
                "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 1),
                "mass_initial_kg": wet_kg,
                "mass_final_kg": fin_kg,
            },
            "benchmarks": benchmarks,
            "maneuvers": [],
            "phases": tr["phases"],
            "references": [],
            "hpop_model": {
                "ephemeris": "JPL DE440s (ICRF)",
                "earth_gravity": "EGM96 8×8 (Pines, Earth-centered arcs)",
                "third_bodies": "太阳、月球与主要行星 N 体引力摄动",
                "non_gravitational": "双锥形太阳光压 (SRP) + 1PN 相对论 (地心弧段)",
                "integrator": "SciPy DOP853 (rtol=1e-10~1e-11)",
            },
            "trajectory": tr["series"],
            "branches": [
                {
                    "branch_id": "primary",
                    "name_cn": item.get("name_cn", mid),
                    "name_en": item.get("name_en", mid),
                    "is_primary": True,
                    "color": color,
                }
            ],
        }
        if domain is not None:
            pkg["domain"] = domain
        (MISSIONS_OUT / f"{mid}.json").write_text(
            json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
        )
        entry: dict[str, Any] = {
            "mission_id": mid,
            "category": cat,
            "category_cn": cat_cn,
            "name_cn": pkg["name_cn"],
            "name_en": pkg["name_en"],
            "agency": pkg["agency"],
            "year": year,
            "launch_utc": pkg["launch_utc"],
            "orbit_type_cn": orbit_cn,
            "tof_days": pkg["metrics"]["tof_days"],
            "total_dv_ms": round(dv_val, 1),
            "phase_count": len(tr["phases"]),
            "converged": bool(pkg["converged"]),
        }
        if domain is not None:
            entry["domain"] = domain
        out_catalog.append(entry)
        print(f"  [OK] {mid} ({pkg['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases")
    return out_catalog


def build_all(only_mars: bool = False) -> None:
    DATA_OUT.mkdir(parents=True, exist_ok=True)
    MISSIONS_OUT.mkdir(parents=True, exist_ok=True)

    print("1) Checking / downloading real planetary textures ...")
    tex_status = download_textures()

    ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
    catalog: list[dict[str, Any]] = []

    try:
        traj_dir = HPOP_ROOT / "outputs" / "trajectories"
        if only_mars:
            cat_path = DATA_OUT / "catalog.json"
            if cat_path.exists():
                prev = json.loads(cat_path.read_text(encoding="utf-8"))
                catalog = [m for m in prev.get("missions", []) if m.get("category") != "mars" and m.get("domain") != "mars"]
            catalog.extend(build_mars_packages(ephem, traj_dir))
            catalog_payload = {
                "generated_by": "webui/build_data.py",
                "textures": tex_status,
                "mission_count": len(catalog),
                "missions": catalog,
            }
            cat_path.write_text(
                json.dumps(catalog_payload, ensure_ascii=False, indent=2), encoding="utf-8"
            )
            print(f"\nDone (--only-mars)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
            return

        # --- Part A: 10 Chinese Lunar Missions ---
        print("2) Building 10 Chinese lunar mission packages ...")
        for mid, prof in CN_MISSION_PROFILES.items():
            full_csv_path = traj_dir / f"{mid}_full.csv"
            use_ce5_full = (
                mid == "07_CE5"
                and full_csv_path.exists()
                and (HPOP_ROOT / "outputs" / "ce5_full_summary.json").exists()
            )
            csv_path = full_csv_path if use_ce5_full else (traj_dir / f"{mid}_transfer.csv")
            if not csv_path.exists():
                print(f"[SKIP] Missing {csv_path}")
                continue
            tr = read_csv_trajectory(csv_path, max_points=5500 if use_ce5_full else 4500, ephem=ephem)
            sc = prof["spacecraft"]
            g0 = 9.80665
            # Enrich inferred burns with Tsiolkovsky dv estimate from exact engine Isp
            maneuvers = []
            total_dv_ms = 0.0
            total_prop_kg = 0.0
            benchmarks = list(prof["target_benchmarks"])
            converged_flag = True
            if use_ce5_full:
                ce5_sum = json.loads((HPOP_ROOT / "outputs" / "ce5_full_summary.json").read_text(encoding="utf-8"))
                ce5_md = HPOP_ROOT / "outputs" / "ce5_full_summary.md"
                converged_flag = bool(ce5_sum.get("converged", True))
                total_dv_ms = float(ce5_sum.get("total_dv_ms", 0.0))
                if isinstance(ce5_sum.get("maneuvers"), list) and ce5_sum["maneuvers"]:
                    maneuvers = _attach_maneuver_jds(ce5_sum["maneuvers"], tr)
                    total_prop_kg = sum(float(m.get("propellant_used_kg", 0.0)) for m in maneuvers)
                elif ce5_md.exists():
                    pat_ce5 = re.compile(
                        r"^\s*-\s+\*\*(.+?)\*\*\s*\|\s*`(.+?)`\s*\|\s*`([^`]+)`\s*→\s*`([^`]+)`\s*\(\*\*([0-9.]+)\s*s\*\*\)\s*\|\s*\$\\Delta v\s*=\s*([0-9.]+)\\text\{\s*m/s\}\$\s*\|\s*耗油\s*`([0-9.]+)\s*kg`"
                    )
                    utc_list = tr["series"]["utc"]
                    jd_list = tr["series"]["jd"]
                    for line in ce5_md.read_text(encoding="utf-8").splitlines():
                        m_5 = pat_ce5.match(line)
                        if m_5:
                            eng = m_5.group(2)
                            thrust_n = 3000.0 if "3000" in eng else (600.0 if "4×150" in eng else 300.0)
                            isp_s = 310.0 if "3000" in eng else 295.0
                            prop_kg = float(m_5.group(7))
                            total_prop_kg += prop_kg
                            target_utc = m_5.group(3)
                            best_i = 0
                            for idx, u in enumerate(utc_list):
                                if u >= target_utc:
                                    best_i = idx
                                    break
                            maneuvers.append({
                                "name": m_5.group(1),
                                "engine_name": eng,
                                "thrust_n": thrust_n,
                                "isp_s": isp_s,
                                "ignition_utc": target_utc,
                                "cutoff_utc": m_5.group(4),
                                "burn_duration_s": float(m_5.group(5)),
                                "dv_mag_ms": float(m_5.group(6)),
                                "gravity_loss_ms": 0.0,
                                "propellant_used_kg": prop_kg,
                                "jd": jd_list[best_i],
                            })
                benchmarks = [
                    {"metric": "发射与地月转移 (TLI)", "historical": "2020-11-23 20:30:00 UTC", "reconstructed": "hp = 200 km, i = 28.5° → LOI-1/2 (200 km 圆轨)"},
                    {"metric": "月地返回与轨返分离", "historical": "2020-12-16 17:13 UTC (5,000 km 高度)", "reconstructed": f"{ce5_sum['returner_sep_utc']} (高度 {ce5_sum['returner_sep_alt_km']:.1f} km)"},
                    {"metric": "日地 L1 拓展周期轨", "historical": "2021-03-15 入轨 (距地 ~150 万 km)", "reconstructed": f"地心距 {ce5_sum['sel1_min_r_km']/1e6:.2f}–{ce5_sum['sel1_max_r_km']/1e6:.2f}M km"},
                    {"metric": "地月空间 DRO 拓展轨", "historical": "2022-01 首次入轨 (月心距 ~7 万 km)", "reconstructed": f"月心距 {ce5_sum['dro_min_r_moon_km']:,.0f}–{ce5_sum['dro_max_r_moon_km']:,.0f} km (绕飞 30 d)"},
                ]
            else:
                for b in tr["inferred_burns"]:
                    m0, m1 = b["mass_before_kg"], b["mass_after_kg"]
                    isp = sc["isp_s"]
                    dv = isp * g0 * math.log(m0 / m1) if m1 > 0 and m0 > m1 else 0.0
                    total_dv_ms += dv
                    total_prop_kg += b["propellant_used_kg"]
                    maneuvers.append({
                        "name": b["name"],
                        "engine_name": sc["engine_name"],
                        "thrust_n": sc["main_thrust_n"],
                        "isp_s": isp,
                        "ignition_utc": b["ignition_utc"],
                        "cutoff_utc": b["cutoff_utc"],
                        "burn_duration_s": b["burn_duration_s"],
                        "dv_mag_ms": round(dv, 2),
                        "gravity_loss_ms": 0.0,
                        "propellant_used_kg": b["propellant_used_kg"],
                        "mass_before_kg": m0,
                        "mass_after_kg": m1,
                        "jd": b["jd"],
                    })

            mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
            sun_dir = sun_unit_vec(ephem, mid_jd)
            branches = _discover_branches(traj_dir, mid, ephem, prof["name_cn"] + " 主器", prof["name_en"] + " Primary")
            min_jd, max_jd = _jd_span_with_branches(tr, branches)

            pkg = {
                "mission_id": mid,
                "category": "china_lunar",
                "category_cn": "中国探月工程",
                "name_cn": prof["name_cn"],
                "name_en": prof["name_en"],
                "country": prof["country"],
                "agency": prof["agency"],
                "cospar_id": prof["cospar_id"],
                "year": prof["year"],
                "launch_utc": prof["launch_utc"],
                "launch_vehicle": prof["launch_vehicle"],
                "launch_site": prof["launch_site"],
                "orbit_type_cn": prof["orbit_type_cn"],
                "orbit_type_en": prof["orbit_type_en"],
                "description_cn": prof["description_cn"],
                "converged": converged_flag,
                "sun_dir_eme2000": sun_dir,
                "solar_ephem": build_solar_ephem(ephem, min_jd, max_jd),
                "spacecraft": sc,
                "spacecraft_image": get_spacecraft_image_meta(mid),
                "metrics": {
                    "tof_days": tr["tof_days"],
                    "total_dv_ms": round(total_dv_ms, 1),
                    "spacecraft_dv_ms": round(total_dv_ms, 1),
                    "propellant_used_kg": round(total_prop_kg, 1),
                    "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                    "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                    "mass_initial_kg": tr["mass_initial_kg"],
                    "mass_final_kg": tr["mass_final_kg"],
                    "final_lunar_coe": tr["final_lunar_coe"],
                },
                "benchmarks": benchmarks,
                "maneuvers": maneuvers,
                "phases": tr["phases"],
                "references": prof["references"],
                "hpop_model": {
                    "ephemeris": "JPL DE440s (EME2000/ICRF)",
                    "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                    "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                    "third_bodies": "太阳、月球、金星、火星、木星、土星",
                    "non_gravitational": "双锥形本影/半影太阳光压 + US76 分段指数大气阻力 (<1000 km) + 地球 1PN 相对论",
                    "integrator": "SciPy DOP853 (自适应 8 阶, rtol=1e-11, 7D 变质量有限推力)",
                },
                "trajectory": tr["series"],
                "branches": branches,
            }

            (MISSIONS_OUT / f"{mid}.json").write_text(
                json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
            )
            catalog.append({
                "mission_id": mid,
                "category": "china_lunar",
                "category_cn": "中国探月",
                "name_cn": prof["name_cn"],
                "name_en": prof["name_en"],
                "agency": prof["agency"],
                "year": prof["year"],
                "launch_utc": prof["launch_utc"],
                "orbit_type_cn": prof["orbit_type_cn"],
                "tof_days": tr["tof_days"],
                "total_dv_ms": round(total_dv_ms, 1),
                "phase_count": len(tr["phases"]),
                "converged": True,
            })
            print(f"  [OK] {mid} ({prof['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(maneuvers)} burns")

        # --- Part B: 9 Apollo Crewed Lunar Missions ---
        print("3) Building 9 Apollo crewed lunar mission packages ...")
        apollo_json = json.loads((HPOP_ROOT / "outputs" / "apollo_summary.json").read_text(encoding="utf-8"))
        apollo_burns_map = parse_apollo_maneuvers_from_md(HPOP_ROOT / "outputs" / "apollo_summary.md")
        apollo_dir = HPOP_ROOT / "outputs" / "apollo_trajectories"

        for item in apollo_json:
            mid = item["mission_id"]
            csv_path = apollo_dir / f"{mid}_full.csv"
            if not csv_path.exists():
                print(f"[SKIP] Missing {csv_path}")
                continue
            tr = read_csv_trajectory(csv_path, max_points=3200, ephem=ephem)
            cospar_id, orbit_type_cn, desc_cn = APOLLO_DESCRIPTIONS.get(
                mid, ("—", "载人地月往返轨道", "阿波罗载人探月任务。")
            )
            mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
            sun_dir = sun_unit_vec(ephem, mid_jd)
            apollo_branches = _discover_branches(apollo_dir, mid, ephem, "指令服务舱 (CSM)", "CSM Primary")
            a_min_jd, a_max_jd = _jd_span_with_branches(tr, apollo_branches)

            # Map maneuver timestamps to nearest JD in trajectory
            if isinstance(item.get("maneuvers"), list) and item["maneuvers"]:
                burns = _attach_maneuver_jds(item["maneuvers"], tr)
            else:
                burns = _attach_maneuver_jds(apollo_burns_map.get(mid, []), tr)

            is_a13 = mid == "APOLLO_13"
            benchmarks = [
                {
                    "metric": "近月制动 / 飞越时刻偏差",
                    "historical": f"TLI {item['tli_utc']}",
                    "reconstructed": f"{item['lunar_arrival_utc']} (偏差 {item['loi1_epoch_offset_h']:+.2f} h)",
                },
                {
                    "metric": "环月轨道 / 近月飞越",
                    "historical": "飞越 ~254 km (PC+2)" if is_a13 else "约 110 × 110 km 逆行环月",
                    "reconstructed": (
                        f"飞越 {item['final_hp_moon_km']:.1f} km"
                        if is_a13
                        else f"{item['final_hp_moon_km']:.1f} × {item['final_ha_moon_km']:.1f} km, i = {item['final_inc_moon_deg']:.2f}°"
                    ),
                },
                {
                    "metric": "再入界面高度 (EI)",
                    "historical": "121.92 km (400,000 ft)",
                    "reconstructed": f"{item['ei_alt_km']:.2f} km (偏差 {item['ei_epoch_offset_h']:+.2f} h)",
                },
                {
                    "metric": "再入界面速度",
                    "historical": f"{item['ei_speed_hist_kms']:.3f} km/s",
                    "reconstructed": f"{item['ei_speed_kms']:.3f} km/s",
                },
                {
                    "metric": "再入航迹角 (FPA)",
                    "historical": f"{item['ei_fpa_hist_deg']:.2f}°",
                    "reconstructed": f"{item['ei_fpa_deg']:.2f}°",
                },
            ]

            pkg = {
                "mission_id": mid,
                "category": "apollo_lunar",
                "category_cn": "阿波罗载人登月",
                "name_cn": item["name_cn"],
                "name_en": item["name_en"],
                "country": "美国",
                "agency": "NASA",
                "cospar_id": cospar_id,
                "year": int(item["launch_utc"][:4]),
                "launch_utc": item["launch_utc"],
                "launch_vehicle": "土星五号 (Saturn V)",
                "launch_site": "肯尼迪航天中心 LC-39A",
                "orbit_type_cn": orbit_type_cn,
                "orbit_type_en": "Crewed Lunar Transfer, Orbit & Earth Return",
                "description_cn": desc_cn,
                "converged": bool(item["converged"]),
                "sun_dir_eme2000": sun_dir,
                "solar_ephem": build_solar_ephem(ephem, a_min_jd, a_max_jd),
                "spacecraft": {
                    "initial_mass_kg": round(item["s4b_tli_mass_kg"], 1),
                    "dry_mass_kg": round(item["cm_entry_mass_kg"], 1),
                    "csm_lm_loi_mass_kg": round(item["csm_lm_loi_mass_kg"], 1),
                    "csm_tei_mass_kg": round(item["csm_tei_mass_kg"], 1),
                    "cm_entry_mass_kg": round(item["cm_entry_mass_kg"], 1),
                    "engine_name": "S-IVB J-2 + SPS AJ10-137" + (" + TRW LMDE" if is_a13 else ""),
                    "main_thrust_n": 91188.5,
                    "isp_s": 314.5,
                    "tli_engine_isp_s": 424.0,
                    "cr": 1.3,
                    "cd": 2.2,
                },
                "spacecraft_image": get_spacecraft_image_meta(mid),
                "metrics": {
                    "tof_days": item["total_tof_days"],
                    "total_dv_ms": round(item["total_dv_ms"], 1),
                    "spacecraft_dv_ms": round(item["spacecraft_dv_ms"], 1),
                    "propellant_used_kg": round(item["propellant_used_kg"], 1),
                    "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                    "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                    "mass_initial_kg": round(item["s4b_tli_mass_kg"], 1),
                    "mass_final_kg": round(item["cm_entry_mass_kg"], 1),
                    "final_hp_moon_km": item["final_hp_moon_km"],
                    "final_ha_moon_km": item["final_ha_moon_km"],
                    "final_inc_moon_deg": item["final_inc_moon_deg"],
                    "ei_speed_kms": item["ei_speed_kms"],
                    "ei_fpa_deg": item["ei_fpa_deg"],
                },
                "benchmarks": benchmarks,
                "maneuvers": burns,
                "phases": tr["phases"],
                "references": [
                    {"title": "NASA SP-2000-4029: Apollo by the Numbers (Richard W. Orloff)", "url": "https://history.nasa.gov/SP-4029/Apollo_00g_Table_of_Contents.htm"},
                    {"title": "Apollo Mission Techniques Lunar Orbit Activities (NASA NTRS)", "url": "https://ntrs.nasa.gov/citations/20090015331"},
                ],
                "hpop_model": {
                    "ephemeris": "JPL DE440s (1849–2150, 原生覆盖 1968–1972 阿波罗历元)",
                    "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                    "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                    "third_bodies": "太阳、月球、金星、火星、木星、土星",
                    "non_gravitational": "双锥形本影/半影太阳光压 + US76 分段指数大气阻力 (<1000 km) + 地球 1PN 相对论",
                    "integrator": "SciPy DOP853 (7D 变质量有限推力: S-IVB J-2 / SPS AJ10-137 / TRW LMDE)",
                },
                "trajectory": tr["series"],
                "branches": apollo_branches,
            }

            (MISSIONS_OUT / f"{mid}.json").write_text(
                json.dumps(pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
            )
            catalog.append({
                "mission_id": mid,
                "category": "apollo_lunar",
                "category_cn": "阿波罗载人",
                "name_cn": item["name_cn"],
                "name_en": item["name_en"],
                "agency": "NASA",
                "year": int(item["launch_utc"][:4]),
                "launch_utc": item["launch_utc"],
                "orbit_type_cn": orbit_type_cn,
                "tof_days": item["total_tof_days"],
                "total_dv_ms": round(item["total_dv_ms"], 1),
                "phase_count": len(tr["phases"]),
                "converged": bool(item["converged"]),
            })
            print(f"  [OK] {mid} ({item['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")

        # --- Part C: CAPSTONE (BLT + 9:2 Southern L2 NRHO) ---
        cap_sum_path = HPOP_ROOT / "outputs" / "capstone_summary.json"
        cap_md_path = HPOP_ROOT / "outputs" / "capstone_summary.md"
        cap_csv_path = traj_dir / "CAPSTONE_full.csv"
        if cap_sum_path.exists() and cap_csv_path.exists():
            print("4) Building CAPSTONE mission package ...")
            cap_sum = json.loads(cap_sum_path.read_text(encoding="utf-8"))
            cap_tr = read_csv_trajectory(cap_csv_path, max_points=4500, ephem=ephem)
            cap_burns: list[dict[str, Any]] = []
            if isinstance(cap_sum.get("maneuvers"), list) and cap_sum["maneuvers"]:
                cap_burns = _attach_maneuver_jds(cap_sum["maneuvers"], cap_tr)
            elif cap_md_path.exists():
                pat_cap = re.compile(
                    r"^\s*-\s+\*\*(.+?)\*\*\s*\|\s*`(.+?)`\s*\|\s*`([^`]+)`\s*→\s*`([^`]+)`\s*\(\*\*([0-9.]+)\s*s\*\*\)\s*\|\s*\$\\Delta v\s*=\s*([0-9.]+)\\text\{\s*m/s\}\$\s*\|\s*耗油\s*`([0-9.]+)\s*kg`"
                )
                for line in cap_md_path.read_text(encoding="utf-8").splitlines():
                    m_c = pat_cap.match(line)
                    if m_c:
                        eng = m_c.group(2)
                        is_tli = "HyperCurie" in eng
                        cap_burns.append({
                            "name": m_c.group(1),
                            "engine_name": eng,
                            "thrust_n": 3100.0 if is_tli else 1.0,
                            "isp_s": 330.0 if is_tli else 220.0,
                            "ignition_utc": m_c.group(3),
                            "cutoff_utc": m_c.group(4),
                            "burn_duration_s": float(m_c.group(5)),
                            "dv_mag_ms": float(m_c.group(6)),
                            "gravity_loss_ms": 0.0,
                            "propellant_used_kg": float(m_c.group(7)),
                        })

            utc_list = cap_tr["series"]["utc"]
            jd_list = cap_tr["series"]["jd"]
            for b in cap_burns:
                target_utc = b["ignition_utc"]
                best_i = 0
                for idx, u in enumerate(utc_list):
                    if u >= target_utc:
                        best_i = idx
                        break
                b["jd"] = jd_list[best_i]

            cap_mid_jd = 0.5 * (cap_tr["start_jd"] + cap_tr["end_jd"])
            cap_sun = sun_unit_vec(ephem, cap_mid_jd)
            cap_branches = _discover_branches(traj_dir, "CAPSTONE", ephem, "CAPSTONE 主星", "CAPSTONE Primary")
            c_min_jd, c_max_jd = _jd_span_with_branches(cap_tr, cap_branches)
            cap_benchmarks = [
                {
                    "metric": "BLT 弱稳定边界远地点",
                    "historical": "1,538,000 km (2022-08-26)",
                    "reconstructed": f"{cap_sum['blt_apogee_km']:,.1f} km ({cap_sum['blt_apogee_utc'][:10]})",
                },
                {
                    "metric": "地月转移飞行时间 (TLI→NIM)",
                    "historical": "132.72 d (2022-07-04 → 2022-11-14)",
                    "reconstructed": f"{cap_sum['blt_tof_days']:.3f} d (到达偏差 {cap_sum['nim_pos_err_km']:.2f} km)",
                },
                {
                    "metric": "9:2 南 L2 NRHO 几何与周期",
                    "historical": "1,609 × 70,007 km, T = 6.5624 d",
                    "reconstructed": f"{cap_sum['nrho_hp_km']:.1f} × {cap_sum['nrho_ha_km']:,.1f} km, T = {cap_sum['nrho_period_days']:.4f} d",
                },
                {
                    "metric": "推进系统与星上 Δv",
                    "historical": "4×0.25 N 联氨单组元 (Isp 220 s)",
                    "reconstructed": f"{cap_sum['spacecraft_dv_ms']:.2f} m/s (耗油 {cap_sum['propellant_used_kg']:.3f} kg)",
                },
            ]

            cap_pkg = {
                "mission_id": "CAPSTONE",
                "category": "artemis_cislunar",
                "category_cn": "深空 / NRHO",
                "name_cn": cap_sum["name_cn"],
                "name_en": cap_sum["name_en"],
                "country": "美国",
                "agency": "NASA / Advanced Space",
                "cospar_id": "2022-070A",
                "year": 2022,
                "launch_utc": cap_sum["launch_utc"],
                "launch_vehicle": "Electron + Lunar Photon (HyperCurie)",
                "launch_site": "新西兰马希亚半岛 LC-1B",
                "orbit_type_cn": "四体弱稳定边界转移 (BLT) + 9:2 南 L2 NRHO",
                "orbit_type_en": "Ballistic Lunar Transfer (BLT) + 9:2 Southern L2 NRHO",
                "description_cn": (
                    "NASA 阿尔忒弥斯计划“月球门户”(Lunar Gateway) 9:2 会合共振近直线晕轨道 (NRHO) 先导探路者任务。"
                    "这颗 25 kg 的 12U 立方星由 Rocket Lab 电子号与月球光子号上面级送入 C3≈-0.58 km²/s² 转移轨道，"
                    "历时 132.7 天飞抵约 148 万公里日-地弱稳定边界远地点并借太阳引力抬升近地点后无捕获大刹车直接切入月球南极上方 9:2 NRHO。"
                ),
                "converged": bool(cap_sum["converged"]),
                "sun_dir_eme2000": cap_sun,
                "solar_ephem": build_solar_ephem(ephem, c_min_jd, c_max_jd),
                "spacecraft": {
                    "initial_mass_kg": 25.0,
                    "dry_mass_kg": 21.8,
                    "area_m2": 0.5,
                    "cr": 1.3,
                    "cd": 2.2,
                    "engine_name": "Stellar Exploration 4×0.25 N Hydrazine",
                    "main_thrust_n": 1.0,
                    "isp_s": 220.0,
                },
                "spacecraft_image": get_spacecraft_image_meta("CAPSTONE"),
                "metrics": {
                    "tof_days": cap_tr["tof_days"],
                    "total_dv_ms": round(cap_sum["total_dv_ms"], 1),
                    "spacecraft_dv_ms": round(cap_sum["spacecraft_dv_ms"], 1),
                    "propellant_used_kg": round(cap_sum["propellant_used_kg"], 3),
                    "min_lunar_alt_km": round(cap_tr["min_r_moon_km"] - R_MOON, 2),
                    "min_earth_alt_km": round(cap_tr["min_r_earth_km"] - R_EARTH, 2),
                    "mass_initial_kg": 25.0,
                    "mass_final_kg": round(cap_sum["final_mass_kg"], 3),
                    "blt_apogee_km": cap_sum["blt_apogee_km"],
                    "nrho_hp_km": cap_sum["nrho_hp_km"],
                    "nrho_ha_km": cap_sum["nrho_ha_km"],
                },
                "benchmarks": cap_benchmarks,
                "maneuvers": cap_burns,
                "phases": cap_tr["phases"],
                "references": [
                    {"title": "SSC23-I-04: CAPSTONE Ballistic Lunar Transfer & NRHO Navigation", "url": "https://digitalcommons.usu.edu/cgi/viewcontent.cgi?article=5595&context=smallsat"},
                    {"title": "eoPortal: CAPSTONE Mission Overview", "url": "https://www.eoportal.org/satellite-missions/capstone"},
                ],
                "hpop_model": {
                    "ephemeris": "JPL DE440s (EME2000/ICRF)",
                    "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                    "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                    "third_bodies": "太阳、月球、金星、火星、木星、土星（四体 BLT 核心驱动）",
                    "non_gravitational": "双锥形本影/半影太阳光压 (A=0.5 m², Cr=1.3) + 地球 1PN 相对论",
                    "integrator": "SciPy DOP853 (7D 变质量有限推力: 4×0.25 N 联氨推进)",
                },
                "trajectory": cap_tr["series"],
                "branches": cap_branches,
            }

            (MISSIONS_OUT / "CAPSTONE.json").write_text(
                json.dumps(cap_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
            )
            catalog.append({
                "mission_id": "CAPSTONE",
                "category": "artemis_cislunar",
                "category_cn": "深空 / NRHO",
                "name_cn": cap_sum["name_cn"],
                "name_en": cap_sum["name_en"],
                "agency": "NASA",
                "year": 2022,
                "launch_utc": cap_sum["launch_utc"],
                "orbit_type_cn": "四体 BLT + 9:2 南 L2 NRHO",
                "tof_days": cap_tr["tof_days"],
                "total_dv_ms": round(cap_sum["spacecraft_dv_ms"], 1),
                "phase_count": len(cap_tr["phases"]),
                "converged": bool(cap_sum["converged"]),
            })
            print(f"  [OK] CAPSTONE: {cap_tr['sampled_count']} pts, {len(cap_tr['phases'])} phases, {len(cap_burns)} burns")

        # --- Part D: Artemis I & Artemis II (Orion MPCV) ---
        art_sum_path = HPOP_ROOT / "outputs" / "artemis_summary.json"
        if art_sum_path.exists():
            print("5) Building Artemis I / II mission packages ...")
            art_list = json.loads(art_sum_path.read_text(encoding="utf-8"))
            for item in art_list:
                mid = item["mission_id"]
                csv_path = traj_dir / f"{mid}_full.csv"
                if not csv_path.exists():
                    print(f"[SKIP] Missing {csv_path}")
                    continue
                tr = read_csv_trajectory(csv_path, max_points=4500, ephem=ephem)
                burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
                mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
                sun_dir = sun_unit_vec(ephem, mid_jd)
                branches = _discover_branches(traj_dir, mid, ephem, "猎户座飞船 (Orion)", "Orion MPCV")
                a_min_jd, a_max_jd = _jd_span_with_branches(tr, branches)

                is_a1 = mid == "ARTEMIS_1"
                if is_a1:
                    cospar_id = "2022-156A"
                    year = 2022
                    orbit_cn = "SLS ICPS 转移 + 近月动力飞越 + 6 天月球 DRO + 跳跃再入"
                    orbit_en = "SLS TLI + OPF + 6-Day Lunar DRO + RPF & Skip Entry"
                    desc_cn = (
                        "NASA 阿尔忒弥斯计划首次无人绕月综合飞行测试（SLS Block 1 + 猎户座 CM-002 / ESM-1）。"
                        "由 ICPS 上面级 RL10B-2 推入地月转移轨道，经 130 km 去程近月动力飞越（OPF）与 DRO 入轨（DRI）"
                        "进入约 6.7 万公里月球远距离逆行轨道（DRO）驻留 6 天，最远距地约 43.2 万公里，随后经 DRD 与 128 km 返程动力飞越（RPF）"
                        "以约 11 km/s 高速再入太平洋回收，总历时 25.45 天。"
                    )
                    benchmarks = [
                        {"metric": "去程近月动力飞越 (OPF)", "historical": "2022-11-21 12:57 UTC (130 km)", "reconstructed": f"{item['opf_utc']} ({item['opf_alt_km']:.1f} km)"},
                        {"metric": "月球 DRO 驻留与最远地心距", "historical": "6 天 DRO (~64–70k km), 最远 432,210 km", "reconstructed": f"月心距 {item['dro_min_r_moon_km']:,.0f}–{item['dro_max_r_moon_km']:,.0f} km, 最远 {item['max_earth_dist_km']:,.0f} km"},
                        {"metric": "返程近月动力飞越 (RPF)", "historical": "2022-12-05 16:43 UTC (128 km)", "reconstructed": f"{item['rpf_utc']} ({item['rpf_alt_km']:.1f} km)"},
                        {"metric": "再入界面 (EI) 与速度/航迹角", "historical": "121.92 km, ~11.0 km/s, -6.1° (2022-12-11)", "reconstructed": f"{item['ei_alt_km']:.2f} km, {item['ei_speed_kms']:.3f} km/s, {item['ei_fpa_deg']:.2f}° (偏差 {item['ei_epoch_offset_h']:+.2f} h)"},
                    ]
                    refs = [
                        {"title": "NASA AAS 20-649: Artemis I Trajectory Design and Optimization", "url": "https://ntrs.nasa.gov/citations/20205005150"},
                        {"title": "NASA AAS 23-363: Trajectory Operations of the Artemis I Mission", "url": "https://ntrs.nasa.gov/citations/20230010480"},
                    ]
                    sc_info = {
                        "initial_mass_kg": 26520.0,
                        "dry_mass_kg": 17500.0,
                        "area_m2": 35.0,
                        "cr": 1.3,
                        "cd": 2.2,
                        "engine_name": "SLS ICPS RL10B-2 + Orion ESM OMS-E (26.7 kN)",
                        "main_thrust_n": 26689.0,
                        "isp_s": 316.0,
                        "tcm_thrust_n": 3920.0,
                        "tcm_isp_s": 312.0,
                    }
                else:
                    cospar_id = "2026-069A"
                    year = 2026
                    orbit_cn = "24h 高地球停泊轨 (HEO) + Orion 自主 TLI + 6,545 km 月背自由返回"
                    orbit_en = "24-h HEO + Orion OMS-E TLI + 6,545 km Far-Side Free-Return"
                    desc_cn = (
                        "人类自 1972 年阿波罗 17 号以来首次载人绕月飞行任务（4 名宇航员乘坐猎户座 CM-003 诚信号 Integrity / ESM-2）。"
                        "2026 年 4 月 1 日发射进入 192 × 70,174 km 高地球椭圆停泊轨完成 1 圈系统验证后，由猎户座服务舱 OMS-E 主发动机自主点火完成 TLI，"
                        "于 4 月 6 日 23:00 UTC 在月背上空 6,545 km 处实施自由返回飞越并创下距地 406,771 km 的人类载人最远飞行纪录，"
                        "4 月 11 日 00:07 UTC 安全溅落圣迭戈外海太平洋，总历时 9 天 1 小时 32 分。"
                    )
                    benchmarks = [
                        {"metric": "高地球停泊轨 (HEO)", "historical": "192 × 70,174 km, i = 28.5° (1 圈 ~23.5 h)", "reconstructed": f"192 × {item['heo_apogee_km']:,.0f} km (Orion 自主 TLI {item['tli_dv_ms']:.1f} m/s, {item['tli_duration_s']:.0f} s)"},
                        {"metric": "月背自由返回最近点", "historical": "2026-04-06 23:00 UTC (6,545 km)", "reconstructed": f"{item['flyby_utc']} ({item['flyby_alt_km']:,.1f} km)"},
                        {"metric": "人类载人最远地心距纪录", "historical": "406,771 km (超越阿波罗 13 号)", "reconstructed": f"{item['max_earth_dist_km']:,.1f} km"},
                        {"metric": "再入界面 (EI) 与直接再入", "historical": "121.92 km, ~11.0 km/s, -6.5° (2026-04-11 00:07 UTC 溅落)", "reconstructed": f"{item['ei_alt_km']:.2f} km, {item['ei_speed_kms']:.3f} km/s, {item['ei_fpa_deg']:.2f}° (偏差 {item['ei_epoch_offset_h']:+.2f} h)"},
                    ]
                    refs = [
                        {"title": "NASA Artemis II Mission Overview & April 2026 Flight Telemetry", "url": "https://www.nasa.gov/mission/artemis-ii/"},
                        {"title": "NASA Artemis II Overview Timeline (Public Release, Jan 2026)", "url": "https://www.nasa.gov/wp-content/uploads/2026/01/artemis-ii-overview-timeline-public-final.pdf"},
                    ]
                    sc_info = {
                        "initial_mass_kg": 26308.0,
                        "dry_mass_kg": 17500.0,
                        "area_m2": 35.0,
                        "cr": 1.3,
                        "cd": 2.2,
                        "engine_name": "Orion ESM OMS-E (AJ10-190, 26.7 kN) + 8×R-4D-11 AUX",
                        "main_thrust_n": 26689.0,
                        "isp_s": 316.0,
                        "tcm_thrust_n": 3920.0,
                        "tcm_isp_s": 312.0,
                    }

                art_pkg = {
                    "mission_id": mid,
                    "category": "artemis_cislunar",
                    "category_cn": "阿尔忒弥斯 / 深空",
                    "name_cn": item["name_cn"],
                    "name_en": item["name_en"],
                    "country": "美国",
                    "agency": "NASA / ESA",
                    "cospar_id": cospar_id,
                    "year": year,
                    "launch_utc": item["launch_utc"],
                    "launch_vehicle": "太空发射系统 SLS Block 1",
                    "launch_site": "肯尼迪航天中心 LC-39B",
                    "orbit_type_cn": orbit_cn,
                    "orbit_type_en": orbit_en,
                    "description_cn": desc_cn,
                    "converged": bool(item["converged"]),
                    "sun_dir_eme2000": sun_dir,
                    "solar_ephem": build_solar_ephem(ephem, a_min_jd, a_max_jd),
                    "spacecraft": sc_info,
                    "spacecraft_image": get_spacecraft_image_meta(mid),
                    "metrics": {
                        "tof_days": item["total_tof_days"],
                        "total_dv_ms": round(item["total_dv_ms"], 1),
                        "spacecraft_dv_ms": round(item["spacecraft_dv_ms"], 1),
                        "propellant_used_kg": round(item["propellant_used_kg"], 1),
                        "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                        "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                        "mass_initial_kg": item["initial_mass_kg"],
                        "mass_final_kg": item["final_mass_kg"],
                        "ei_speed_kms": item["ei_speed_kms"],
                        "ei_fpa_deg": item["ei_fpa_deg"],
                    },
                    "benchmarks": benchmarks,
                    "maneuvers": burns,
                    "phases": tr["phases"],
                    "references": refs,
                    "hpop_model": {
                        "ephemeris": "JPL DE440s (EME2000/ICRF)",
                        "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                        "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                        "third_bodies": "太阳、月球、金星、火星、木星、土星",
                        "non_gravitational": "双锥形本影/半影太阳光压 (A=35 m², Cr=1.3) + US76 大气阻力 (<1000 km) + 地球 1PN 相对论",
                        "integrator": "SciPy DOP853 (7D 变质量有限推力: OMS-E 26.7 kN / 8×R-4D-11 AUX)",
                    },
                    "trajectory": tr["series"],
                    "branches": branches,
                }

                (MISSIONS_OUT / f"{mid}.json").write_text(
                    json.dumps(art_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
                )
                catalog.append({
                    "mission_id": mid,
                    "category": "artemis_cislunar",
                    "category_cn": "阿尔忒弥斯",
                    "name_cn": item["name_cn"],
                    "name_en": item["name_en"],
                    "agency": "NASA / ESA",
                    "year": year,
                    "launch_utc": item["launch_utc"],
                    "orbit_type_cn": orbit_cn,
                    "tof_days": item["total_tof_days"],
                    "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
                    "phase_count": len(tr["phases"]),
                    "converged": bool(item["converged"]),
                })
                print(f"  [OK] {mid} ({item['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")

        # --- Part E: LRO & LCROSS (2009 NASA Co-Launched Lunar Pair) ---
        ll_sum_path = HPOP_ROOT / "outputs" / "lro_lcross_summary.json"
        if ll_sum_path.exists():
            print("6) Building LRO & LCROSS mission packages ...")
            ll_list = json.loads(ll_sum_path.read_text(encoding="utf-8"))
            for item in ll_list:
                mid = item["mission_id"]
                csv_path = traj_dir / f"{mid}_full.csv"
                if not csv_path.exists():
                    print(f"[SKIP] Missing {csv_path}")
                    continue
                tr = read_csv_trajectory(csv_path, max_points=4500, ephem=ephem)
                burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
                mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
                sun_dir = sun_unit_vec(ephem, mid_jd)
                is_lro = mid == "LRO"
                branches = _discover_branches(
                    traj_dir, mid, ephem,
                    "月球勘测轨道器 (LRO)" if is_lro else "牧羊犬航天器 (S-S/C)",
                    "LRO" if is_lro else "Shepherding S/C",
                )
                l_min_jd, l_max_jd = _jd_span_with_branches(tr, branches)
                if is_lro:
                    cospar_id, agency = "2009-031A", "NASA GSFC"
                    orbit_cn = "4.5天直奔地月转移 + 五级近月制动 + 30×216 km 准冻结调试轨 + 50 km 极轨测绘轨"
                    orbit_en = "Direct Transfer + 5-Burn LOI + 30x216 km Commissioning + 50 km Polar Mapping"
                    desc_cn = (
                        "NASA 迄今最成功、服役时间最长的月球高精度测绘轨道器，与 LCROSS 同箭发射。经 4.5 天直奔地月转移与五级 356 N 肼类单组元有限推力近月制动 (LOI-1~5)，"
                        "先入轨 30×216 km 极轨准冻结调试轨道，再经 MOI-1/2 变轨进入 50×50 km 极轨科学测绘轨道（周期 113 min）。"
                    )
                    benchmarks = [
                        {"metric": "近月捕获 LOI-1", "historical": "2009-06-23 09:47 UTC (~40 min 点火)", "reconstructed": f"{item['loi1_utc']} ({item['loi1_burn_s']:.1f} s)"},
                        {"metric": "准冻结调试轨 (LOI-5 后)", "historical": "30 × 216 km, i ≈ 90°", "reconstructed": f"{item['comm_hp_km']:.1f} × {item['comm_ha_km']:.1f} km, i = {item['comm_inc_deg']:.2f}°"},
                        {"metric": "极轨科学测绘轨", "historical": "50 × 50 km, i = 89.7°, T ≈ 113 min", "reconstructed": f"{item['map_hp_km']:.1f} × {item['map_ha_km']:.1f} km, i = {item['map_inc_deg']:.2f}°, T = {item['map_period_min']:.1f} min"},
                    ]
                    refs = [
                        {"title": "eoPortal: LRO (Lunar Reconnaissance Orbiter)", "url": "https://www.eoportal.org/satellite-missions/lro"},
                        {"title": "NASA GSFC AIAA 2010-2328: LRO Flight Operations", "url": "https://arc.aiaa.org/doi/pdfplus/10.2514/6.2010-2328"},
                    ]
                    sc_info = {"initial_mass_kg": 1846.0, "dry_mass_kg": 949.0, "area_m2": 12.0, "cr": 1.3, "cd": 2.2, "engine_name": "LRO 4x89 N Hydrazine Insertion Thrusters (356 N)", "main_thrust_n": 356.0, "isp_s": 220.0, "tcm_thrust_n": 88.0, "tcm_isp_s": 215.0}
                else:
                    cospar_id, agency = "2009-031B", "NASA ARC"
                    orbit_cn = "月球引力借力 + 三圈高倾角 LGALRO (112.5 d) + 南极双体先后撞击"
                    orbit_en = "Lunar Swingby + 3-Rev High-Inclination LGALRO + Dual South-Pole Impact"
                    desc_cn = (
                        "NASA 低成本月球南极水冰撞击探测任务。牧羊犬航天器 (621 kg) 与半人马座末级 (2,249 kg) 组合飞行，"
                        "经 2009-06-23 近月引力借力注入三圈高倾角 LGALRO (112.5 d)，撞击前分离并由半人马座末级与牧羊犬号间隔 4.00 min 先后撞击月球南极。"
                    )
                    benchmarks = [
                        {"metric": "月球引力借力与 LGALRO", "historical": "2009-06-23 借力 → 3 圈高倾角 LGALRO (~37 d/圈)", "reconstructed": f"{item['swingby_utc']} ({item['swingby_alt_km']:.0f} km), i = {item['lgalro_inc_deg']:.1f}°, T = {item['lgalro_period_days']:.1f} d"},
                        {"metric": "半人马座末级南极撞击", "historical": "2009-10-09 凯布斯南极坑 (~2.5 km/s)", "reconstructed": f"{item['centaur_impact_utc']} (alt 0.0 km, lat {item['centaur_impact_lat_deg']:.2f}°, v = {item['centaur_impact_speed_kms']:.3f} km/s)"},
                        {"metric": "牧羊犬号滞后穿越羽流", "historical": "滞后约 4 分钟撞击同一羽流区", "reconstructed": f"{item['ssc_impact_utc']} (精确滞后 {item['impact_lag_min']:.2f} min, lat {item['ssc_impact_lat_deg']:.2f}°)"},
                    ]
                    refs = [
                        {"title": "NASA Science: LCROSS Mission Overview", "url": "https://science.nasa.gov/mission/lcross/"},
                        {"title": "NASA NTRS 20100026403: LCROSS Flight Dynamics", "url": "https://ntrs.nasa.gov/citations/20100026403"},
                    ]
                    sc_info = {"initial_mass_kg": 2870.0, "dry_mass_kg": 315.0, "area_m2": 20.0, "cr": 1.3, "cd": 2.2, "engine_name": "LCROSS S-S/C 2x22 N Hydrazine Thrusters (44 N)", "main_thrust_n": 44.0, "isp_s": 220.0, "tcm_thrust_n": 44.0, "tcm_isp_s": 220.0}
                ll_pkg = {
                    "mission_id": mid,
                    "category": "us_lunar",
                    "category_cn": "美国探月",
                    "name_cn": item["name_cn"],
                    "name_en": item["name_en"],
                    "country": "美国",
                    "agency": agency,
                    "cospar_id": cospar_id,
                    "year": 2009,
                    "launch_utc": item["launch_utc"],
                    "launch_vehicle": "宇宙神 V 401 (Atlas V 401 AV-020)",
                    "launch_site": "卡纳维拉尔角 SLC-41",
                    "orbit_type_cn": orbit_cn,
                    "orbit_type_en": orbit_en,
                    "description_cn": desc_cn,
                    "converged": bool(item["converged"]),
                    "sun_dir_eme2000": sun_dir,
                    "solar_ephem": build_solar_ephem(ephem, l_min_jd, l_max_jd),
                    "spacecraft": sc_info,
                    "spacecraft_image": get_spacecraft_image_meta(mid),
                    "metrics": {
                        "tof_days": item["total_tof_days"],
                        "total_dv_ms": round(sum(m["dv_mag_ms"] for m in burns), 1),
                        "spacecraft_dv_ms": round(item["spacecraft_dv_ms"], 1),
                        "propellant_used_kg": round(item["propellant_used_kg"], 1),
                        "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                        "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                        "mass_initial_kg": sc_info["initial_mass_kg"],
                        "mass_final_kg": item["final_mass_kg"],
                    },
                    "benchmarks": benchmarks,
                    "maneuvers": burns,
                    "phases": tr["phases"],
                    "references": refs,
                    "hpop_model": {
                        "ephemeris": "JPL DE440s (EME2000/ICRF)",
                        "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                        "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                        "third_bodies": "太阳、月球、金星、火星、木星、土星",
                        "non_gravitational": "双锥形本影/半影太阳光压 + US76 大气阻力 (<1000 km) + 地球 1PN 相对论",
                        "integrator": "SciPy DOP853 (7D 变质量有限推力)",
                    },
                    "trajectory": tr["series"],
                    "branches": branches,
                }
                (MISSIONS_OUT / f"{mid}.json").write_text(
                    json.dumps(ll_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
                )
                catalog.append({
                    "mission_id": mid,
                    "category": "us_lunar",
                    "category_cn": "美国探月",
                    "name_cn": item["name_cn"],
                    "name_en": item["name_en"],
                    "agency": agency,
                    "year": 2009,
                    "launch_utc": item["launch_utc"],
                    "orbit_type_cn": orbit_cn,
                    "tof_days": item["total_tof_days"],
                    "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
                    "phase_count": len(tr["phases"]),
                    "converged": bool(item["converged"]),
                })
                print(f"  [OK] {mid} ({item['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")

        # --- Part F: Classic US Lunar Missions (Clementine, Lunar Prospector, GRAIL, LADEE) ---
        us_sum_path = HPOP_ROOT / "outputs" / "us_lunar_summary.json"
        if us_sum_path.exists():
            print("7) Building Clementine, Lunar Prospector, GRAIL & LADEE mission packages ...")
            us_list = json.loads(us_sum_path.read_text(encoding="utf-8"))
            us_meta_map = {
                "CLEMENTINE": {
                    "agency": "BMDO / NASA", "cospar_id": "1994-004A", "year": 1994,
                    "launch_vehicle": "大力神 II(23)G (Titan II 23G) + Star 37FM", "launch_site": "范登堡空军基地 SLC-4W",
                    "p_cn": "克莱门汀号 (Clementine)", "p_en": "Clementine (DSPSE)",
                    "orbit_cn": "2 圈地球调相转移 + 两级近月制动 + 5h 椭圆极轨测绘 (400×2,940 km) + 离月 19 天地心大椭圆",
                    "orbit_en": "2-Rev Earth Phasing + 2-Burn LOI + 5-hr Elliptical Polar Mapping + LOD",
                    "desc_cn": "美国国防部弹道导弹防御局 (BMDO) 与 NASA 联合实施的深空科学实验任务 (DSPSE)，采用 2 圈高椭圆地球调相转移与 489 N 双组元两级近月制动进入 5 小时椭圆极轨（400×2,940 km, i≈90°），随后执行离月变轨进入 19 天地心大椭圆。",
                    "sc": {"initial_mass_kg": 424.0, "dry_mass_kg": 227.0, "area_m2": 3.5, "cr": 1.3, "cd": 2.2, "engine_name": "Aerojet 489 N Bipropellant (Isp 308 s)", "main_thrust_n": 489.0, "isp_s": 308.0},
                    "refs": [{"title": "ResearchGate: Maneuver Planning and Results for Clementine (DSPSE)", "url": "https://www.researchgate.net/publication/327050611_Maneuver_Planning_and_Results_for_Clementine_The_Deep_Space_Program_Science_Experiment"}, {"title": "NASA PDS: Clementine Mission Catalog", "url": "https://pds.nasa.gov/data/pds3/backup/201603-spiceLroMro-old/clsp/mission.cat"}],
                },
                "LUNAR_PROSPECTOR": {
                    "agency": "NASA Ames", "cospar_id": "1998-001A", "year": 1998,
                    "launch_vehicle": "雅典娜 II (Athena II) + Star 37FM", "launch_site": "卡纳维拉尔角 SLC-46",
                    "p_cn": "月球勘探者号 (Lunar Prospector)", "p_en": "Lunar Prospector",
                    "orbit_cn": "105h 直接地月转移 + 三级近月制动 + 100 km / 40 km / 30 km 极轨测绘 + 南极受控撞击",
                    "orbit_en": "105-h Direct Transfer + 3-Burn LOI + 100/40/30 km Polar Mapping + South-Pole Impact",
                    "desc_cn": "NASA 发现级首项月球探测任务，采用自旋稳定构型与 2×22 N 轴向联氨推进。经 105 小时直接转移与三级近月制动进入 100 km 极轨，拓展任务降轨至 40 km 与 30 km 后受控撞击月球南极区。",
                    "sc": {"initial_mass_kg": 296.4, "dry_mass_kg": 158.7, "area_m2": 2.2, "cr": 1.3, "cd": 2.2, "engine_name": "2×22 N Axial Hydrazine Thrusters (44 N, Isp 220 s)", "main_thrust_n": 44.0, "isp_s": 220.0},
                    "refs": [{"title": "NASA AAS 98-323: Lunar Prospector Mission Design", "url": "https://ntrs.nasa.gov/api/citations/19980203799/downloads/19980203799.pdf"}, {"title": "Wikipedia: Lunar Prospector", "url": "https://en.wikipedia.org/wiki/Lunar_Prospector"}],
                },
                "GRAIL": {
                    "agency": "NASA JPL", "cospar_id": "2011-046A / 2011-046B", "year": 2011,
                    "launch_vehicle": "德尔塔 II 7920H-10 (Delta II Heavy)", "launch_site": "卡纳维拉尔角 SLC-17B",
                    "p_cn": "GRAIL-A (Ebb 主星)", "p_en": "GRAIL-A (Ebb)",
                    "orbit_cn": "日地 L1 弱稳定边界低能弹道转移 (112 d) + 双星交错 22 N 近月制动 + 55/23 km 编队测绘 + 北极双星撞月",
                    "orbit_en": "Sun-Earth L1 WSB Ballistic Lunar Transfer + Staggered Twin LOI + 55/23 km Formation + North-Pole Impact",
                    "desc_cn": "NASA 发现级双星月球重力场测绘任务（Ebb & Flow）。双星奔赴距地约 149 万公里的日地 L1 弱稳定边界低能弹道返月，间隔约 25 小时交错完成 22 N 有限推力近月捕获，进入 55 km 与 23 km 极轨编队测绘并最终受控撞击月球北极区。",
                    "sc": {"initial_mass_kg": 307.0, "dry_mass_kg": 202.0, "area_m2": 3.2, "cr": 1.3, "cd": 2.2, "engine_name": "Aerojet MR-106L 22 N Hydrazine (Isp 225 s)", "main_thrust_n": 22.0, "isp_s": 225.0},
                    "refs": [{"title": "eoPortal: GRAIL Mission Overview", "url": "https://www.eoportal.org/satellite-missions/grail"}, {"title": "ISSFD 2012: GRAIL Flight Dynamics Operations", "url": "https://www.issfd.org/ISSFD_2012/ISSFD23_FDOP1_1.pdf"}],
                },
                "LADEE": {
                    "agency": "NASA Ames", "cospar_id": "2013-047A", "year": 2013,
                    "launch_vehicle": "米诺陶 V (Minotaur V)", "launch_site": "瓦勒普斯飞行基地 MARS Pad 0B",
                    "p_cn": "LADEE 探测器", "p_en": "LADEE Orbiter",
                    "orbit_cn": "3.5 圈地球调相转移 + 三级逆行近月制动 (i≈158°) + 240 km 调试轨 + 20×60 km 超低科学轨 + 月背撞击",
                    "orbit_en": "3.5-Rev Earth Phasing + 3-Burn Retrograde LOI (i≈158°) + 20×60 km Ultra-Low Science Orbit + Far-Side Impact",
                    "desc_cn": "NASA 月球大气与尘埃环境探测器，搭载月球激光通信演示载荷 (LLCD)。经 3.5 圈高椭圆地球调相轨道与 455 N 主发三级逆行近月制动进入 240 km 调试轨，随后降轨至 20×60 km 赤道逆行超低轨并在末期受控撞击月背。",
                    "sc": {"initial_mass_kg": 383.0, "dry_mass_kg": 248.2, "area_m2": 3.4, "cr": 1.3, "cd": 2.2, "engine_name": "455 N Bipropellant OCS (Isp 315 s) + 4×22 N RCS", "main_thrust_n": 455.0, "isp_s": 315.0},
                    "refs": [{"title": "NASA Science: LADEE Mission In Depth", "url": "https://science.nasa.gov/mission/ladee/in-depth/"}, {"title": "ResearchGate: LADEE Maneuver Planning", "url": "https://www.researchgate.net/publication/327050814_LADEE_Maneuver_Planning_and_Performance"}],
                },
            }
            for item in us_list:
                mid = item["mission_id"]
                csv_path = traj_dir / f"{mid}_full.csv"
                if not csv_path.exists() or mid not in us_meta_map:
                    continue
                um = us_meta_map[mid]
                tr = read_csv_trajectory(csv_path, max_points=4500, ephem=ephem)
                burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
                mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
                sun_dir = sun_unit_vec(ephem, mid_jd)
                branches = _discover_branches(traj_dir, mid, ephem, um["p_cn"], um["p_en"])
                u_min_jd, u_max_jd = _jd_span_with_branches(tr, branches)
                us_pkg = {
                    "mission_id": mid, "category": "us_lunar", "category_cn": "美国探月",
                    "name_cn": item["name_cn"], "name_en": item["name_en"],
                    "country": "美国", "agency": um["agency"], "cospar_id": um["cospar_id"],
                    "year": um["year"], "launch_utc": item["launch_utc"],
                    "launch_vehicle": um["launch_vehicle"], "launch_site": um["launch_site"],
                    "orbit_type_cn": um["orbit_cn"], "orbit_type_en": um["orbit_en"],
                    "description_cn": um["desc_cn"], "converged": bool(item["converged"]),
                    "sun_dir_eme2000": sun_dir, "solar_ephem": build_solar_ephem(ephem, u_min_jd, u_max_jd),
                    "spacecraft": um["sc"], "spacecraft_image": get_spacecraft_image_meta(mid),
                    "metrics": {
                        "tof_days": item["total_tof_days"],
                        "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
                        "spacecraft_dv_ms": round(item["spacecraft_dv_ms"], 1),
                        "propellant_used_kg": round(item["propellant_used_kg"], 2),
                        "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                        "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                        "mass_initial_kg": um["sc"]["initial_mass_kg"],
                        "mass_final_kg": item["final_mass_kg"],
                    },
                    "benchmarks": [], "maneuvers": burns, "phases": tr["phases"],
                    "references": um["refs"],
                    "hpop_model": {
                        "ephemeris": "JPL DE440s (EME2000/ICRF)",
                        "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                        "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                        "third_bodies": "太阳、月球、金星、火星、木星、土星",
                        "non_gravitational": "双锥形本影/半影太阳光压 + US76 大气阻力 (<1000 km) + 地球 1PN 相对论",
                        "integrator": "SciPy DOP853 (7D 变质量有限推力)",
                    },
                    "trajectory": tr["series"], "branches": branches,
                }
                (MISSIONS_OUT / f"{mid}.json").write_text(
                    json.dumps(us_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
                )
                catalog.append({
                    "mission_id": mid, "category": "us_lunar", "category_cn": "美国探月",
                    "name_cn": item["name_cn"], "name_en": item["name_en"],
                    "agency": um["agency"], "year": um["year"], "launch_utc": item["launch_utc"],
                    "orbit_type_cn": um["orbit_cn"], "tof_days": item["total_tof_days"],
                    "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
                    "phase_count": len(tr["phases"]), "converged": bool(item["converged"]),
                })
                print(f"  [OK] {mid} ({item['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")

        # --- Part G: ARTEMIS P1/P2 & International Lunar Missions (Hiten, Kaguya, Chandrayaan-3, SLIM, SMART-1) ---
        intl_sum_path = HPOP_ROOT / "outputs" / "intl_lunar_summary.json"
        if intl_sum_path.exists():
            print("8) Building ARTEMIS P1/P2 & International Lunar mission packages ...")
            intl_list = json.loads(intl_sum_path.read_text(encoding="utf-8"))
            intl_meta_map = {
                "ARTEMIS_P1": {
                    "category": "us_lunar", "category_cn": "美国探月", "country": "美国",
                    "agency": "NASA / UC Berkeley", "cospar_id": "2007-004B / 2007-004C", "year": 2010,
                    "launch_vehicle": "德尔塔 II 7925 (Delta II 7925)", "launch_site": "卡纳维拉尔角 SLC-17B",
                    "p_cn": "ARTEMIS P1 (THEMIS-B 逆行环月)", "p_en": "ARTEMIS P1 (THEMIS-B)",
                    "orbit_cn": "地月 L2/L1 丽莎如轨 (Lissajous) + 双星逆行/顺行赤道环月大椭圆轨",
                    "orbit_en": "Earth-Moon L2/L1 Lissajous Orbits + Retrograde & Prograde Equatorial Lunar Orbits",
                    "desc_cn": "人类首个进入地月 L1/L2 拉格朗日点丽莎如轨道的深空复用任务（由 THEMIS-B/C 延长任务转变而来）。P1 经 L2 丽莎如轨转入逆行赤道环月轨，P2 经 L1 丽莎如轨转入顺行赤道环月轨，联合研究地月空间等离子体与磁尾环境。",
                    "sc": {"initial_mass_kg": 98.0, "dry_mass_kg": 77.0, "area_m2": 1.6, "cr": 1.3, "cd": 2.2, "engine_name": "THEMIS 2×4.4 N Hydrazine (8.8 N, Isp 220 s)", "main_thrust_n": 8.8, "isp_s": 220.0},
                    "refs": [{"title": "NASA NTRS 20180000069: ARTEMIS Mission Design", "url": "https://ntrs.nasa.gov/citations/20180000069"}, {"title": "NASA Science: THEMIS-ARTEMIS", "url": "https://science.nasa.gov/mission/themis-artemis/"}],
                },
                "HITEN": {
                    "category": "intl_lunar", "category_cn": "国际探月", "country": "日本",
                    "agency": "ISAS (JAXA)", "cospar_id": "1990-007A / 1990-007B", "year": 1990,
                    "launch_vehicle": "M-3SII-5", "launch_site": "内之浦宇宙空间观测所 (Kagoshima)",
                    "p_cn": "飞天号主星 (Hiten / MUSES-A)", "p_en": "Hiten (MUSES-A)",
                    "orbit_cn": "首次月球借力释放羽衣号 + Belbruno-Miller 弱稳定边界 (WSB) 弹道捕获 + 受控撞月",
                    "orbit_en": "Lunar Swingby + Hagoromo Subsatellite + Belbruno-Miller WSB Ballistic Capture + Impact",
                    "desc_cn": "日本首个探月探测器，开创人类历史上首次弱稳定边界 (WSB) 低能弹道月球捕获先河。首次月球借力释放 12 kg 羽衣号子卫星，随后主星经约 145 万公里日地 WSB 弹道返月捕获并于 1993 年受控撞击月球。",
                    "sc": {"initial_mass_kg": 197.0, "dry_mass_kg": 143.0, "area_m2": 1.54, "cr": 1.3, "cd": 2.2, "engine_name": "Hiten 2×23 N Hydrazine (46 N, Isp 220 s)", "main_thrust_n": 46.0, "isp_s": 220.0},
                    "refs": [{"title": "JAXA ISAS: Hiten (MUSES-A)", "url": "https://www.isas.jaxa.jp/missions/spacecraft/past/hiten.html"}, {"title": "JAXA DARTS: Hiten Archive", "url": "https://darts.isas.jaxa.jp/missions/hiten"}],
                },
                "KAGUYA": {
                    "category": "intl_lunar", "category_cn": "国际探月", "country": "日本",
                    "agency": "JAXA", "cospar_id": "2007-039A / B / C", "year": 2007,
                    "launch_vehicle": "H-IIA F13", "launch_site": "种子岛宇宙中心 LA-Y1",
                    "p_cn": "辉夜姬主星 (Kaguya / SELENE)", "p_en": "Kaguya (SELENE Main Orbiter)",
                    "orbit_cn": "2.5 圈地球调相转移 + 五级近月制动 + 释放翁/妪双子星 + 100/50 km 极轨 + 受控撞月",
                    "orbit_en": "2.5-Rev Phasing + 5-Burn LOI + Okina & Ouna Subsatellites + 100/50 km Polar Orbit + Impact",
                    "desc_cn": "日本 JAXA 旗舰级月球科学探测任务（月女神 SELENE），配备 500 N 主发动机并携带翁 (Okina, 2,400 km) 与妪 (Ouna, 800 km) 两颗 VLBI/中继子卫星，主星进入 100 km 极轨及 50 km 拓展轨测绘后受控撞击吉尔坑附近。",
                    "sc": {"initial_mass_kg": 3020.0, "dry_mass_kg": 1720.0, "area_m2": 22.0, "cr": 1.3, "cd": 2.2, "engine_name": "IHI 500 N OME Bipropellant (Isp 316 s)", "main_thrust_n": 500.0, "isp_s": 316.0},
                    "refs": [{"title": "JAXA KAGUYA Official Overview", "url": "https://www.kaguya.jaxa.jp/en/about/about_sat_e.htm"}, {"title": "TSTJ: Orbit Determination of KAGUYA", "url": "https://doi.org/10.2322/tstj.7.pd_111"}],
                },
                "CHANDRAYAAN_3": {
                    "category": "intl_lunar", "category_cn": "国际探月", "country": "印度",
                    "agency": "ISRO", "cospar_id": "2023-098A", "year": 2023,
                    "launch_vehicle": "LVM3-M4", "launch_site": "萨蒂什·达万航天中心 SLP",
                    "p_cn": "维克拉姆着陆器 (Vikram Lander)", "p_en": "Chandrayaan-3 Vikram Lander",
                    "orbit_cn": "多圈近地点变轨调相 + 极轨近月制动 + 南极高纬动力下降软着陆 + 推进舱返回地球高轨",
                    "orbit_en": "Earth-Bound Phasing + Polar LOI + South-Pole Powered Soft Landing + PM Return to HEO",
                    "desc_cn": "印度 ISRO 首次成功实现月球南极高纬度（69.37°S 湿婆神力点）软着陆任务。组合体经多圈地球调相与极轨近月降轨后分离，维克拉姆着陆器完成动力下降着陆；推进舱 (PM) 则利用余量燃料创造性地从环月轨道机动返回地球高轨。",
                    "sc": {"initial_mass_kg": 3900.0, "dry_mass_kg": 840.0, "area_m2": 14.0, "cr": 1.3, "cd": 2.2, "engine_name": "440 N LAM (PM) + 4×800 N Vikram Descent", "main_thrust_n": 440.0, "isp_s": 315.0},
                    "refs": [{"title": "PIB India: Chandrayaan-3 Mission Brochure", "url": "https://static.pib.gov.in/WriteReadData/specificdocs/documents/2023/aug/doc2023828246201.pdf"}, {"title": "Space.com: Chandrayaan-3 PM Returns to Earth Orbit", "url": "https://www.space.com/india-chandrayaan-3-moon-module-returns-earth-orbit"}],
                },
                "SLIM": {
                    "category": "intl_lunar", "category_cn": "国际探月", "country": "日本",
                    "agency": "JAXA", "cospar_id": "2023-137D", "year": 2023,
                    "launch_vehicle": "H-IIA F47", "launch_site": "种子岛宇宙中心 LA-Y1",
                    "p_cn": "SLIM 精准着陆器", "p_en": "SLIM Pinpoint Lander",
                    "orbit_cn": "月球借力弱稳定边界 (WSB) 低能转移 + 600×4,000 km 捕获 + 15×600 km 降轨 + 100 m 级精准软着陆",
                    "orbit_en": "WSB Ballistic Lunar Transfer + 600x4,000 km LOI + 15x600 km Descent + Pinpoint Soft Landing",
                    "desc_cn": "日本 JAXA 小型月球精准着陆验证机（Smart Lander for Investigating Moon），经日地弱稳定边界低能弹道转移于 2023 年圣诞节捕获入轨，2024 年 1 月 19 日在酒海西侧神酒坑斜坡实现 100 米级高精度软着陆。",
                    "sc": {"initial_mass_kg": 700.0, "dry_mass_kg": 200.0, "area_m2": 4.2, "cr": 1.3, "cd": 2.2, "engine_name": "2×500 N OME Bipropellant (1,000 N, Isp 320 s)", "main_thrust_n": 1000.0, "isp_s": 320.0},
                    "refs": [{"title": "JAXA SLIM Project Page", "url": "https://www.jaxa.jp/projects/sas/slim/index_j.html"}, {"title": "JAXA Press Release: SLIM Lunar Orbit Insertion", "url": "https://global.jaxa.jp/press/2023/12/20231225-1_e.html"}],
                },
                "SMART_1": {
                    "category": "intl_lunar", "category_cn": "国际探月", "country": "欧洲 (ESA)",
                    "agency": "ESA", "cospar_id": "2003-043C", "year": 2003,
                    "launch_vehicle": "阿丽亚娜 5G (Ariane 5G)", "launch_site": "库鲁航天中心 ELA-3",
                    "p_cn": "SMART-1 电推轨道器", "p_en": "SMART-1 SEP Orbiter",
                    "orbit_cn": "GTO 地球同步转移轨 + 68 mN 霍尔太阳能电推螺旋升轨 + 月球共振捕获 + 470×2,900 km 极轨 + 撞月",
                    "orbit_en": "GTO + 68 mN Hall-Thruster SEP Spiral + Lunar Resonance Capture + 470x2,900 km Polar + Impact",
                    "desc_cn": "欧空局 (ESA) 首个探月任务，亦是人类首次采用太阳能电推进 (SEP, PPS-1350-G 霍尔推力器, 68 mN, Isp 1,640 s) 从地球同步转移轨道螺旋攀升至月球共振捕获的深空任务，最终受控撞击卓越湖。",
                    "sc": {"initial_mass_kg": 367.0, "dry_mass_kg": 285.0, "area_m2": 10.0, "cr": 1.3, "cd": 2.2, "engine_name": "Snecma PPS-1350-G Hall Thruster (68 mN, Isp 1,640 s)", "main_thrust_n": 0.068, "isp_s": 1640.0},
                    "refs": [{"title": "ESA Science: SMART-1 Europe's Lunar Mission (Camino)", "url": "https://sci.esa.int/documents/34677/36590/1567255091970-RCSGSO_SMART-1_-Europe'sLunarMission_Camino(114381).pdf"}, {"title": "NASA NTRS 20080012693: SMART-1 Flight Dynamics", "url": "https://ntrs.nasa.gov/citations/20080012693"}],
                },
            }
            for item in intl_list:
                mid = item["mission_id"]
                csv_path = traj_dir / f"{mid}_full.csv"
                if not csv_path.exists() or mid not in intl_meta_map:
                    continue
                im = intl_meta_map[mid]
                tr = read_csv_trajectory(csv_path, max_points=4500, ephem=ephem)
                burns = _attach_maneuver_jds(item.get("maneuvers", []), tr)
                mid_jd = 0.5 * (tr["start_jd"] + tr["end_jd"])
                sun_dir = sun_unit_vec(ephem, mid_jd)
                branches = _discover_branches(traj_dir, mid, ephem, im["p_cn"], im["p_en"])
                i_min_jd, i_max_jd = _jd_span_with_branches(tr, branches)
                intl_pkg = {
                    "mission_id": mid, "category": im["category"], "category_cn": im["category_cn"],
                    "name_cn": item["name_cn"], "name_en": item["name_en"],
                    "country": im["country"], "agency": im["agency"], "cospar_id": im["cospar_id"],
                    "year": im["year"], "launch_utc": item["launch_utc"],
                    "launch_vehicle": im["launch_vehicle"], "launch_site": im["launch_site"],
                    "orbit_type_cn": im["orbit_cn"], "orbit_type_en": im["orbit_en"],
                    "description_cn": im["desc_cn"], "converged": bool(item["converged"]),
                    "sun_dir_eme2000": sun_dir, "solar_ephem": build_solar_ephem(ephem, i_min_jd, i_max_jd),
                    "spacecraft": im["sc"], "spacecraft_image": get_spacecraft_image_meta(mid),
                    "metrics": {
                        "tof_days": item["total_tof_days"],
                        "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
                        "spacecraft_dv_ms": round(item["spacecraft_dv_ms"], 1),
                        "propellant_used_kg": round(item["propellant_used_kg"], 2),
                        "min_lunar_alt_km": round(tr["min_r_moon_km"] - R_MOON, 2),
                        "min_earth_alt_km": round(tr["min_r_earth_km"] - R_EARTH, 2),
                        "mass_initial_kg": im["sc"]["initial_mass_kg"],
                        "mass_final_kg": item["final_mass_kg"],
                    },
                    "benchmarks": [], "maneuvers": burns, "phases": tr["phases"],
                    "references": im["refs"],
                    "hpop_model": {
                        "ephemeris": "JPL DE440s (EME2000/ICRF)",
                        "earth_gravity": "EGM96 8×8 (Pines 非奇异球谐)",
                        "moon_gravity": "LP165P/GRAIL 8×8 (Pines 非奇异球谐)",
                        "third_bodies": "太阳、月球、金星、火星、木星、土星",
                        "non_gravitational": "双锥形本影/半影太阳光压 + US76 大气阻力 (<1000 km) + 地球 1PN 相对论",
                        "integrator": "SciPy DOP853 (7D 变质量有限推力)",
                    },
                    "trajectory": tr["series"], "branches": branches,
                }
                (MISSIONS_OUT / f"{mid}.json").write_text(
                    json.dumps(intl_pkg, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
                )
                catalog.append({
                    "mission_id": mid, "category": im["category"], "category_cn": im["category_cn"],
                    "name_cn": item["name_cn"], "name_en": item["name_en"],
                    "agency": im["agency"], "year": im["year"], "launch_utc": item["launch_utc"],
                    "orbit_type_cn": im["orbit_cn"], "tof_days": item["total_tof_days"],
                    "total_dv_ms": round(item["spacecraft_dv_ms"], 1),
                    "phase_count": len(tr["phases"]), "converged": bool(item["converged"]),
                })
                print(f"  [OK] {mid} ({item['name_cn']}): {tr['sampled_count']} pts, {len(tr['phases'])} phases, {len(burns)} burns")

        # --- Part H: Mars Exploration Missions (Tianwen-1) ---
        catalog.extend(build_mars_packages(ephem, traj_dir))

        # --- Part H2: Danuri (KPLO) BLT Lunar Mission ---
        catalog.extend(build_danuri_package(ephem, traj_dir))

        # --- Part H3: Chandrayaan-1 (ISRO 2008) Multi-Apogee Raising Lunar Mission ---
        catalog.extend(build_chandrayaan1_package(ephem, traj_dir))

        # --- Part I: Outer Planet & Interstellar Missions (Voyager 1 & 2) ---
        catalog.extend(build_voyager_packages(ephem, traj_dir))

        # --- Part J: Small-Body Exploration Missions (DART, Hera, OSIRIS-REx, Stardust, Rosetta, Lucy) ---
        catalog.extend(build_small_body_packages(ephem, traj_dir))

        # --- Part K: Inner-Planet Exploration Missions (Mercury & Venus Wave 1) ---
        catalog.extend(build_inner_planet_packages(ephem, traj_dir))

        catalog_payload = {
            "generated_by": "webui/build_data.py",
            "textures": tex_status,
            "mission_count": len(catalog),
            "missions": catalog,
        }
        (DATA_OUT / "catalog.json").write_text(
            json.dumps(catalog_payload, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        print(f"\nDone! Built {len(catalog)} missions -> {DATA_OUT}")
    finally:
        ephem.close()


if __name__ == "__main__":
    if "--only-chandrayaan1" in sys.argv:
        DATA_OUT.mkdir(parents=True, exist_ok=True)
        MISSIONS_OUT.mkdir(parents=True, exist_ok=True)
        ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
        try:
            cat_path = DATA_OUT / "catalog.json"
            prev = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {}
            catalog = [m for m in prev.get("missions", []) if m.get("mission_id") != "CHANDRAYAAN_1"]
            catalog.extend(build_chandrayaan1_package(ephem, HPOP_ROOT / "outputs" / "trajectories"))
            prev["mission_count"] = len(catalog)
            prev["missions"] = catalog
            cat_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
            print(f"\nDone (--only-chandrayaan1)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
        finally:
            ephem.close()
    elif "--only-danuri" in sys.argv:
        DATA_OUT.mkdir(parents=True, exist_ok=True)
        MISSIONS_OUT.mkdir(parents=True, exist_ok=True)
        ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
        try:
            cat_path = DATA_OUT / "catalog.json"
            prev = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {}
            catalog = [m for m in prev.get("missions", []) if m.get("mission_id") != "DANURI"]
            catalog.extend(build_danuri_package(ephem, HPOP_ROOT / "outputs" / "trajectories"))
            prev["mission_count"] = len(catalog)
            prev["missions"] = catalog
            cat_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
            print(f"\nDone (--only-danuri)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
        finally:
            ephem.close()
    elif "--only-voyager" in sys.argv:
        DATA_OUT.mkdir(parents=True, exist_ok=True)
        MISSIONS_OUT.mkdir(parents=True, exist_ok=True)
        only_ids = {a for a in sys.argv[1:] if not a.startswith("-")} or None
        ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
        try:
            cat_path = DATA_OUT / "catalog.json"
            prev = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {}
            if only_ids:
                catalog = [m for m in prev.get("missions", []) if m.get("mission_id") not in only_ids]
            else:
                catalog = [m for m in prev.get("missions", []) if m.get("category") != "outer" and m.get("domain") != "outer"]
            catalog.extend(build_voyager_packages(ephem, HPOP_ROOT / "outputs" / "trajectories", only_ids=only_ids))
            prev["mission_count"] = len(catalog)
            prev["missions"] = catalog
            cat_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
            print(f"\nDone (--only-voyager)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
        finally:
            ephem.close()
    elif "--only-small-bodies" in sys.argv:
        DATA_OUT.mkdir(parents=True, exist_ok=True)
        MISSIONS_OUT.mkdir(parents=True, exist_ok=True)
        only_ids = {a for a in sys.argv[1:] if not a.startswith("-")} or None
        ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
        try:
            cat_path = DATA_OUT / "catalog.json"
            prev = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {}
            if only_ids:
                catalog = [m for m in prev.get("missions", []) if m.get("mission_id") not in only_ids]
            else:
                catalog = [m for m in prev.get("missions", []) if m.get("category") != "small_body"]
            catalog.extend(build_small_body_packages(ephem, HPOP_ROOT / "outputs" / "trajectories", only_ids=only_ids))
            prev["mission_count"] = len(catalog)
            prev["missions"] = catalog
            cat_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
            print(f"\nDone (--only-small-bodies)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
        finally:
            ephem.close()
    elif "--only-inner" in sys.argv:
        DATA_OUT.mkdir(parents=True, exist_ok=True)
        MISSIONS_OUT.mkdir(parents=True, exist_ok=True)
        ensure_mercury_texture()
        ensure_venus_texture()
        only_ids = {a for a in sys.argv[1:] if not a.startswith("-")} or None
        ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
        try:
            cat_path = DATA_OUT / "catalog.json"
            prev = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {}
            if only_ids:
                catalog = [m for m in prev.get("missions", []) if m.get("mission_id") not in only_ids]
            else:
                catalog = [m for m in prev.get("missions", []) if m.get("domain") != "inner" and m.get("category") not in ("mercury", "venus")]
            catalog.extend(build_inner_planet_packages(ephem, HPOP_ROOT / "outputs" / "trajectories", only_ids=only_ids))
            prev["mission_count"] = len(catalog)
            prev["missions"] = catalog
            cat_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
            print(f"\nDone (--only-inner)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
        finally:
            ephem.close()
    elif "--only-waves" in sys.argv:
        DATA_OUT.mkdir(parents=True, exist_ok=True)
        MISSIONS_OUT.mkdir(parents=True, exist_ok=True)
        only_ids = {a for a in sys.argv[1:] if not a.startswith("-")} or None
        ephem = DE440Ephemeris(HPOP_ROOT / "data" / "ephemeris" / "de440s.bsp")
        try:
            cat_path = DATA_OUT / "catalog.json"
            prev = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {}
            wave_items = build_wave_packages(ephem, HPOP_ROOT / "outputs" / "trajectories", only_ids=only_ids)
            wave_ids = {m["mission_id"] for m in wave_items}
            catalog = [m for m in prev.get("missions", []) if m.get("mission_id") not in wave_ids]
            catalog.extend(wave_items)
            prev["mission_count"] = len(catalog)
            prev["missions"] = catalog
            cat_path.write_text(json.dumps(prev, ensure_ascii=False, indent=2), encoding="utf-8")
            print(f"\nDone (--only-waves)! Catalog now has {len(catalog)} missions -> {DATA_OUT}")
        finally:
            ephem.close()
    else:
        build_all(only_mars="--only-mars" in sys.argv)
