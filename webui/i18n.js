// ASTRAEA (星槎纪年) — Bilingual i18n module (zh-CN / en-US)
import { MISSION_DESC_EN, translateDataStringToEn } from "./i18n_data_en.js?v=9";

const STORAGE_KEY = "astraea_lang";

function detectInitialLang() {
  try {
    const params = new URLSearchParams(window.location.search);
    const q = (params.get("lang") || "").toLowerCase();
    if (q === "en" || q === "en-us") return "en";
    if (q === "zh" || q === "zh-cn") return "zh";
    const saved = localStorage.getItem(STORAGE_KEY);
    if (saved === "en" || saved === "zh") return saved;
  } catch {
    // Ignore storage/URL errors in restricted contexts
  }
  return "zh";
}

let currentLang = detectInitialLang();

export function getLang() {
  return currentLang;
}

export function setLang(lang) {
  const next = lang === "en" ? "en" : "zh";
  currentLang = next;
  try {
    localStorage.setItem(STORAGE_KEY, next);
  } catch {
    // Ignore storage errors
  }
  document.documentElement.lang = next === "en" ? "en" : "zh-CN";
  document.title = t("doc_title");
  document.querySelectorAll("#lang-switcher .lang-btn").forEach((btn) => {
    const active = btn.dataset.lang === next;
    btn.classList.toggle("active", active);
    btn.setAttribute("aria-pressed", String(active));
  });
  return next;
}

const DICT = {
  zh: {
    doc_title: "ASTRAEA · 星槎纪年 — 人类地外航天任务高精度 3D 轨道重构图谱",
    brand_title: "ASTRAEA · 星槎纪年",
    brand_sub: "人类地外航天任务高精度轨道重构图谱 (HPOP 3D Atlas)",
    tab_home: "序章",
    tab_chronicle: "探索纪年",
    tab_3d: "深空图谱",
    opening_kicker: "ASTRAEA",
    opening_title: "星槎纪年",
    opening_line: "越过月球，回望故乡。",
    opening_action: "开启征途",
    replay: "回放轨道",
    prev_story: "上一个任务",
    next_story: "下一个任务",
    atlas_settings: "参考系与视角",
    webgl_unavailable: "当前浏览器无法启动 WebGL 2。请启用硬件加速或切换浏览器，仍可浏览任务档案。",
    tab_dossier: "任务档案",
    loading_short: "加载中...",
    sidebar_title: "已重构任务库",
    filter_all: "全部",
    filter_china_lunar: "中国探月",
    filter_apollo_lunar: "阿波罗",
    filter_us_lunar: "美国探月",
    filter_ussr_lunar: "苏联探月",
    filter_intl_lunar: "国际探月",
    filter_artemis_cislunar: "深空 / NRHO",
    filter_mercury: "水星探测",
    filter_venus: "金星探测",
    filter_mars: "火星探测",
    filter_outer: "外行星 / 星际",
    filter_small_body: "小天体探测",
    filter_solar_helio: "太阳 / 深空天文台",
    search_placeholder: "搜索任务名 / 年份 / 轨道...",

    hud_frame: "轨道参考系",
    frame_eme2000: "地心 EME2000",
    frame_eme2000_title: "地心惯性系 EME2000/ICRF",
    frame_lci: "月心 LCI",
    frame_lci_title: "月心惯性系 LCI",
    frame_synodic: "地月旋转系",
    frame_synodic_title: "地月旋转会合系",
    frame_se_synodic: "日地旋转系",
    frame_se_synodic_title: "日地旋转会合系 (Sun-Earth L1/L2)",
    frame_helio: "日心 ICRF",
    frame_helio_title: "日心惯性系 ICRF (行星际转移)",
    frame_mci: "火心 MCI",
    frame_mci_title: "火心惯性系 MCI (环火轨道)",
    frame_meci: "水星心 MeCI",
    frame_meci_title: "水星心惯性系 MeCI (环水星轨道)",
    frame_vci: "金星心 VCI",
    frame_vci_title: "金星心惯性系 VCI (环金星轨道)",

    hud_branch: "航天器分支",
    hud_cam_scale: "视角聚焦与天体尺度",
    cam_overview: "全景",
    cam_sun: "太阳",
    cam_earth: "地球",
    cam_moon: "月球",
    cam_mercury: "水星",
    cam_venus: "金星",
    cam_mars: "火星",
    cam_jupiter: "木星",
    cam_saturn: "土星",
    cam_uranus: "天王星",
    cam_neptune: "海王星",
    cam_sc: "追踪探测器",
    scale_true: "1:1 真实尺度",
    scale_visual: "全景放大",
    btn_burns: "点火点",
    btn_atmo: "行星大气层",
    btn_atmo_title: "开关行星大气层（散射光晕与云层）",
    btn_grid: "参考网格",
    btn_grid_title: "开关参考平面极坐标网格 (G)",
    btn_phase_panel: "分段列表",
    btn_phase_panel_title: "一键切换显示或隐藏左下角任务分段轨道面板",
    btn_zen_title: "纯净 3D 影院模式 (C)",
    btn_zen_exit: "退出纯净模式 (C / ESC)",
    btn_prev_burn_title: "跳至上一次轨道机动",
    btn_next_burn_title: "跳至下一次轨道机动",

    btn_open_dossier: "任务档案 ↗",
    telem_utc: "当前历元 (UTC)",
    telem_phase: "任务阶段",
    telem_rearth_lunar: "距地心 / 距地表",
    telem_rmoon_lunar: "距月心 / 距月面",
    telem_vel_lunar: "速度 (ECI / LCI)",
    telem_rearth_mars: "距日心 / 距地心",
    telem_rmoon_mars: "距火心 / 距火面",
    telem_vel_mars: "速度 (HELIO / MCI)",
    telem_rearth_mercury: "距日心 / 距地心",
    telem_rmoon_mercury: "距水星心 / 距表面",
    telem_vel_mercury: "速度 (HELIO / MeCI)",
    telem_rearth_venus: "距日心 / 距地心",
    telem_rmoon_venus: "距金星心 / 距表面",
    telem_vel_venus: "速度 (HELIO / VCI)",
    telem_rearth_outer: "距日心 / 距地心",
    telem_rmoon_outer: "最近巨行星距",
    telem_vel_outer: "日心速度 (HELIO)",
    telem_mass: "瞬时质量",

    phase_panel_title: "任务分段轨道（点击跳转 / 勾选显隐）",
    phase_show_all: "全显",
    phase_hide: "隐藏",
    phase_hide_title: "隐藏任务分段轨道面板",
    play_title: "播放 / 暂停",
    speed_label: "倍速",
    speed_title: "物理时间等速播放基准：1× = 1 天/秒",
    speed_realtime: "实时 (1s/s)",
    lightbox_aria: "航天器高清大图",
    lightbox_close: "关闭 (ESC)",

    unit_phases: "段",
    tt_engine: "发动机：",
    tt_duration: "时长",
    tt_prop: "耗油",
    tl_phase_switch: "阶段切换：",
    tl_sep_prefix: "分离:",
    tl_sep_event: "分离事件：",

    dossier_pass: "HPOP 收敛 PASS",
    dossier_check: "HPOP CHECK",
    dossier_back_3d: "▷ 回放轨道",
    meta_agency: "机构：",
    meta_lv: "运载火箭：",
    meta_site: "发射场：",
    meta_launch: "发射历元：",
    sc_img_tag_default: "航天器构型",
    sc_zoom_title: "点击放大查看航天器高清图",
    sc_zoom_btn: "🔍 放大",

    kpi_tof: "重构总飞行时长 (TOF)",
    kpi_tof_sub: "{n} 个连续任务分段",
    kpi_dv: "总速度增量 (Total Δv)",
    kpi_dv_sub: "航天器 Δv {v} m/s",
    kpi_prop: "推进剂总消耗",
    kpi_prop_sub: "7D 变质量有限推力积分",
    kpi_min_alt_mars: "最小近火面高度",
    kpi_min_alt_mercury: "最小近水星面高度",
    kpi_min_alt_venus: "最小近金星面高度",
    kpi_min_alt_lunar: "最小近月面高度",
    kpi_outer_dist: "2026 年末日心距",
    kpi_min_lunar_fallback: "最小距月面 {v} km",
    kpi_mars_sci_fallback: "火星科学使命轨",

    card_sc_params: "航天器工程参数与质量剖面",
    kv_init_mass: "初始 / 发射入轨质量",
    kv_dry_mass: "结构干重 / 再入舱质量",
    kv_csm_lm_mass: "LOI 前组合体质量 (CSM+LM)",
    kv_csm_tei_mass: "TEI / PC+2 前质量",
    kv_main_prop: "主推进系统",
    kv_thrust_isp: "主发动机推力 / 比冲",
    kv_cr_cd: "光压反射系数 Cr / 阻力系数 Cd",
    kv_cr_cd_note: "（工程典型值）",

    card_hpop: "统一 HPOP 高精度动力学配置",
    hpop_ephem: "精密星历源",
    hpop_earth_g: "地球非球形引力",
    hpop_mars_g: "火星非球形引力",
    hpop_mercury_g: "水星非球形引力",
    hpop_venus_g: "金星非球形引力",
    hpop_moon_g: "月球非球形引力",
    hpop_third: "多体三体摄动",
    hpop_nongrav: "非保守力与相对论",
    hpop_integ: "数值积分与机动",

    card_charts: "轨道飞行剖面曲线（真实 HPOP 仿真时序）",
    chart_dist_mars: "火心距 (km) / 日心距 (AU) 剖面",
    chart_dist_mercury: "水星心距 (km) / 日心距 (AU) 剖面",
    chart_dist_venus: "金星心距 (km) / 日心距 (AU) 剖面",
    chart_dist_outer: "日心距 (AU) 演化剖面",
    chart_alt_outer: "最近巨行星距 (AU) 演化剖面",
    chart_dist_lunar: "地心距 / 月心距剖面",
    chart_vel_mars: "日心惯性速度 / 火心惯性速度",
    chart_vel_mercury: "日心惯性速度 / 水星心惯性速度",
    chart_vel_venus: "日心惯性速度 / 金星心惯性速度",
    chart_vel_outer: "日心惯性速度 (km/s)",
    chart_vel_lunar: "地心惯性速度 / 月心惯性速度",
    chart_mass: "航天器变质量消耗曲线",

    card_benchmarks: "历史真实飞行数据 vs HPOP 重构对照",
    th_metric: "关键工程指标",
    th_hist: "历史飞行参考值",
    th_recon: "HPOP 重构结果",

    card_maneuvers: "有限推力轨道机动序列明细 ({n} 次)",
    th_mv_name: "机动名称",
    th_mv_engine: "发动机",
    th_mv_utc: "点火 UTC",
    th_mv_dur: "时长 (s)",
    th_mv_dv: "Δv (m/s)",
    th_mv_gloss: "重力损失 (m/s)",
    th_mv_prop: "消耗推进剂 (kg)",
    mv_empty: "无独立机动记录（纯滑行/自由返回或运载直接入轨）",

    card_phases: "任务轨道分段工程统计 ({n} 段)",
    th_ph_name: "分段",
    th_ph_start: "起始 UTC",
    th_ph_end: "结束 UTC",
    th_ph_dur: "时长 (h)",
    th_ph_rearth: "地心距范围 (km)",
    th_ph_rmoon: "月心距范围 (km)",
    th_ph_rmars: "火心距范围 (km)",
    th_ph_rmercury: "水星心距范围 (km)",
    th_ph_rvenus: "金星心距范围 (km)",
    th_ph_rsun: "日心距范围 (AU)",
    th_ph_mass: "质量变化 (kg)",

    card_refs: "权威文献与工程数据源",

    loading_mission: "正在加载任务",
    loading_sub: "正在读取高精度 HPOP 轨道数据包...",
    loading_badge: "正在加载轨道数据包...",
    err_title: "任务数据加载失败",
    err_retry: "重试加载",
    err_desc: "无法加载或解析",
    init_err_badge: "数据加载失败，请先运行 webui/build_data.py",
    sidebar_toggle_title: "搜索任务 (B)",
    shortcuts_btn_title: "键盘快捷键 (?)",
    shortcuts_title: "键盘快捷键",
    sc_play_pause: "播放 / 暂停",
    sc_step_time: "快退 / 快进时间轴 (Shift 微调)",
    sc_cam_focus: "视角聚焦 (全景 / 地球 / 目标 / 追踪)",
    sc_cycle_frame: "切换轨道参考系",
    sc_toggle_scale: "切换 1:1 真实 / 全景尺度",
    sc_toggle_view: "切换 3D 视图 / 任务数据页",
    sc_toggle_sidebar: "折叠 / 展开左侧任务库",
    sc_toggle_phases: "显示 / 隐藏任务分段面板",
    sc_toggle_grid: "开关参考平面网格",
    sc_toggle_zen: "切换纯净 3D 影院模式",
    sc_prev_next_mission: "上一个 / 下一个任务",
    empty_missions: "未找到匹配的任务",
    reset_filters: "重置筛选",
    tt_click_jump: "点击跳转至该点火时刻",
    loading_3d_label: "正在加载高精度 HPOP 轨道...",
    meta_orbit_type: "轨道构型：",
    kpi_final_mass: "末段剩余质量",
    kpi_margin_sub: "较干重余量 +{v} kg",
    kpi_dry_ref_sub: "标称干重 {v} kg",
    kpi_peak_vel: "峰值速度与点火统计",
    kpi_burn_summary: "{n} 次点火 · 累计 {dur} s",
    kpi_prop_frac: "推进剂质量比 {pct}%",
    kpi_gloss_sub: "含重力损失 {g} m/s",
    kv_area_amr: "等效截面积 / 初始面质比",
    kv_tcm_prop: "姿轨控 / 修正发动机",
    kv_init_accel: "初始推重加速度 / 有效排气速度",
    kv_burn_totals: "累计点火时长 / 总重力损失",
    kv_traj_span: "仿真时间窗 / 采样点数",
    mass_budget_title: "全任务质量预算构成",
    mb_dry: "结构干重",
    mb_prop: "消耗推进剂",
    mb_margin: "剩余推进剂余量",
    mb_staged: "分级抛离/分离质量",
    card_branches: "多航天器与任务分支 ({n} 支)",
    branch_primary_tag: "主轨",
    branch_sub_tag: "分支",
    branch_view_3d: "在 3D 中查看 →",
    chart_alt_mars: "距火星表面高度剖面 (h_Mars)",
    chart_alt_mercury: "距水星表面高度剖面 (h_Mercury)",
    chart_alt_venus: "距金星表面高度剖面 (h_Venus)",
    chart_alt_lunar: "距月球表面高度剖面 (h_Moon)",
    chart_dv_bar: "各次有限推力机动 Δv 与重力损失分解",
    phase_timeline_title: "任务阶段时间占比分布（点击跳转至 3D 对应时刻）",
    btn_jump_3d: "3D 定位",
    th_action: "定位",
    mars_edl_label: "直接进入着陆 (EDL)",
    skip_to_main: "跳至主内容",
    aria_view_tabs: "视图切换",
    aria_filter_group: "任务分类筛选",
    aria_canvas_3d: "3D 轨道可视化画布",
    aria_time_scrubber: "任务时间轴",
  },

  en: {
    doc_title: "ASTRAEA — Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas",
    brand_title: "ASTRAEA",
    brand_sub: "Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas",
    tab_home: "Prologue",
    tab_chronicle: "Chronicle",
    tab_3d: "Atlas",
    opening_kicker: "星槎纪年",
    opening_title: "ASTRAEA",
    opening_line: "Beyond the Moon, looking home.",
    opening_action: "Begin the journey",
    replay: "Replay orbit",
    prev_story: "Previous mission",
    next_story: "Next mission",
    atlas_settings: "Frame & camera",
    webgl_unavailable: "WebGL 2 unavailable. Enable hardware acceleration or try another browser. Mission records remain available.",
    tab_dossier: "Dossier",
    loading_short: "Loading...",
    sidebar_title: "Mission Atlas",
    filter_all: "All",
    filter_china_lunar: "China Lunar",
    filter_apollo_lunar: "Apollo",
    filter_us_lunar: "US Lunar",
    filter_ussr_lunar: "Soviet Lunar",
    filter_intl_lunar: "Intl Lunar",
    filter_artemis_cislunar: "Cislunar / NRHO",
    filter_mercury: "Mercury",
    filter_venus: "Venus",
    filter_mars: "Mars",
    filter_outer: "Outer / Interstellar",
    filter_small_body: "Small Bodies",
    filter_solar_helio: "Solar / Deep-Space",
    search_placeholder: "Search mission / year / orbit...",

    hud_frame: "Reference Frame",
    frame_eme2000: "Earth EME2000",
    frame_eme2000_title: "Geocentric Inertial Frame EME2000 / ICRF",
    frame_lci: "Moon LCI",
    frame_lci_title: "Lunar-Centered Inertial Frame (LCI)",
    frame_synodic: "E-M Synodic",
    frame_synodic_title: "Earth-Moon Rotating Synodic Frame",
    frame_se_synodic: "S-E Synodic",
    frame_se_synodic_title: "Sun-Earth Rotating Synodic Frame (L1/L2)",
    frame_helio: "Helio ICRF",
    frame_helio_title: "Heliocentric Inertial Frame ICRF (Interplanetary)",
    frame_mci: "Mars MCI",
    frame_mci_title: "Mars-Centered Inertial Frame (MCI)",
    frame_meci: "Mercury MeCI",
    frame_meci_title: "Mercury-Centered Inertial Frame (MeCI)",
    frame_vci: "Venus VCI",
    frame_vci_title: "Venus-Centered Inertial Frame (VCI)",

    hud_branch: "Spacecraft Branch",
    hud_cam_scale: "Camera Focus & Body Scale",
    cam_overview: "Overview",
    cam_sun: "Sun",
    cam_earth: "Earth",
    cam_moon: "Moon",
    cam_mercury: "Mercury",
    cam_venus: "Venus",
    cam_mars: "Mars",
    cam_jupiter: "Jupiter",
    cam_saturn: "Saturn",
    cam_uranus: "Uranus",
    cam_neptune: "Neptune",
    cam_sc: "Track SC",
    scale_true: "1:1 True Scale",
    scale_visual: "Visual Scale",
    btn_burns: "Burns",
    btn_atmo: "Atmosphere",
    btn_atmo_title: "Toggle planetary atmosphere (Rayleigh halo & clouds)",
    btn_grid: "Grid",
    btn_grid_title: "Toggle reference polar grid (G)",
    btn_phase_panel: "Phases",
    btn_phase_panel_title: "Toggle bottom-left mission phase legend panel",
    btn_zen_title: "Cinema 3D mode (C)",
    btn_zen_exit: "Exit Cinema Mode (C / ESC)",
    btn_prev_burn_title: "Jump to previous maneuver",
    btn_next_burn_title: "Jump to next maneuver",

    btn_open_dossier: "Open Dossier →",
    telem_utc: "Epoch (UTC)",
    telem_phase: "Mission Phase",
    telem_rearth_lunar: "Earth Dist / Alt",
    telem_rmoon_lunar: "Moon Dist / Alt",
    telem_vel_lunar: "Velocity (ECI / LCI)",
    telem_rearth_mars: "Sun / Earth Dist",
    telem_rmoon_mars: "Mars Dist / Alt",
    telem_vel_mars: "Velocity (HELIO / MCI)",
    telem_rearth_mercury: "Sun / Earth Dist",
    telem_rmoon_mercury: "Mercury Dist / Alt",
    telem_vel_mercury: "Velocity (HELIO / MeCI)",
    telem_rearth_venus: "Sun / Earth Dist",
    telem_rmoon_venus: "Venus Dist / Alt",
    telem_vel_venus: "Velocity (HELIO / VCI)",
    telem_rearth_outer: "Sun / Earth Dist",
    telem_rmoon_outer: "Nearest Giant Planet",
    telem_vel_outer: "Helio Speed (HELIO)",
    telem_mass: "Instant Mass",

    phase_panel_title: "Mission Phases (Click to Jump / Toggle)",
    phase_show_all: "Show All",
    phase_hide: "Hide",
    phase_hide_title: "Hide mission phase legend panel",
    play_title: "Play / Pause",
    speed_label: "Speed",
    speed_title: "Physical time rate: 1× = 1 mission day / second",
    speed_realtime: "Real-time (1s/s)",
    lightbox_aria: "Spacecraft High-Res Image",
    lightbox_close: "Close (ESC)",

    unit_phases: "phases",
    tt_engine: "Engine: ",
    tt_duration: "Duration",
    tt_prop: "Propellant",
    tl_phase_switch: "Phase: ",
    tl_sep_prefix: "Sep:",
    tl_sep_event: "Separation: ",

    dossier_pass: "HPOP CONVERGED PASS",
    dossier_check: "HPOP CHECK",
    dossier_back_3d: "▷ Replay orbit",
    meta_agency: "Agency: ",
    meta_lv: "Launch Vehicle: ",
    meta_site: "Launch Site: ",
    meta_launch: "Launch Epoch: ",
    sc_img_tag_default: "Spacecraft",
    sc_zoom_title: "Click to view full-resolution spacecraft image",
    sc_zoom_btn: "🔍 Zoom",

    kpi_tof: "Reconstructed Flight Time (TOF)",
    kpi_tof_sub: "{n} continuous mission phases",
    kpi_dv: "Total Delta-v (Total Δv)",
    kpi_dv_sub: "Spacecraft Δv {v} m/s",
    kpi_prop: "Total Propellant Consumed",
    kpi_prop_sub: "7D variable-mass finite-burn integration",
    kpi_min_alt_mars: "Min Mars Surface Altitude",
    kpi_min_alt_mercury: "Min Mercury Surface Altitude",
    kpi_min_alt_venus: "Min Venus Surface Altitude",
    kpi_min_alt_lunar: "Min Lunar Surface Altitude",
    kpi_outer_dist: "2026 Helio Distance",
    kpi_min_lunar_fallback: "Min lunar alt {v} km",
    kpi_mars_sci_fallback: "Mars Science Orbit",

    card_sc_params: "Spacecraft Parameters & Mass Profile",
    kv_init_mass: "Initial / Injection Wet Mass",
    kv_dry_mass: "Dry / Re-entry Capsule Mass",
    kv_csm_lm_mass: "Pre-LOI Stack Mass (CSM+LM)",
    kv_csm_tei_mass: "Pre-TEI / PC+2 Mass",
    kv_main_prop: "Main Propulsion System",
    kv_thrust_isp: "Main Thrust / Specific Impulse",
    kv_cr_cd: "SRP Cr / Drag Cd",
    kv_cr_cd_note: " (typical engineering estimate)",

    card_hpop: "Unified HPOP High-Precision Dynamics",
    hpop_ephem: "Precision Ephemeris",
    hpop_earth_g: "Earth Gravity Field",
    hpop_mars_g: "Mars Gravity Field",
    hpop_mercury_g: "Mercury Gravity Field",
    hpop_venus_g: "Venus Gravity Field",
    hpop_moon_g: "Lunar Gravity Field",
    hpop_third: "Third-Body Perturbations",
    hpop_nongrav: "Non-Gravitational & Relativity",
    hpop_integ: "Integrator & Finite Burns",

    card_charts: "Flight Profile Telemetry (True HPOP Time-Series)",
    chart_dist_mars: "Mars Dist (km) / Helio Dist (AU)",
    chart_dist_mercury: "Mercury Dist (km) / Helio Dist (AU)",
    chart_dist_venus: "Venus Dist (km) / Helio Dist (AU)",
    chart_dist_outer: "Heliocentric Distance (AU)",
    chart_alt_outer: "Nearest Giant Planet Distance (AU)",
    chart_dist_lunar: "Earth / Lunar Distance Profile",
    chart_vel_mars: "Heliocentric / Mars-Centered Inertial Velocity",
    chart_vel_mercury: "Heliocentric / Mercury-Centered Inertial Velocity",
    chart_vel_venus: "Heliocentric / Venus-Centered Inertial Velocity",
    chart_vel_outer: "Heliocentric Inertial Speed (km/s)",
    chart_vel_lunar: "Earth-Centered / Lunar-Centered Inertial Velocity",
    chart_mass: "Spacecraft Variable-Mass Depletion Curve",

    card_benchmarks: "Flight Ephemeris / Historical Benchmark vs HPOP",
    th_metric: "Engineering Metric",
    th_hist: "Flight / Historical Reference",
    th_recon: "HPOP Reconstructed",

    card_maneuvers: "Finite-Burn Maneuver Sequence ({n})",
    th_mv_name: "Maneuver",
    th_mv_engine: "Engine",
    th_mv_utc: "Ignition UTC",
    th_mv_dur: "Duration (s)",
    th_mv_dv: "Δv (m/s)",
    th_mv_gloss: "Gravity Loss (m/s)",
    th_mv_prop: "Propellant (kg)",
    mv_empty: "No independent spacecraft burns (ballistic / free-return or direct launch injection)",

    card_phases: "Mission Phase Engineering Statistics ({n})",
    th_ph_name: "Phase",
    th_ph_start: "Start UTC",
    th_ph_end: "End UTC",
    th_ph_dur: "Duration (h)",
    th_ph_rearth: "Earth Dist Range (km)",
    th_ph_rmoon: "Moon Dist Range (km)",
    th_ph_rmars: "Mars Dist Range (km)",
    th_ph_rmercury: "Mercury Dist Range (km)",
    th_ph_rvenus: "Venus Dist Range (km)",
    th_ph_rsun: "Sun Dist Range (AU)",
    th_ph_mass: "Mass Change (kg)",

    card_refs: "Authoritative References & Data Sources",

    loading_mission: "Loading Mission",
    loading_sub: "Loading high-precision HPOP trajectory package...",
    loading_badge: "Loading trajectory package...",
    err_title: "Failed to Load Mission",
    err_retry: "Retry",
    err_desc: "Unable to load or parse",
    init_err_badge: "Data load failed — run webui/build_data.py first",
    sidebar_toggle_title: "Search missions (B)",
    shortcuts_btn_title: "Keyboard shortcuts (?)",
    shortcuts_title: "Keyboard Shortcuts",
    sc_play_pause: "Play / Pause",
    sc_step_time: "Step timeline (Shift for fine)",
    sc_cam_focus: "Camera focus (Overview / Earth / Target / Track)",
    sc_cycle_frame: "Cycle reference frame",
    sc_toggle_scale: "Toggle 1:1 true / visual scale",
    sc_toggle_view: "Toggle 3D View / Mission Dossier",
    sc_toggle_sidebar: "Toggle mission sidebar",
    sc_toggle_phases: "Toggle mission phase legend",
    sc_toggle_grid: "Toggle reference polar grid",
    sc_toggle_zen: "Toggle Cinema 3D mode",
    sc_prev_next_mission: "Previous / next mission",
    empty_missions: "No matching missions found",
    reset_filters: "Reset Filters",
    tt_click_jump: "Click to jump to ignition epoch",
    loading_3d_label: "Loading HPOP trajectory...",
    meta_orbit_type: "Orbit Regime: ",
    kpi_final_mass: "Final Residual Mass",
    kpi_margin_sub: "+{v} kg margin over dry mass",
    kpi_dry_ref_sub: "Nominal dry mass {v} kg",
    kpi_peak_vel: "Peak Velocity & Burns",
    kpi_burn_summary: "{n} burns · {dur} s total",
    kpi_prop_frac: "Propellant fraction {pct}%",
    kpi_gloss_sub: "Incl. {g} m/s gravity loss",
    kv_area_amr: "Cross-Section / Initial A/m",
    kv_tcm_prop: "Auxiliary / TCM Thruster",
    kv_init_accel: "Initial Accel / Exhaust Vel (ve)",
    kv_burn_totals: "Total Burn Time / Gravity Loss",
    kv_traj_span: "Simulated Span / Samples",
    mass_budget_title: "Mission Mass Budget Breakdown",
    mb_dry: "Dry Mass",
    mb_prop: "Propellant Used",
    mb_margin: "Propellant Margin",
    mb_staged: "Staged / Separated Mass",
    card_branches: "Multi-Spacecraft & Mission Branches ({n})",
    branch_primary_tag: "Primary",
    branch_sub_tag: "Branch",
    branch_view_3d: "View in 3D →",
    chart_alt_mars: "Mars Surface Altitude Profile (h_Mars)",
    chart_alt_mercury: "Mercury Surface Altitude Profile (h_Mercury)",
    chart_alt_venus: "Venus Surface Altitude Profile (h_Venus)",
    chart_alt_lunar: "Lunar Surface Altitude Profile (h_Moon)",
    chart_dv_bar: "Finite-Burn Δv & Gravity Loss Breakdown",
    phase_timeline_title: "Mission Phase Duration Distribution (Click to Jump in 3D)",
    btn_jump_3d: "3D Jump",
    th_action: "3D",
    mars_edl_label: "Direct Atmospheric Entry (EDL)",
    skip_to_main: "Skip to main content",
    aria_view_tabs: "View switcher",
    aria_filter_group: "Mission category filters",
    aria_canvas_3d: "3D orbital visualization canvas",
    aria_time_scrubber: "Mission timeline scrubber",
  },
};

export function t(key, vars = null) {
  const table = DICT[currentLang] || DICT.zh;
  let str = table[key] ?? DICT.zh[key] ?? key;
  if (vars) {
    for (const [k, v] of Object.entries(vars)) {
      str = str.replaceAll(`{${k}}`, String(v));
    }
  }
  return str;
}

export function pick(obj, cnKey, enKey, fallback = "") {
  if (!obj) return fallback;
  if (currentLang === "en") {
    return obj[enKey] || obj[cnKey] || fallback;
  }
  return obj[cnKey] || obj[enKey] || fallback;
}

export function localizeDataText(raw) {
  if (raw === null || raw === undefined) return "";
  const str = String(raw);
  if (currentLang !== "en") return str;
  return translateDataStringToEn(str);
}

export function localizeDescription(mission) {
  if (!mission) return "";
  if (currentLang === "en") {
    return mission.description_en || MISSION_DESC_EN[mission.mission_id] || mission.description_cn || "";
  }
  return mission.description_cn || mission.description_en || "";
}

export function branchDisplayName(mission, branch) {
  const bid = branch?.branch_id || "primary";
  const isEn = currentLang === "en";
  if (bid === "primary") {
    if (isEn) {
      if (branch?.name_en && branch.name_en !== "primary") return branch.name_en;
      return mission?.category === "apollo_lunar" ? "Command & Service Module (CSM)" : "Primary Spacecraft";
    }
    if (branch?.name_cn && branch.name_cn !== "primary") return branch.name_cn;
    return mission?.category === "apollo_lunar" ? "指令服务舱 (CSM)" : "主航天器";
  }
  const mapZh = {
    lm_ops: "登月舱 (LM)",
    pfs1: "子卫星 PFS-1",
    pfs2: "子卫星 PFS-2",
    icube_q: "ICUBE-Q 立方星",
    lander_ascender: "着陆器+上升器",
    dro_b_resonant: "DRO-B 共振星",
    service_module_ext: "服务舱拓展",
    lander_zhurong: "着陆巡视器 / 祝融号",
  };
  const mapEn = {
    lm_ops: "Lunar Module (LM)",
    pfs1: "Subsatellite PFS-1",
    pfs2: "Subsatellite PFS-2",
    icube_q: "ICUBE-Q CubeSat",
    lander_ascender: "Lander + Ascender",
    dro_b_resonant: "DRO-B Resonant",
    service_module_ext: "Service Module Ext.",
    lander_zhurong: "Zhurong Lander / Rover",
  };
  const map = isEn ? mapEn : mapZh;
  if (map[bid]) return map[bid];
  return isEn ? (branch?.name_en || branch?.name_cn || bid) : (branch?.name_cn || branch?.name_en || bid);
}

export function branchShortTag(mission, branch) {
  const bid = branch?.branch_id || "primary";
  const isEn = currentLang === "en";
  if (bid === "primary") {
    if (mission?.category === "apollo_lunar") return "CSM";
    if (mission?.mission_id === "08_DRO_AB") return "DRO-A";
    if (mission?.mission_id === "04_CE5T1") return isEn ? "Returner" : "返回器";
    if (mission?.mission_id === "10_CE6") return isEn ? "Orb+Ret" : "轨返组合体";
    if (mission?.mission_id === "TIANWEN_1") return isEn ? "Orbiter" : "环绕器";
    return isEn ? "Primary" : "主星";
  }
  const mapZh = {
    lm_ops: "LM",
    pfs1: "PFS-1",
    pfs2: "PFS-2",
    icube_q: "ICUBE-Q",
    lander_ascender: "着陆上升器",
    dro_b_resonant: "DRO-B",
    service_module_ext: "服务舱",
    lander_zhurong: "祝融号",
  };
  const mapEn = {
    lm_ops: "LM",
    pfs1: "PFS-1",
    pfs2: "PFS-2",
    icube_q: "ICUBE-Q",
    lander_ascender: "Lander+Asc",
    dro_b_resonant: "DRO-B",
    service_module_ext: "SM Ext",
    lander_zhurong: "Zhurong",
  };
  return (isEn ? mapEn : mapZh)[bid] || bid.toUpperCase();
}

export function applyStaticI18n() {
  document.documentElement.lang = currentLang === "en" ? "en" : "zh-CN";
  document.title = t("doc_title");

  document.querySelectorAll("[data-i18n]").forEach((el) => {
    const key = el.dataset.i18n;
    if (key) el.textContent = t(key);
  });
  document.querySelectorAll("[data-i18n-title]").forEach((el) => {
    const key = el.dataset.i18nTitle;
    if (key) el.title = t(key);
  });
  document.querySelectorAll("[data-i18n-placeholder]").forEach((el) => {
    const key = el.dataset.i18nPlaceholder;
    if (key) el.placeholder = t(key);
  });
  document.querySelectorAll("[data-i18n-aria]").forEach((el) => {
    const key = el.dataset.i18nAria;
    if (key) el.setAttribute("aria-label", t(key));
  });

  document.querySelectorAll("#lang-switcher .lang-btn").forEach((btn) => {
    const active = btn.dataset.lang === currentLang;
    btn.classList.toggle("active", active);
    btn.setAttribute("aria-pressed", String(active));
  });
}
