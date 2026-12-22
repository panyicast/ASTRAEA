# ASTRAEA（星轨志）全面代码审查报告

> **审查日期**：2026-12-22  
> **审查范围**：全仓库源代码与工程基础设施，涵盖 `hpop/src/lunar_hpop/`（核心引擎 + 全部任务模块）、`hpop/tests/`、`hpop/scripts/`、`webui/`（前端 3D/HUD/i18n + 数据管道 + 本地服务）、`.agents/skills/.../audit_trajectory.py`、`.github/workflows/`、`papers/README.md` 与 `MISSIONS_TODO.md`。  
> **核验原则**：所有结论均经源码实读、运行实测或全量 252 任务 JSON 核查确认，零推测性误报。

---

## 1. 基线自动化检查总览

在审查开始前运行了仓库现有全部自动化校验，**基线均处于通过状态**：

| 检查项 | 执行命令 / 范围 | 结果 |
| --- | --- | --- |
| Python 离线单元测试 | `python -m unittest discover -s hpop/tests -v` | **PASS**（17/17，0.147s） |
| 离线核心校验 | `hpop/scripts/verify_core_offline.py` | **PASS**（时间基准 + 5 天体 Pines 引力梯度 `< 1e-8`） |
| 完整 HPOP 物理校验 | `hpop/scripts/verify_hpop.py` | **PASS**（DE440s、二体守恒、可逆性、阴影/大气、5 天体） |
| WebUI 与 TODO 一致性 | `webui/check_consistency.py` | **PASS**（252 目录 / 252 JSON / 601 阶段规则 / 173 档案图） |
| Python 字节码编译 | `python -m compileall -q hpop/src hpop/scripts hpop/tests webui` | **PASS** |
| WebUI 前端 JS 语法 | `node --check`（`app.js` / `astro.js` / `spacecraft.js` / `starfield.js` / `i18n.js` / `i18n_data_en.js`） | **PASS**（6/6） |

### 缺陷分布统计

尽管基线门禁全绿，深度审查仍发现多处**已影响线上 252 任务数据包、3D 渲染效果、本地服务安全或物理数值正确性**的实质性问题：

| 严重级别 | 数量 | 核心影响面 |
| --- | :---: | --- |
| **High（高危）** | **16** | 本地服务器源码泄露绕过、Dossier DOM XSS、54 处未定义 3D 材质、45 任务 72 机动缺 `jd`、25 任务 41 阶段错标、`smooth_trajectories.py` 破坏 67 任务 JSON、增量构建丢任务、Lambert 求解器失败、有限推力漏干重校验、15 处违规阶跃事件等 |
| **Medium（中危）** | **18** | 日心系大气光照/行星自转缺失、相机按钮错指隐藏行星、闰秒回跳、Pines 淡出势/力不一致、收敛标志误报、CI 权限与未门控 Pages 部署、网络下载半残损坏、可移植性违规等 |
| **Low（低危 / 技术债）** | **12** | 20 处复制粘贴 Horizons 解析器、23 个脚本泄漏 SPK 句柄、Three.js 全局 Sprite 几何体误销毁、单测对 `interplanetary.py`/`targeting.py` 等核心模块覆盖近乎空白 |

---

## 2. 高危问题（High Severity）

### 2.1 安全与本地服务

#### `[H-SEC-1]` `webui/serve.py` 多重路径绕过泄露 `.py` 源码，且缺少符号链接逃逸校验
- **位置**：[serve.py](file:///d:/Orbit/月球探测/webui/serve.py#L26-L46)
- **问题详情**：
  1. **跨平台 `#` 片段绕过（L27）**：`_is_forbidden_path()` 仅按 `?` 截断，而标准库 `SimpleHTTPRequestHandler.translate_path()` 会同时剥离 `?` 和 `#`。请求 `/serve.py#x` 或 `/build_data.py#` 可直接绕过黑名单下载 Python 源码。
  2. **Windows 末尾点/空格与 NTFS ADS 绕过（L32）**：后缀检测作用在原始 URL 字符串而非解析后的文件系统路径上。在 Windows 上 `/serve.py.`、`/serve.py `、`/serve.py::$DATA` 均能绕过 `_BLOCKED_SUFFIXES` 并被直接返回。
  3. **缺少解析后目录边界校验**：未对 `Path(translated).resolve()` 做 `is_relative_to(webui_root)` 限制，目录内若存在符号链接/联接点可逃逸根目录与后缀限制。
- **修复建议**：改在 `send_head()` 中先解析 `translate_path()`，剥离 `?` 与 `#`、拒绝含 `:` 或末尾点/空格的路径段，并对 `Path(translated).resolve(strict=False)` 强制校验 `is_relative_to(webui_root)`、禁止任意相对路径段以 `.` 开头且 `resolved.suffix.lower() not in _BLOCKED_SUFFIXES`。

#### `[H-SEC-2]` `webui/app.js` Dossier 视图多处 `innerHTML` 未转义（DOM XSS 风险）
- **位置**：[app.js](file:///d:/Orbit/月球探测/webui/app.js#L3179), [app.js](file:///d:/Orbit/月球探测/webui/app.js#L3200-L3206), [app.js](file:///d:/Orbit/月球探测/webui/app.js#L3429-L3436)
- **问题详情**：
  - 机动明细表（L3429–L3436）将 `localizeDataText(b.name)`、`localizeDataText(b.engine_name)`、`b.ignition_utc`、`b.burn_duration_s`、`b.dv_mag_ms`、`b.gravity_loss_ms`、`b.propellant_used_kg`、`b.jd` 直接拼入 `innerHTML`，未使用 `escapeHtml()`（同文件 L2489–L2492 的提示框已转义）。
  - 阶段时间轴（L3179）中的 `p.color`、`name`、`durTxt` 与分支卡片（L3200–L3206）中的 `b.color`、`getBranchDisplayName(m, b)`、`b.branch_id` 同样未转义。
- **修复建议**：全部文本/属性插值统一包裹 `escapeHtml()`；CSS 颜色值通过严格白名单正则（如 `/^#[0-9a-fA-F]{3,8}$/`）函数 `safeCssColor()` 消毒后再写入 `style="..."`。

---

### 2.2 WebUI 3D 渲染与线上数据包缺陷

#### `[H-UI-1]` `webui/spacecraft.js` 存在 54 处未定义 `MAT.*` 引用，数十款 3D 航天器退化为无光照纯白网格
- **位置**：[spacecraft.js](file:///d:/Orbit/月球探测/webui/spacecraft.js#L108-L208)（定义表）与 L1704–L3295（54 处引用，如 [spacecraft.js](file:///d:/Orbit/月球探测/webui/spacecraft.js#L2824-L2841)）
- **问题详情**：`MAT` 仅定义了 15 个材质键，但后续建模函数共 54 次引用了 6 个不存在的键：`MAT.whiteCeramic`（5 处）、`MAT.solarBlue`（9 处）、`MAT.darkMetal`（20 处）、`MAT.whitePaint`（18 处）、`MAT.amberAccent`（2 处）、`MAT.blueAccent`（1 处）。其中 44 处直接传入 `new THREE.Mesh(geom, undefined)`，Three.js 会静默回退为无光照纯白 `MeshBasicMaterial`。受影响范围涵盖**全部 4 类通用回退模型**以及先驱者金星、金星 10–16 号、织女星 2 号、月球 16–24 号、徘徊者、勘测者、月球轨道器、Clementine/LP/GRAIL/LADEE 等大批航天器。
- **修复建议**：在 `MAT` 对象中补齐这 6 个共享 PBR 材质定义（L210–L212 会自动标记 `userData.shared = true`），或统一替换为现有键名（`whiteThermal`、`darkCarbon`/`titanium`、`solarCell`、`amberFoil`、`esaBlue`）。

#### `[H-UI-2]` `webui/promo_ce5.html` 读取 `.group` 而非 `.model`，嫦娥五号 3D 模型完全无法渲染
- **位置**：[promo_ce5.html](file:///d:/Orbit/月球探测/webui/promo_ce5.html#L684-L686)
- **问题详情**：`createSpacecraftAssembly()` 返回 `{ model, plume, parts }`，而 `promo_ce5.html` 写了 `const scModel = scAssembly?.group || scAssembly; scWrapper.add(scModel);`，导致把普通 JS 对象传给 `Object3D.add()` 被 Three.js 拒绝，场景中无航天器模型。
- **修复建议**：改为 `const scModel = scAssembly?.model || scAssembly;`。

#### `[H-DATA-1]` `build_wave_packages()` 漏调 `_attach_maneuver_jds()`，45 个线上任务 72 次机动缺失 `jd`
- **位置**：[build_data.py](file:///d:/Orbit/月球探测/webui/build_data.py#L5685) 与 [build_data.py](file:///d:/Orbit/月球探测/webui/build_data.py#L1494-L1509)
- **问题详情**：
  - `build_wave_packages()` 直接写入 `list(item.get("maneuvers", []))`，未调用 `_attach_maneuver_jds(..., tr)`。经全量审计 252 个 JSON，**45 个任务 / 72 条机动**（如 `BERESHEET`、`BLUE_GHOST_M1`、`HAKUTO_R_M1/M2`、`IM2_ATHENA`、`LONGJIANG_2`、`LUNA_10` 等）缺失 `jd`。在 [app.js](file:///d:/Orbit/月球探测/webui/app.js#L1702) 和 [app.js](file:///d:/Orbit/月球探测/webui/app.js#L2269) 中 `traj.jd[i] - undefined` 变为 `NaN`，导致 3D 点火信标全部堆叠在发射点且时间轴事件丸损坏。
  - 此外 `_attach_maneuver_jds()`（L1502–L1507）当机动 UTC 晚于轨迹末尾时，未命中循环仍保留 `best_i = 0`，将末段机动错误钉到发射时刻。
- **修复建议**：在 `build_wave_packages()` 中调用 `_attach_maneuver_jds()`；修复 `_attach_maneuver_jds()` 的越界默认索引为 `len(jd_list) - 1`（或直接用 `utc_iso_to_jd_tdb()` 精确计算 `jd`），并重新生成受影响的 Wave JSON。

#### `[H-DATA-2]` `phase_styles.json` 存在 22 条阴影覆盖规则与 5 个重复键，25 个线上任务（41 个阶段）标签错乱
- **位置**：[build_data.py](file:///d:/Orbit/月球探测/webui/build_data.py#L76-L81) 与 [phase_styles.json](file:///d:/Orbit/月球探测/webui/registry/phase_styles.json)
- **问题详情**：`phase_meta()` 使用顺序子串匹配 `if key in p_low:`，短泛化键排在长专用键之前导致 22 条规则永远无法命中，并存在 5 组完全重复键（`earth_departure`、`jupiter_flyby`、`venus_capture_orbit`、`finite_burn_deflection`、`interplanetary_cruise`）。线上实测错标包括：
  - `LRO`（月球轨道器）的 `finite_burn_moi1/2` 被 `finite_burn_moi` 劫持 → 显示为 **“火星轨道捕获 (MOI)”**；
  - `ESCAPADE_BLUE` / `ESCAPADE_GOLD` 的 `l2_loiter_and_mars_cruise` 因 `"loi" in "loiter"` → 显示为 **“月球轨道捕获 (LOI)”**；
  - `JWST`、`SOHO`、`GENESIS`、`ADITYA_L1`、`EUCLID`、`IMAP`、`SWFO_L1`、`CARRUTHERS` 的日地 L1/L2 Halo 阶段被 `halo` 劫持 → 显示为 **“地月 L2 Halo”**；
  - `JUICE` 与 `GALILEO` 的地球借力被卡西尼专属规则劫持 → 显示为 **“地球引力借力 (1,157 km)” / “TCM-9”**；
  - `BEPICOLOMBO` 的 `sep_to_moi` 被 `sep_to_m` 劫持 → 显示为 **“水星共振段”**。
- **修复建议**：将 `phase_meta()` 升级为“精确键匹配 → 按键长降序 + 词边界（`_` 分隔）优先匹配”；清理 5 组重复键；在 `check_consistency.py` 新增重复键与遮蔽检测；重建受影响任务 JSON。

#### `[H-DATA-3]` `webui/smooth_trajectories.py` 细分插值会破坏 67 个月球 Wave 任务 JSON 的并行数组同步
- **位置**：[smooth_trajectories.py](file:///d:/Orbit/月球探测/webui/smooth_trajectories.py#L31-L34), [smooth_trajectories.py](file:///d:/Orbit/月球探测/webui/smooth_trajectories.py#L321-L428)
- **问题详情**：
  1. `out = {k: [] for k in traj.keys()}` 保留了所有键，但细分插值循环只向 12–14 个硬编码地月键追加数据。使用 `read_voyager_csv_trajectory` 构建的月球 Wave 任务额外包含 `r_helio`、`v_helio`、`r_sun_km` 等 11 个并行数组，实测运行一次即导致 **67 个月球 JSON 并行数组长度严重错位**（例如 `CHANDRAYAAN_2` 的 `len(jd)=21854` 而 `len(r_helio)=5000`）。
  2. `_LUNAR_CATEGORIES`（L427）遗漏了 `"artemis_cislunar"`（含文档明确提及的 `ARTEMIS_2`）和 `"ussr_lunar"`。
  3. L31–L34 在 `lunar_hpop` 导入失败时静默回退为硬编码 `-69.184` 秒（37s 闰秒），违反 `AGENTS.md §3.1/§5.3`。
  4. L355 在所有阶段切换（含滑行→点火）都将插值点归入下一阶段，造成滑行弧段被错染为点火色；`_REQUIRED_TRAJ_KEYS` 遗漏 `r_synodic`、`r_earth_km`、`r_moon_km`。
- **修复建议**：对所有剩余并行数组执行同步插值（或拒绝处理含未知并行键的轨迹）；移除静默 `-69.184` 回退改为显式报错；补全 `_LUNAR_CATEGORIES` 与 `_REQUIRED_TRAJ_KEYS`；仅在点火→滑行过渡时归属 `phase_idx[i+1]`。

#### `[H-DATA-4]` `webui/build_data.py` 增量构建标志会静默删除任务目录条目并留下孤儿文件
- **位置**：[build_data.py](file:///d:/Orbit/月球探测/webui/build_data.py#L5745-L5761), [build_data.py](file:///d:/Orbit/月球探测/webui/build_data.py#L6813-L6895)
- **问题详情**：
  1. `--only-mars`（L5749–L5750）会清空 `catalog.json` 中全部 44 个 `mars` 任务，但仅重建 `mars_summary.json` 中的 9 个，**直接删掉 35 个火星 Wave 1/2 任务**并在磁盘留下 35 个孤儿 JSON。
  2. `--only-inner`、`--only-voyager`、`--only-small-bodies` 在重建前先从 `catalog` 移除目标 ID；若本地缺少任意 CSV 触发 `[SKIP]`，该任务即从 `catalog.json` 静默消失。
  3. `AGENTS.md` 文档写 `--only-small-body`，代码检查 `--only-small-bodies`，且因未使用 `argparse`，任意拼写偏差均静默落入 `else` 触发全量 252 任务重建。
- **修复建议**：改用 `argparse` 严格校验 CLI 参数（支持 `--only-small-body` 别名）；所有增量模式统一采用“先构建，再仅按实际构建成功的 `built_ids` 替换 `catalog`”策略（与 `--only-waves` 对齐）。

---

### 2.3 HPOP 核心动力学引擎

#### `[H-HPOP-1]` `solve_lambert_universal` 区间收缩/扩张逻辑错误，导致小转角与快双曲转移求解失败
- **位置**：[interplanetary.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/interplanetary.py#L74-L90)
- **问题详情**：当 `dnu < pi`（`A > 0`）时，初始 `y(-4π²) < 0`，L77–L80 将 `z_low` 向 `+4π²` 收缩，小转角（如 `1°`）下会越过 0 变为正数；随后 L86 `z_cand = z_low * 2.0` 将正 `z_low` 向右翻倍越过 `z_high` 造成括号反转。即便 `z_low < 0`，快双曲转移翻倍跨越 `y(z)=0` 时 L88 提前 `break` 也会把真根留在括号外。**实测验证**：`dnu = 1°` 及 `dnu = 30°/60°/90°/120°`（`0.05×` 周期）均抛出 `RuntimeError: Lambert solver did not converge`。
- **修复建议**：移除 L77–L80 预收缩（主二分循环 L104 本已正确处理 `y_cur <= 0`）；向下扩张时仅在 `y_lo > 0 and t_lo > tof_s` 执行 `z_cand = min(z_low * 2.0, -1.0)`，跨过 `y_c <= 0` 时保留 `z_low = z_cand` 作为合法下界后再跳出；入口校验 `tof_s > 0`。

#### `[H-HPOP-2]` 三处有限推力入口漏传 `dry_mass_kg`，允许推进剂耗尽至低于干重
- **位置**：[propagator.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/propagator.py#L648-L652)（`execute_targeted_finite_burn`）、[propagator.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/propagator.py#L722-L726)（`execute_centered_mars_brake`）、[targeting.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/targeting.py#L591-L601)（`shoot_targeted_finite_burn_transfer`）
- **问题详情**：三处调用 `propagate_finite_burn()` 均漏传 `dry_mass_kg=self.fm.sc.dry_mass_kg`（默认 `0.0`，下限退化为 `1.0 kg`），且 `targeting.py:591` 用 `0.65 * mass_kg / mdot` 而非 `(mass_kg - dry_mass_kg) / mdot` 截断燃烧时长，违背 `AGENTS.md §4` 物理自洽铁律。
- **修复建议**：全部补传 `dry_mass_kg`，并将 `targeting.py:591` 上限约束与 `dry_mass_kg` 联动。

#### `[H-HPOP-3]` 火星与外行星 CSV 导出器未校验 `native_frame`，未知帧名静默叠加地球 1 AU 偏移
- **位置**：[propagator.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/propagator.py#L898-L899) 与 [propagator.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/propagator.py#L962-L963)
- **问题详情**：两处 `else: # "earth"` 分支对任何拼写错误或不支持帧名（如 `"heliocentric"`、`"mci"`、`"jupiter"`）不报错，直接叠加地球日心状态（~1 AU, ~30 km/s）静默污染整张 CSV。
- **修复建议**：显式匹配 `elif nf == "earth":`，`else` 分支抛出 `ValueError`（与 `export_inner_planet_trajectory_csv` 一致）。

---

### 2.4 任务模块、运行脚本与审计脚本

#### `[H-MISS-1]` 10 个任务模块共 15 处阶跃门控 `solve_ivp` 事件违反 `AGENTS.md §3.2`（5 处符号反转有虚假触发风险）
- **位置**：
  - **高风险（符号与 `direction` 相反，若在 `min_wait_s` 时已位于目标侧会立即在 `t_min` 触发伪过零）**：[magellan_mission.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/magellan_mission.py#L249-L255)、[mars_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/mars_missions.py#L96-L102)、[venus_wave2_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/venus_wave2_missions.py#L206-L212)、[capstone_mission.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/capstone_mission.py#L538-L545)、[mercury_classic_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/mercury_classic_missions.py#L1784-L1790)。
  - **其余阶跃事件**：[capstone_mission.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/capstone_mission.py#L75-L82)、[mars_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/mars_missions.py#L470-L476)、[missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/missions.py#L1084-L1099)（及 L1735、L2084）、[venus_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/venus_missions.py#L361-L370)、[venus_wave2_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/venus_wave2_missions.py#L317-L323)、`venus_wave3/4/5_missions.py` 的 `ev_vsoi_out`。
- **修复建议**：统一改为“两阶段等待弧段积分”或“平滑 `terminal=False` 事件后筛选 `t > min_wait_s`”。

#### `[H-MISS-2]` 硬编码 `"converged": True` 与运行脚本忽略 `res.converged`，掩盖未收敛任务
- **位置**：[mars_missions.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/mars_missions.py#L730)（全部 9 项任务 L730–L3021）、[magellan_mission.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/magellan_mission.py#L923)、`run_ballistic_waves.py:92`、`run_horizons_waves.py:263`、`refine_horizons_waves.py:224`、`fix_stereo_a.py:224`，以及 38 个 `run_*.py` 中除 `run_intl_lunar_missions.py` 外的全部脚本。
- **问题详情**：`mars_missions.py` 单独计算 `MarsMissionResult.converged`，但 `summary["converged"]` 硬编码 `True`，导致 `mars_summary.json` 在捕获失败时仍标为收敛；绝大多数运行脚本不校验 `res.converged`，未收敛仍照常导出并以 exit code `0` 退出。
- **修复建议**：将真实收敛判定同步写入 `summary["converged"]`，并在运行脚本中遇未收敛时报错退出（非零状态码）。

#### `[H-MISS-3]` 多处 `max(dry_mass_kg + eps, mass - dm)` 静默钳位干重，掩盖燃料透支
- **位置**：`run_horizons_waves.py:208`、`refine_horizons_waves.py:178`、`fix_stereo_a.py:178`、`zero_warnings.py:208`、`run_lunar_wave1..4.py`（7 处）、`bepicolombo_mission.py:713`、`lro_lcross_missions.py:866`、`small_body_missions.py`（4 处）、`small_body_wave4.py`（2 处）。
- **问题详情**：推进剂耗尽后将质量强行地板钳位为 `dry_mass_kg + 0.001..100 kg`，绕过 `audit_trajectory.py --dry-mass` 物理校验。
- **修复建议**：移除静默钳位，保留真实质量余量并在 `mass <= dry_mass_kg` 时显式报错或将 `converged` 置 `False`。

#### `[H-MISS-4]` `fetch_lunar_wave4_images.py` 写入错误 Schema 键名，重跑即破坏注册表
- **位置**：[fetch_lunar_wave4_images.py](file:///d:/Orbit/月球探测/hpop/scripts/fetch_lunar_wave4_images.py#L79-L84)
- **问题详情**：写入 `{"url", "caption_cn", "credit", "source"}`，与全库要求的 `{"file", "tag_cn", "caption_cn", "caption_en", "credit", "source_url"}` 不兼容，且 L83 `quote()` 漏 `safe=":/"` 破坏 Wikimedia URL、批处理无单项异常捕获。
- **修复建议**：修正 Schema 与 `safe=":/"`，或将 5 个重复的 `fetch_*_images.py` 合并为统一参数化工具。

#### `[H-MISS-5]` 单块非法 CCSDS OEM 导出 & `audit_trajectory.py` 审计盲区
- **位置**：[run_us_lunar_missions.py](file:///d:/Orbit/月球探测/hpop/scripts/run_us_lunar_missions.py#L117-L140)、[run_intl_lunar_missions.py](file:///d:/Orbit/月球探测/hpop/scripts/run_intl_lunar_missions.py#L37)、[audit_trajectory.py](file:///d:/Orbit/月球探测/.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py#L76)、[audit_trajectory.py](file:///d:/Orbit/月球探测/.agents/skills/spacecraft-trajectory-reconstruction/scripts/audit_trajectory.py#L240-L258)
- **问题详情**：
  1. `run_us_lunar_missions.py` 与 `run_intl_lunar_missions.py` 绕过 `export_ccsds_oem()`，用自写 `_write_oem()` 跨机动输出单一 `META_START..META_STOP` 块，违反 CCSDS 502.0-B-2（影响 10 个月球任务）。
  2. `audit_trajectory.py` 第 6 项混叠检查仅检测地月距离，**完全忽略金/火/水/木/土/天/海/日 8 列**；`IMPACT_KEYWORDS` 中的 `"ei"` 为子串匹配，会误匹配 `"tei"` / `"tei_burn"` 从而错误豁免 25 km 穿体容忍；第 5 项使用赤道半径未计扁率，极区低轨易误报。
  3. 火星 Wave 1/2 脚本（`run_mars_wave2.py:198`、`run_horizons_waves.py:214`、`run_ballistic_waves.py:59`）错误调用 `export_outer_planet_trajectory_csv`（无 `r_mars_km` 列），导致火星穿体检查全部跳过。
- **修复建议**：删除 `_write_oem` 统一调用 `export_ccsds_oem()`；扩展 `audit_trajectory.py` 混叠检查至全部行星列、对 `"ei"` 使用词边界正则、穿体下限采用极半径；火星 Wave 脚本改用 `export_mars_trajectory_csv`。

---

## 3. 中危问题（Medium Severity）

### 3.1 HPOP 核心动力学引擎
1. **日心系行星地影 `50 R_body` 硬截断（[forces.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/forces.py#L486-L497)）**：地球本影长达 ~217 `R_EARTH`、火星 ~330 `R_MARS`，`50 R_body` 既会漏算月球/L2 及高远拱点地影，又在穿越边界时造成 `C^0` 阶跃劣化 DOP853 步长控制。建议移除或放宽至 `>= 400 R_body`。
2. **逆行赤道圆轨道根数反转与抛物线域缺失（[elements.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/elements.py#L59-L60)）**：`inc = 180°` 且 `e <= 1e-10` 时 `rv_to_coe -> coe_to_rv` 往返出现 180°（14,000 km）误差；`coe_to_rv` 对 `e = 1.0` 产生 `inf * 0 = nan`。
3. **跨闰秒 UTC 非单调回跳（[time_frames.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/time_frames.py#L178-L184)）**：2 步定点迭代在 `2016-12-31T23:59:60Z` 闰秒内震荡，实测时间戳倒退 0.5 s。应直接基于单调的 `_LEAP_SECOND_JD_TT` 表定位闰秒。
4. **打靶器收敛标志误判（[targeting.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/targeting.py#L381-L396), L519）**：`sol.success or norm(fun) < 1.0` 中 `least_squares` 遇 `xtol`/`ftol` 停滞在大残差局部极小值时 `sol.success` 仍为 `True`，导致“收敛”假阳性。
5. **Pines 自适应淡出区内势能与梯度不一致（[gravity.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/gravity.py#L182-L240)）**：淡出层 `[10, 12]` 与 `[26, 30] r_ref` 内未含 `(dw/dr)·U·r_hat`，`28 R_EARTH` 处 `acc` 与 `grad(u_pert)` 偏差达 8 倍且力场非保守。
6. **轨迹/OEM 导出重复与非单调边界（[propagator.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/propagator.py#L238-L239), L794–L818, L1164–L1191）**：`export_trajectory_csv` 漏 `last_jd` 单调守卫；`export_ccsds_oem` 对微小负重叠弧段未切分块；`t_end == 0` 时 `propagate()` 产生重复时间点。
7. **星历滑窗边界抖动与极短末段样条（[ephemeris.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/ephemeris.py#L52-L58), L105–L175）**：在 SPK 1 天边缘外查询会导致每次 RHS 均重建 24,000 点样条并静默外推；`np.append(jd_grid, jd_hi)` 可能附加 `1e-11` 天微段劣化末段三阶导数。

### 3.2 WebUI 前端渲染、数据与交互
8. **`promo_ce5.html` 缺失 Three.js CDN SRI 哈希（[promo_ce5.html](file:///d:/Orbit/月球探测/webui/promo_ce5.html#L7-L14)）**：`index.html` 已加 `sha384` SRI，但 `promo_ce5.html` 未加。
9. **日心系火星/水星/金星大气 Shader 错用地球日照方向（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L1984-L2008)）**：在 `HELIO` 帧中 `uSunDir` 使用地心 `sunDirEme`，导致行星大气边缘光晕照在背阳面。
10. **金星与水星 IAU 2015 自转缺失（[astro.js](file:///d:/Orbit/月球探测/webui/astro.js#L318-L408), [app.js](file:///d:/Orbit/月球探测/webui/app.js#L2014-L2026)）**：`time_frames.py` 已实现金星逆行自转与水星 5 阶天平动，前端未同步。
11. **全部 22 个小天体任务中“火星”相机按钮与快捷键 `3` 聚焦至隐藏/脏坐标的 `marsGroup`（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L1272-L1279), L3799, L3973–L3977）**：小天体 JSON 无 `r_mars_helio` 但有 `r_jupiter_helio`，按钮显隐与实际星历字段脱节。
12. **144/252 任务 Dossier 头部元数据标签残缺（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L3268-L3271)）**：缺失 `country`/`launch_vehicle`/`launch_site` 时渲染出悬空圆点 `· NASA/APL` 与空白标签。
13. **英文模式 CJK 泄露（61 任务 `metrics.science_orbit_label`）与误导性 KPI 标签（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L3240-L3245), L3321–L3325）**：`science_orbit_label` 未走 `localizeDataText()`；37 个在 2026 年前结束的深空任务仍显示“2026 Helio Distance”。
14. **模态框开启时全局快捷键仍穿透触发，且缺少 Tab 焦点陷阱（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L3741-L3804)）**。

### 3.3 数据管道、脚本与 CI/CD
15. **CI/CD 权限、未门控部署与静态站冗余暴露（[ci.yml](file:///d:/Orbit/月球探测/.github/workflows/ci.yml), [deploy-pages.yml](file:///d:/Orbit/月球探测/.github/workflows/deploy-pages.yml)）**：`ci.yml` 缺 `permissions: contents: read`、`concurrency`、`timeout-minutes` 及依赖锁定；`deploy-pages.yml` 与 CI 解耦（失败代码仍可部署上线），且用黑名单 `rm -f _site/*.py` 而非白名单拷贝（将仅构建期使用的 `registry/*.json` 与 `promo_ce5.html` 也发到了线上）。
16. **`check_consistency.py` 门禁存在多项盲区（[check_consistency.py](file:///d:/Orbit/月球探测/webui/check_consistency.py#L39-L227)）**：未检查 `phase_styles.json` 重复/遮蔽键、`maneuvers[*].jd` 非空与范围、轨迹并行数组等长与单调性、`benchmarks` 非空（10 个美/国际月球任务目前为 `[]`）、以及 `MISSIONS_TODO.md` 各天体域分项计数校验。
17. **`build_data.py` 违背可移植性铁律与数据卫生问题（[build_data.py](file:///d:/Orbit/月球探测/webui/build_data.py#L26-L28), L827–L913, L3964–L4118, L6590/L6720）**：硬编码 Windows `.venv/Lib/site-packages` 路径；10 个月球任务硬编码 `benchmarks: []`；内行星轨迹无 `max_points` 降采样导致单文件高达 6.4 MB（`BEPICOLOMBO.json`）；`_densify_coarse_arcs()` 绕过 IERS 闰秒表；`json.dumps()` 未设 `allow_nan=False`。
18. **任务/拉取脚本健壮性与可移植性问题**：
    - `run_lunar_wave2.py:1139-1240` 在 `_clip_safe_segment` 截断后仍沿用原 `jd_arr` 的月球位置继续外推（历元/状态失配）；
    - 5 个文件违反 `AGENTS.md §3.1` 重定义 `AU_KM` / `R_JUPITER` 等常数（`venus_wave4/7_missions.py`、`validate_new_horizons/pioneer/voyager_missions.py`）；
    - `render_ce5_promo.mjs:46-72` 仅硬编码 Windows Chrome 路径、URL 解码无 `try/catch`、路径前缀校验缺 `path.sep`、`finally` 漏杀 `ffmpeg`；`run_artemis_missions.py:12` 硬编码 `.venv/Lib/site-packages` 且不恢复 `stdout/stderr`；
    - `setup_data.py` 直接写入目标文件存在半残下载风险，19 个脚本 `urlopen()` 未用 `with` 关闭连接，10 个脚本未验证 `$$SOE` 即覆写缓存；
    - 10+ 处打靶残差回调使用宽泛 `except Exception:` 返回常罚值，吞掉真实编程错误；`zero_warnings.py` 仅覆写 CSV 不更新 OEM/JSON 导致产物不一致。

---

## 4. 低危问题、技术债与测试缺口

### 4.1 低危缺陷
- **遮挡体位于太阳后方时的伪日食（[forces.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/forces.py#L174-L196)）**：`conical_shadow_factor` 漏判 `if proj >= d_sun: return 1.0`。
- **水星/金星笛卡尔 J2 回退缺少 `C^1` 淡出（[forces.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/forces.py#L622-L628), L695–L701）**。
- **次要物理常数与三体项细微不一致**：`forces.py:153` 水星北极赤纬用 IAU 2009（`61.45°`）与 `time_frames.py:361`（IAU 2015 `61.4155°`）不一致；`_acceleration_mars_centered` 漏月球三体项；`time_frames.py:412` 与 `propagator.py`/`targeting.py` 局部硬编码 `GM_MOON`/`GM_EARTH`/`9.80665`。
- **中心化有限推力割线法未按燃料上限钳位 trial `t_next`（[propagator.py](file:///d:/Orbit/月球探测/hpop/src/lunar_hpop/propagator.py#L461), L547, L704–L740）**。
- **`clearGroup()` / `disposeObjectTree()` 误销毁 Three.js 全局共享 `Sprite` 几何体（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L1042), L1221）**：应加 `!node.isSprite` 守卫。
- **前端无障碍与防御性编程细节**：`.phase-item` 无键盘访问且复选框缺 `aria-label`（[app.js](file:///d:/Orbit/月球探测/webui/app.js#L2665-L2700)）；56 个无文献任务渲染空文献卡片；`rebuildOrbitScene()` 重复调用一次 `updateViewDependentScales()`；`astro.js:150` 漏检 `sun_dir_eme2000` 数组长度。
- **`serve.py` 细节**：未设客户端 socket `timeout`、响应头未剥离 `#`、`--host 0.0.0.0` 在 Windows 打开浏览器会失败。
- **`.gitignore` 与元数据细项**：未忽略 `_site/` 与大写 `*.PDF`；`build_data.py` 与 `smooth_trajectories.py` 对 `phases[*].sample_count` 口径不一致；`setup_data.py` 未自动初始化金星/水星重力场 JSON。

### 4.2 架构级技术债
- **高密度脚本重复**：Horizons 矢量解析器被复制粘贴 **20 次**；Wikimedia 图像下载器复制 **5 次**；Horizons 弧段拼接器复制 **4 次**；`run_lunar_wave1..4.py`（各 981–1,417 行）与 `run_mars_wave2.py`（1,326 行）把完整任务求解器塞在 `hpop/scripts/` 中而非 `hpop/src/lunar_hpop/`。
- **资源句柄泄漏**：42 个脚本中有 **23 个**未调用 `ephem.close()`（建议使用上下文管理器 `with DE440Ephemeris(...)`）。
- **CLI 与输出路径不统一**：混用 `--only A,B`、`--missions A B` 和位置参数；OEM 产物分散在 `outputs/trajectories/*.oem` 与 `outputs/oem/*.oem`。

### 4.3 单元测试覆盖盲区（`hpop/tests/`）
当前 17 个单测仅覆盖局部基础组件，以下核心模块**缺乏单元测试**：
1. `interplanetary.py`（**0% 覆盖**）：Lambert 求解器、双曲出发构造、日心 DSM 求解完全无单测（否则 `[H-HPOP-1]` 会立刻暴露）。
2. `targeting.py`：除 `_perigee_state_from_vp` 外，全部 7 个核心打靶/Halo/DRO 求解器均无单测。
3. `propagator.py` & `forces.py`：5 大中心体加速度分支、全部 8 种有限推力姿态律与齐奥尔科夫斯基精度、4 类 CSV 导出器及 `export_ccsds_oem` 重叠边界无单测。
4. 奇异与边界用例：逆行赤道圆轨道、抛物/双曲根数、跨闰秒 UTC 单调性、阴影遮挡体在太阳后方、SPK 越界查询。

---

## 5. 代码库核心亮点（已核验健康区域）

- **高精度天文与基础力学功底扎实**：Pines 归一化球谐在南北极点均无奇异（梯度误差 `< 1e-8`）且通过 `threading.local()` 保障线程安全；`astro.js` 与 `time_frames.py` 的 28 个 IERS 闰秒点、31 个 USNO 历史 $\Delta T$ 节点以及地月火旋转矩阵逐位一致。
- **前端工程纪律良好**：`index.html` 完整配置了 `sha384` SRI；所有外部链接严格走 `safeHref()`（`^https?://`）与 `rel="noopener noreferrer"`；RAF 渲染循环遵守每帧单次 `updateViewDependentScales()` 并在切换至 Dossier 时正确暂停；回退行星纹理在真实纹理加载后均正确 `.dispose()`；中英文 UI 词典 242/242 完全对齐。
- **开源治理与版权合规达标**：Git 索引 1,892 个文件中**零** `.pdf`/`.bsp`/`.mp4`/`.wav`/`.log` 违规提交；`papers/README.md` 零 404 死链；`MISSIONS_TODO.md` 与 `catalog.json` 总数 252/252 精准一致。

---

## 6. 建议的分阶段修复路线图

> [!IMPORTANT]
> 建议按 **P0（安全 + 线上数据/视觉破损）→ P1（HPOP 核心正确性与 CI 门禁加固）→ P2（架构去重与单测补齐）** 三个批次推进，每批修复后均运行全套校验与回归测试。

1. **P0 — 立即修复（安全与线上 252 任务体验）**
   - 加固 `webui/serve.py`（`resolve()` 根目录边界 + `#`/ADS/末尾点拦截），补齐 `webui/app.js` Dossier 视图 `escapeHtml` 与 `safeCssColor`。
   - 补齐 `webui/spacecraft.js` 6 个缺失 `MAT.*` 材质，修复 `webui/promo_ce5.html` 的 `.model` 引用。
   - 修复 `webui/build_data.py` 的 `phase_meta()` 匹配逻辑 + `phase_styles.json` 去重 + `build_wave_packages()` 补调 `_attach_maneuver_jds()` + 修复增量构建标志，并重建受影响的线上 JSON（一举消除 45 任务无 `jd` 与 25 任务阶段错标）。
   - 修复 `webui/smooth_trajectories.py` 并行数组同步与 `-69.184` 回退。
2. **P1 — 核心物理可靠性与 CI 门禁强化**
   - 修复 `interplanetary.py` Lambert 区间逻辑、`propagator.py`/`targeting.py` 干重守卫与 `native_frame` 校验、`time_frames.py` 跨闰秒单调性、`elements.py` 逆行赤道圆轨道。
   - 清理 15 处阶跃门控 `solve_ivp` 事件、移除 `"converged": True` 硬编码与干重静默钳位、修正 `fetch_lunar_wave4_images.py` Schema、`run_us/intl_lunar_missions.py` 改用 `export_ccsds_oem`。
   - 升级 `audit_trajectory.py`（全行星混叠、`"ei"` 词边界、扁率）与 `check_consistency.py`（检查重复/遮蔽阶段规则、`maneuvers[*].jd`、数组等长、空 `benchmarks`），并加固 `.github/workflows/ci.yml` 与 `deploy-pages.yml`（最小权限 + CI 门控 + 白名单部署）。
3. **P2 — 长期可维护性与测试覆盖**
   - 为 `interplanetary.py`、`targeting.py`、`propagator.py`、边界条件补齐离线单元测试并加入 `ruff` lint 门禁。
   - 抽取共享 Horizons 下载/解析器、统一 `DE440Ephemeris` 上下文管理器、合并重复图像拉取/Wave 脚本，修复 WebUI 日心大气光照、金/水星自转及小天体相机按钮。
