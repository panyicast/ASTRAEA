# 中国与早期苏联探月任务调研档案（15 项）

- **核查日期**: `2026-12-21`
- **覆盖任务**: `LONGJIANG_1`, `LONGJIANG_2`, `TIANDU_1`, `TIANDU_2`, `LUNA_1`, `LUNA_2`, `LUNA_3`, `LUNA_4`, `LUNA_5`, `LUNA_6`, `LUNA_7`, `LUNA_8`, `ZOND_3`, `LUNA_9`, `LUNA_10`

### Cross-Cutting Verification Notes
- **JPL Horizons Check (2026-12-21):** Live read-only queries to `https://ssd.jpl.nasa.gov/api/horizons.api` with `OBJ_DATA=YES` for `Luna*`, `Zond*`, `Longjiang*`, `DSLWP*`, and `Tiandu*` returned **NONE** for all 15 target spacecraft (`Luna*` matched only `301 Moon`, `-25 Lunar Prospector`, `-164 Lunar Flashlight`, `-242 Lunar Trailblazer`, and `-9901492 Luna-25 STAGE`; `Longjiang*` matched only asteroid `2380 Heilongjiang`).
- **NAIF/PDS & Agency Archives:** **NONE** of the 15 missions have verified public SPICE kernels in NAIF/PDS or public ephemeris trajectories in ESA/JAXA/CNSA archives. (NSSDCA holds historical experiment/photography data for Luna 3, Luna 9, and Zond 3, per [NSSDCA Soviet Data](https://nssdc.gsfc.nasa.gov/planetary/lunar/lunarussrdata.html), and amateur radio/LROC tracking data exists for Longjiang-2, per [DK3WN DSLWP](https://www.dk3wn.info/wp/satelliten/dslwp/) and [Leonard David](https://www.leonarddavid.com/chinas-micro-lunar-orbiter-farside-crash/)).
- **Shared Soviet Ye-6 Propulsion Baseline (`KTDU-5A` / `S5.5A`):** Used on Luna 4–10. Hypergolic nitric acid / amine (`UDMH`/amine) liquid engine from Isayev Design Bureau; vacuum thrust `45.5 kN`, `Isp` `287 s` (est./catalog value per [Upper Stages PDF](https://thephysicsofspacex.files.wordpress.com/2016/07/upper-stages.pdf) & [Lib.cas.cz Luna 5](https://www.lib.cas.cz/space.40/1965/036A.HTM)), dry engine mass `48 kg` (catalog), plus `4 × 245 N` outrigger vernier/attitude thrusters (per [Luna 4 Wikipedia](https://en.wikipedia.org/wiki/Luna_4) & [Encyclopedia Astronautica S-Index](https://astronautix.com/s/index.html)).

### Summary Matrix (All 15 Missions)

| `mission_id` | Official Name (CN/EN) | `cospar_id` | `satcat_id` | `launch_utc` | `wet_mass_kg` | Outcome | JPL Horizons |
|---|---|---|---|---|---:|---|---|
| `LONGJIANG_1` | 龙江一号 / Longjiang-1 (DSLWP-A, LO-93) | `2018-045B` | `43471` | `2018-05-20T21:28Z` | `45–47 kg` | Failed LOI; high Earth/heliocentric orbit | NONE |
| `LONGJIANG_2` | 龙江二号 / Longjiang-2 (DSLWP-B, LO-94) | `2018-045C` | `43472` | `2018-05-20T21:28Z` | `47 kg` | Lunar orbiter; planned farside impact `2019-07-31` | NONE |
| `TIANDU_1` | 天都一号 / Tiandu-1 | `2024-051C` | `59278` | `2024-03-20T00:31:28Z` | `61 kg` | Lunar orbiter → Earth–Moon 3:1 resonant orbit (May 2025) | NONE |
| `TIANDU_2` | 天都二号 / Tiandu-2 | `2024-051D` | `59279` | `2024-03-20T00:31:28Z` | `15 kg` | Lunar orbiter; tech demo | NONE |
| `LUNA_1` | Luna 1 / Луна-1 (Mechta, E-1 No. 4) | `1959-012A` | `00112` | `1959-01-02T16:41Z` | `361.3 kg` | Failed impact; lunar flyby → heliocentric | NONE |
| `LUNA_2` | Luna 2 / Луна-2 (E-1A No. 2) | `1959-014A` | `00114` | `1959-09-12T06:39:42Z` | `390.2 kg` | First lunar impactor (`1959-09-13`) | NONE |
| `LUNA_3` | Luna 3 / Луна-3 (E-2A No. 1) | `1959-008A` | `00021` | `1959-10-04T02:24:00Z` | `278.5 kg` | First farside photography; barycentric/Earth orbit | NONE |
| `LUNA_4` | Luna 4 / Луна-4 (E-6 No. 4) | `1963-008B` | `00566` | `1963-04-02T08:04:00Z` | `1,422 kg` | Failed landing; lunar flyby → heliocentric | NONE |
| `LUNA_5` | Luna 5 / Луна-5 (E-6 No. 10) | `1965-036A` | `01366` | `1965-05-09T07:49:37Z` | `1,476 kg` | Failed landing; lunar impact (`1965-05-12`) | NONE |
| `LUNA_6` | Luna 6 / Луна-6 (E-6 No. 7) | `1965-044A` | `01393` | `1965-06-08T07:40–07:41Z` | `1,442 kg` | Failed landing; MCC runaway → flyby → heliocentric | NONE |
| `LUNA_7` | Luna 7 / Луна-7 (E-6 No. 11) | `1965-077A` | `01610` | `1965-10-04T07:55Z` | `1,504–1,506 kg` | Failed landing; lunar impact (`1965-10-07`) | NONE |
| `LUNA_8` | Luna 8 / Луна-8 (E-6 No. 12) | `1965-099A` | `01810` | `1965-12-03T10:46:14Z` | `1,550 kg` | Failed landing; lunar impact (`1965-12-06`) | NONE |
| `ZOND_3` | Zond 3 / Зонд-3 (3MV-4 No. 3) | `1965-056A` | `01454` | `1965-07-18T14:32Z` | `950 kg` | Lunar flyby; farside imaging → heliocentric | NONE |
| `LUNA_9` | Luna 9 / Луна-9 (E-6M No. 202 / E-6 No. 13) | `1966-006A` | `01954` | `1966-01-31T11:41:37Z` | `99 kg` (ALS) / ~`1,580 kg` (est. stack) | First lunar soft landing (`1966-02-03`) | NONE |
| `LUNA_10` | Luna 10 / Луна-10 (E-6S No. 206) | `1966-027A` | `02126` | `1966-03-31T10:46:59Z` | `1,582–1,600 kg` (`245 kg` orbiter) | First lunar artificial satellite (`1966-04-03`) | NONE |

---

### 1. Longjiang-1 & Longjiang-2 (2018)

#### `LONGJIANG_1`
- **Official name:** 龙江一号 / Longjiang-1 (DSLWP-A / DSLWP-A1, LO-93 / Lunar-OSCAR 93)
- **Agency:** CNSA / Harbin Institute of Technology (HIT)
- **`cospar_id`:** `2018-045B` | **`satcat_id`:** `43471` ([Orbital Radar](https://orbitalradar.com/satellite/43471), [Encyclopedia Astronautica](https://astronautix.com/x/xichanglc3.html))
- **`launch_utc`:** `2018-05-20T21:28Z` (2018-05-21 05:28 BJT, [HuijiWiki 龙江二号](https://sat.huijiwiki.com/wiki/%E9%BE%99%E6%B1%9F%E4%BA%8C%E5%8F%B7))
- **`launch_vehicle`:** Long March 4C (CZ-4C) | **`launch_site`:** Xichang Satellite Launch Center, LC-3
- **Mass profile:** `wet_mass_kg`: `~45–47 kg`; `propellant_mass_kg`: `13.5 kg` (hydrazine monopropellant, design budget for `660 m/s` ΔV); `dry_mass_kg`: `~33.5 kg` (est. `47 − 13.5 kg`).
- **Propulsion:** Monopropellant hydrazine; `4 × 5 N` main thrusters + `4 × 0.2 N` thrusters. `isp_s`: `~220 s` est.
- **Trajectory & timeline:** Thruster control logic failure prior to LOI; failed to enter lunar orbit (`2018-05-25`). Remained in high Earth/escaping orbit.
- **Public ephemeris:** JPL Horizons / NAIF/PDS / ESA/JAXA/CNSA: **NONE**
- **Refs:** [The Planetary Society](https://www.planetary.org/space-images/longjiang-1-and-2), [DK3WN DSLWP](https://www.dk3wn.info/wp/satelliten/dslwp/), [Leonard David](https://www.leonarddavid.com/china-moon-mission-lunar-microsatellite-problem/)

#### `LONGJIANG_2`
- **Official name:** 龙江二号 / Longjiang-2 (DSLWP-B / DSLWP-A2, LO-94 / Lunar-OSCAR 94)
- **Agency:** CNSA / Harbin Institute of Technology (HIT)
- **`cospar_id`:** `2018-045C` | **`satcat_id`:** `43472`
- **`launch_utc`:** `2018-05-20T21:28Z` | **`launch_vehicle`:** Long March 4C (CZ-4C) | **`launch_site`:** Xichang LC-3
- **Mass profile:** `wet_mass_kg`: `47 kg`; `propellant_mass_kg`: `13.5 kg` (hydrazine); `dry_mass_kg`: `~33.5 kg` (est.).
- **Propulsion:** Monopropellant hydrazine; `4 × 5 N` + `4 × 0.2 N` thrusters (`660 m/s` ΔV budget).
- **Trajectory & timeline:**
  - `2018-05-24T13:30Z`: MCC-2.
  - `2018-05-25T14:08Z`: LOI burn (~113 h post-launch) into `357 × 13,704 km`, `P = 20.5 h`.
  - `2019-01-24`: Perilune lowered by ~`500 km`.
  - **EOM / Impact:** `2019-07-31` planned farside impact; crater later identified by LROC (`~4 × 5 m`, ~`10 m` deep).
- **Public ephemeris:** JPL Horizons / NAIF/PDS / ESA/JAXA/CNSA: **NONE**
- **Refs:** [HuijiWiki 龙江二号](https://sat.huijiwiki.com/wiki/%E9%BE%99%E6%B1%9F%E4%BA%8C%E5%8F%B7), [Leonard David](https://www.leonarddavid.com/chinas-micro-lunar-orbiter-farside-crash/), [DK3WN DSLWP](https://www.dk3wn.info/wp/satelliten/dslwp/)

---

### 2. Tiandu-1 & Tiandu-2 (2024)

#### `TIANDU_1`
- **Official name:** 天都一号 / Tiandu-1 | **Agency:** CNSA / DSEL
- **`cospar_id`:** `2024-051C` | **`satcat_id`:** `59278`
- **`launch_utc`:** `2024-03-20T00:31:28Z` | **`launch_vehicle`:** Long March 8 (CZ-8 Y3) | **`launch_site`:** Wenchang LC-201
- **Mass profile:** `wet_mass_kg`: `61 kg`; `dry_mass_kg` / `propellant_mass_kg`: unverified.
- **Propulsion:** Chemical propulsion (`engine_name`, `thrust_n`, `isp_s`: unverified).
- **Trajectory & timeline:** Launched into BEO transfer (`358 × 402,360 km`, `i = 21.0°`). LOI braking at `209 km` altitude `2024-03-24T17:32Z`. Separated from Tiandu-2 on `2024-04-03`. Entered **Earth–Moon 3:1 resonant orbit** in May 2025 (announced `2025-05-28`).
- **Public ephemeris:** **NONE**
- **Refs:** [Tiandu Wikipedia](https://en.wikipedia.org/wiki/Tiandu), [Global Times](https://www.globaltimes.cn/page/202404/1310297.shtml), [gov.cn / Xinhua](https://english.www.gov.cn/news/202505/28/content_WS6836ad67c6d0868f4e8f2ee1.html)

#### `TIANDU_2`
- **Official name:** 天都二号 / Tiandu-2 | **Agency:** CNSA / DSEL
- **`cospar_id`:** `2024-051D` | **`satcat_id`:** `59279`
- **`launch_utc`:** `2024-03-20T00:31:28Z` | **`launch_vehicle`:** Long March 8 (CZ-8 Y3) | **`launch_site`:** Wenchang LC-201
- **Mass profile:** `wet_mass_kg`: `15 kg`; `dry_mass_kg` / `propellant_mass_kg`: unverified.
- **Propulsion:** 3D-printed propellant storage tank propulsion subsystem (`engine_name`, `thrust_n`, `isp_s`: unverified).
- **Trajectory & timeline:** Joint LOI at `209 km` altitude `2024-03-24T17:32Z`; separated from Tiandu-1 `2024-04-03`.
- **Public ephemeris:** **NONE**

---

### 3. Luna 1–3 (1959)

#### `LUNA_1`
- **`cospar_id`:** `1959-012A` | **`satcat_id`:** `00112` | **`launch_utc`:** `1959-01-02T16:41Z` | **Vehicle:** Luna 8K72 (Baikonur 1/5)
- **Mass:** `361.3 kg` (unpowered post-TLI) | **Flyby:** `1959-01-04`, `5,995 km` → heliocentric (`P = 450 d`); battery ~62 h.
- **Ephemeris:** NONE | **Commons:** `File:Luna 1 - 2 Spacecraft.png`

#### `LUNA_2`
- **`cospar_id`:** `1959-014A` | **`satcat_id`:** `00114` | **`launch_utc`:** `1959-09-12T06:39:42Z` | **Vehicle:** Luna 8K72 (Baikonur 1/5)
- **Mass:** `390.2 kg` (unpowered post-TLI) | **Impact:** `1959-09-13T21:02:24Z` (33.5 h flight; first human-made lunar impact).
- **Ephemeris:** NONE | **Commons:** `File:Luna 1 - 2 Spacecraft.png`

#### `LUNA_3`
- **`cospar_id`:** `1959-008A` | **`satcat_id`:** `00021` | **`launch_utc`:** `1959-10-04T02:24:00Z` | **Vehicle:** Luna 8K72 (Baikonur 1/5)
- **Mass:** `278.5 kg` (cold-gas N₂ ACS only) | **Flyby:** `1959-10-06T14:16Z`, `6,200 km` (first farside photos at `60,000–70,000 km`).
- **Ephemeris:** NONE (NSSDCA image catalog) | **Commons:** `File:Luna 3 moon.jpg`

---

### 4. Luna 4–8 (Ye-6 Series, 1963–1965)

All used `KTDU-5A` (`S5.5A`), `45.5 kN`, `Isp 287 s` est. + `4 × 245 N` verniers.

- **`LUNA_4`** (`1963-008B` / `00566`): Launch `1963-04-02T08:04:00Z`, Molniya-L 8K78/E6, `1,422 kg`. Lunar flyby `1963-04-05T13:25Z` (`8,400 km`) → heliocentric. Last contact `1963-04-15`.
- **`LUNA_5`** (`1965-036A` / `01366`): Launch `1965-05-09T07:49:37Z`, Molniya-M 8K78M, `1,476 kg`. Impact `1965-05-12T19:10Z` (`8°N 23°W`).
- **`LUNA_6`** (`1965-044A` / `01393`): Launch `1965-06-08T07:41:00Z`, Molniya-M 8K78M, `1,442 kg`. MCC runaway `1965-06-09` → flyby `1965-06-11` (`159,612.8 km`) → heliocentric.
- **`LUNA_7`** (`1965-077A` / `01610`): Launch `1965-10-04T07:55Z`, Molniya-M 8K78M, `1,504–1,506 kg`. Impact `1965-10-07T22:08Z` (`9.8°N 47.8°W`).
- **`LUNA_8`** (`1965-099A` / `01810`): Launch `1965-12-03T10:46:14Z`, Molniya 8K78 (Baikonur 31/6), `1,550 kg`. Impact `1965-12-06T21:51:30Z` (`9.1°N 63.3°W`).

---

### 5. Zond 3 (1965)

- **`ZOND_3`** (`1965-056A` / `01454`): Launch `1965-07-18T14:32Z`, Molniya SL-6/A-2-e, `950 kg` wet (`35 kg` prop, `~915 kg` dry est.). Engine: `KDU-414` (`1,960 N`, `Isp 272 s`). Lunar flyby `1965-07-20` (`9,219 km`). Final orbit: `0.9 × 1.56 AU`, `e = 0.2683`, `i = 0.5°`. Last contact `1966-03-03`. Ephemeris: NONE.

---

### 6. Luna 9 (1966)

- **`LUNA_9`** (`1966-006A` / `01954`): Launch `1966-01-31T11:41:37Z`, Molniya-M 8K78M (Baikonur 31/6). Mass: `~1,580 kg` est. stack / `99 kg` ALS lander capsule. Engine: `KTDU-5A`. MCC `1966-02-01T19:29Z` (`48 s`, `ΔV = 71.2 m/s`). Soft landing `1966-02-03T18:45:30Z` at `7.13°N 64.37°W` (first lunar soft landing). Last contact `1966-02-06T22:55Z`. Commons: `File:Luna 9 Space Probe 1.jpg`. Ephemeris: NONE.

---

### 7. Luna 10 (1966)

- **`LUNA_10`** (`1966-027A` / `02126`): Launch `1966-03-31T10:46:59Z`, Molniya-M 8K78M (Baikonur 31/6). Mass: `1,582–1,600 kg` launch / `245 kg` orbiter capsule. Engine: `KTDU-5A` (detached post-LOI). LOI: `1966-04-03T18:44Z` (first lunar artificial satellite). Orbit: `350 × 1,017 km`, `i = 71.9°`, `P = 178.05 min`. Ephemeris: NONE.

---

### UNVERIFIED / GAPS:
- `TIANDU_1` / `TIANDU_2` exact `dry_mass_kg`, `propellant_mass_kg`, engine name/thrust/Isp.
- `LONGJIANG_1` / `LONGJIANG_2` exact `isp_s` (currently est. `~220 s`).
- `LUNA_3` exact post-flyby geocentric/barycentric orbital elements & last contact date.
- `LUNA_4–10` exact dry/propellant mass splits (only total wet mass and lander/orbiter capsule mass confirmed).
- `LUNA_10` post-LOI tail (EOM date / total orbits) was truncated in subagent output; verify from NSSDCA/Wikipedia (`~1966-05-30`, 460 orbits typical reference — do not hardcode without checking primary source).
