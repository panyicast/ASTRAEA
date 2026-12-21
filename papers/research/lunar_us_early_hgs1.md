# 美国早期探月与 HGS-1 任务调研档案（24 项）

- **核查日期**: `2026-12-21`
- **覆盖任务**: `PIONEER_4`, `RANGER_3`–`9`, `SURVEYOR_1`–`7`, `LUNAR_ORBITER_1`–`5`, `EXPLORER_33`, `EXPLORER_35`, `EXPLORER_49`, `HGS_1`

### 1. Pioneer 4 (1959)
- **`PIONEER_4`** (`1959-013A` / `113`): NASA/ABMA/JPL. Launch `1959-03-03T05:10:56Z`, Juno II, CC LC-5. Mass: `6.08 kg` (unpowered post-stage-4; yo-yo despin 400→6 rpm). Lunar flyby `1959-03-04T22:25Z` (`58,983 km`). Heliocentric: `a = 1.1015 AU`, `e = 0.07109`, `i = 1.5°`, `P = 398.0 d`. Last contact `1959-03-06T15:40:00Z`. Ephemeris: NONE. Commons: `File:Pioneer 4 meeting.jpg`.

### 2. Ranger 3–9 (1962–1965)
Shared propulsion (Block II/III): JPL monopropellant hydrazine `~222 N` (50 lbf) MCC engine. Ephemeris: NONE (PDS Imaging holds Ranger 7–9 imagery only).

| `mission_id` | `cospar_id` / `satcat_id` | `launch_utc` | `wet_mass_kg` | Timeline / Impact / Outcome |
|---|---|---|---|---|
| `RANGER_3` | `1962-001A` / `221` | `1962-01-26T20:30Z` | `330` (`327` Astro.) | Missed Moon by `36,874 km` (`1962-01-28`) → heliocentric |
| `RANGER_4` | `1962-012A` / `280` | `1962-04-23T20:50:00Z` | `328` | Far-side impact `1962-04-26T12:49:53Z` (`15.5°S, 130.7°W`) |
| `RANGER_5` | `1962-055A` / `439` | `1962-10-18T16:59:00Z` | `342.46` | Missed Moon by `724 km` (`1962-10-21`) → heliocentric (`i=0.44°`, `P=370.22 d`) |
| `RANGER_6` | `1964-007A` / `747` | `1964-01-30T15:49:09Z` | `~366` est. | Impact `1964-02-02`; TV cameras failed |
| `RANGER_7` | `1964-041A` / `00842` | `1964-07-28` | `365.7` | 4,308 photos; impact `1964-07-31T13:25:48.82Z` (`10.70°S, 20.67°W`) |
| `RANGER_8` | `1965-010A` / `1086` | `1965-02-17` | `~367` est. | Impact `1965-02-20T09:57:36.756Z` (`2.6377°N, 24.7881°E`) |
| `RANGER_9` | `1965-023A` / `1294` | `1965-03-21` | `~367` est. | 5,814 photos; impact `1965-03-24` (`12.9°S, 2.4°W`) |

### 3. Surveyor 1–7 (1966–1968)
Shared propulsion: **Thiokol TE-M-364-1 (STAR 37)** solid retro motor (`43.50 kN`, `Isp 260 s`, `558 kg` prop, 42 s burn) + 3× **Thiokol-RMD** throttleable verniers. Ephemeris: NONE.

| `mission_id` | `cospar_id` / `satcat_id` | `launch_utc` | Mass (`wet` / `dry`) | Landing / Impact UTC & Site |
|---|---|---|---|---|
| `SURVEYOR_1` | `1966-045A` / `02185` | `1966-05-30T14:41:01Z` | `995.2` / `294.3` | Land `1966-06-02T06:17:36Z` (`2.474°S, 43.339°W`); EOM `1967-01-07` |
| `SURVEYOR_2` | `1966-084A` / `02425` | `1966-09-20T12:32:00Z` | `995.2` / `292` | Impact `1966-09-23T03:18Z` near Copernicus |
| `SURVEYOR_3` | `1967-035A` / `02756` | `1967-04-17T07:05:01Z` | `1,026` / `296` | Land `1967-04-20T00:04:53Z` (`3.01612°S, 23.41791°W`); Apollo 12 visited |
| `SURVEYOR_4` | `1967-068A` / `02875` | `1967-07-14T11:53:29Z` | `1,037.4` / `283` | Impact `1967-07-17T02:05:00Z` (`0.45°N, 1.39°W`) |
| `SURVEYOR_5` | `1967-084A` / `02937` | `1967-09-08T07:57:01Z` | `1,006` / `303` | Land `1967-09-11T00:46:44Z` (`1.41°N, 23.18°E`) |
| `SURVEYOR_6` | `1967-112A`? / `03031` | `1967-11-07T07:39:01Z` | `1,008.3` / `299.6` | Land `1967-11-10T01:01:06Z` (`0.47430°N, 1.4275°W`); hop `11-17T10:32Z` |
| `SURVEYOR_7` | `1968-001A`? / `03091` | `1968-01-07T06:30:00Z` | `1,040.1` / `305.7` | Land `1968-01-10T01:05:36Z` (`40.9810°S, 11.51277°W`) |

### 4. Lunar Orbiter 1–5 (1966–1967)
**重要勘误**: NAIF ID `-156` 是 **Aditya-L1**，绝非 Lunar Orbiter！本系列公开 SPK 为 **NONE**。VCE 推进：`445 N`（100 lbf）级 N₂O₄/Aerozine-50。

| `mission_id` | `cospar_id` / `satcat_id` | `launch_utc` | `wet_mass_kg` | LOI / Orbit / Impact UTC & Site |
|---|---|---|---|---|
| `LUNAR_ORBITER_1` | `1966-073A` / `2394` | `1966-08-10T19:31Z` | `386.9` | LOI `08-14`; `189.1–40.5 × 1,866.8 km`, `i=12°`, `P=208.1 min`; impact `1966-10-29T13:29:06Z` |
| `LUNAR_ORBITER_2` | `1966-100A` / `2534` | `1966-11-06T23:21:00Z` | `385.6` | LOI `11-10`; `196 × 1,850 km`, `i=11.8°`; impact `1967-10-11T07:12:54Z` |
| `LUNAR_ORBITER_3` | unverified / `2666` | `1967-02-05T01:17:01Z` | `385.6` | LOI `02-08T21:54Z`; `a=2,694 km`, `e=0.33`, `i=20.9°` (infobox `1,791×3,598 km` 为半径!); impact `1967-10-09T10:27:11Z` |
| `LUNAR_ORBITER_4` | `1967-041A` / `2772` | `1967-05-04T22:25:00Z` | `385.6` | LOI `05-08T21:54Z`; `a=6,152.5 km`, `e=0.28`, `i=85.5°`, `P=721 min` (infobox `4,449×7,856 km` 为半径!); impact ≤ `1967-10-31` |
| `LUNAR_ORBITER_5` | `1967-075A` / `2907` | `1967-08-01T22:32:00Z` | `385.6` | LOI `08-05`; `194.5 × 6,023 km`; impact `1968-01-31T07:58:08Z` |

### 5. Explorer 33, 35 & 49 (1966–1973)
- **`EXPLORER_33`** (`1966-058A` / `2258`): Launch `1966-07-01`, `93.4 kg` wet (`~57 kg` dry), Thiokol TE-M-458. Missed LOI → HEO `30,550 × 449,174 km`, `i=28.9°`. **SPDF/SSCWeb** 覆盖 **Jul 1966 – Jul 1968**.
- **`EXPLORER_35`** (`1967-070A` / `2884`): Launch `1967-07-19T14:19:02Z`, `104.3 kg` wet (`67 kg` dry), Thiokol TE-M-458. Lunar orbit `800 × 7,692 km`, `i=147°`; EOM `1973-06-24`. Listed in **SPDF/SSCWeb**.
- **`EXPLORER_49`** (`1973-039A` / unverified): Launch `1973-06-10T14:13:00Z`, `330.2 kg` (`200 kg` lunar orbit). LOI `1973-06-15T07:21Z`, `P=221.17 min`. Ref: *AIAA Paper 74-810*.

### 6. HGS-1 / AsiaSat 3 / PAS-22 (1997–1998)
- **`HGS_1`** (`1997-086A` / `25126`): Hughes **HS-601HP**, launch `1997-12-24T23:19:00Z`, Proton-K/Blok DM-2M, Baikonur 81/23. Mass: `3,465 kg` wet / `2,500 kg` dry (Wiki; Flight Atlas `1,822 kg`). Propulsion: **1 × Marquardt R-4D** (`490 N`, `Isp 312 s`).
- **Trajectory:** Stranded at `i=51.6°` GTO → **1st lunar flyby `1998-05-13T19:00Z` (`6,200 km` alt)** → **2nd lunar flyby `1998-06-06T16:30Z` (`34,300 km`)** → inclined GEO (`35,608 × 35,994 km`, `i=13.4°`). Deactivated July 2002.
- **Ephemeris:** NORAD TLE `25126` + Ocampo (2005) *Ann NY Acad Sci* 1065:232–253. Commons: `File:Asiasat-3.gif`.

### UNVERIFIED / GAPS:
- Ranger 6 impact UTC & coords; Ranger 7–9 exact launch UTC; Ranger 9 exact impact UTC; Explorer 33 launch UTC; Explorer 35 LOI UTC; Explorer 49 `satcat_id`, `rp×ra`, `i`, EOM.
- Lunar Orbiter 3 `cospar_id`; Surveyor 6/7 `cospar_id` pending confirmation.
- Exact `Isp`/thrust for Ranger 50-lbf, Surveyor verniers, Lunar Orbiter VCE, Explorer 33/35 TE-M-458, Explorer 49 AKM.
