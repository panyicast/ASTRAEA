# 苏联中后期与俄罗斯探月任务调研档案（18 项）

- **核查日期**: `2026-12-21`
- **覆盖任务**: `LUNA_11`–`LUNA_14`, `ZOND_4`–`ZOND_8`, `LUNA_15`, `LUNA_16`, `LUNA_20`, `LUNA_24`, `LUNA_17_LUNOKHOD_1`, `LUNA_21_LUNOKHOD_2`, `LUNA_19`, `LUNA_22`, `LUNA_25`

### Cross-Cutting Propulsion & Ephemeris Reference Notes
- **KTDU-5A / KTDU-5 (S5.5 / S5.5A)** (Luna E-6, E-6LF, E-6LS, E-6M, E-6S): `thrust_n = 45,500 N` main (+ `245 N` x 3 turbine-exhaust steering thrusters), `isp_s = 287 s` (vac), AK27I/TG-02, unfueled 48 kg, system mass 138.2 kg.
- **KTDU-417 (11D417 / KRD-417)** (Luna Ye-8, Ye-8-5, Ye-8-LS, Ye-8-5M descent stage): `thrust_n = 18,920 N` max (throttled `7,350 N` vac), `isp_s = 314 s`, AK27I/UDMH.
- **KRD-61 (S5.61)** (Luna Ye-8-5 / Ye-8-5M ascent stage): `thrust_n = 18,800 N` (`18,832 N` per MDPI 2026), `isp_s = 313 s`, N₂O₄/UDMH, single burn 53 s (Δv ~2,600–2,700 m/s).
- **KTDU-53 (S5.53)** (Soyuz 7K-L1 / Zond 4–8): `thrust_n = 4,090 N`, `isp_s = 280 s`, AK27I/UDMH.
- **Public Ephemeris Check:** **JPL Horizons** `NONE` for all 17 Soviet missions (1966–1976). For **Luna 25**, JPL Horizons added the **Fregat upper stage** only on `2023-10-23` under ID **`-9901492`**. **NAIF / PDS / Roscosmos / IKI**: `NONE`.
- **Luna 11 / Luna 14 `rp × ra` 提醒**: Wikipedia 信息框给的是**月心半径**（`1898 x 2931 km` 与 `1894 x 2607 km`），对应月面高度（$R_M = 1,737.4\text{ km}$）约 `161 x 1,194 km` 与 `157 x 870 km`。

### Group 1: Luna 11–14 (1966–1968)

| Field | `LUNA_11` | `LUNA_12` | `LUNA_13` | `LUNA_14` |
|---|---|---|---|---|
| **Official Name** | 月球11号 / Luna 11 (E-6LF No. 101) | 月球12号 / Luna 12 (E-6LF No. 102) | 月球13号 / Luna 13 (E-6M No. 205) | 月球14号 / Luna 14 (E-6LS No. 113) |
| **`cospar_id` / `satcat_id`** | `1966-078A` / `02406` | `1966-094A` / `02508` | `1966-116A` / `02626` | `1968-027A` / `03178` |
| **`launch_utc`** | `1966-08-24T08:03:21Z` | `1966-10-22T...Z` (time unverified) | `1966-12-21T10:19:00Z` | `1968-04-07T10:09:32Z` |
| **Vehicle / Site** | Molniya-M / Baikonur 31/6 | Molniya-M / Baikonur | Molniya-M / Baikonur LC1 | Molniya-M / Baikonur 1/5 |
| **Mass (kg)** | Wet: `1,640`; Dry: `1,136`; Prop: `504` (est.) | Wet: `1,620` | Wet: `1,700` | Wet: `1,640` (`1,700` alt.) |
| **Propulsion** | KTDU-5A (`45,500 N`, `287 s`) | KTDU-5A (`45,500 N`, `287 s`) | KTDU-5A (`45,500 N`, `287 s`) | KTDU-5A (`45,500 N`, `287 s`) |
| **Trajectory / EOM** | LOI `1966-08-27T21:49Z`; `1,898 x 2,931 km` radius (~`161 x 1,194 km` alt), `i=27°`, `P=178 min`; EOM `1966-10-01` | Orbit `~100–196 x 1,740–1,850 km` alt, `i=11.8°` | Landing `1966-12-24T18:01:00Z` (`18.87°N, 297.95°E`) | LOI `1968-04-10T19:25Z`; `1,894 x 2,607 km` radius (~`157 x 870 km` alt), `e=0.16`, `i=42°`, `P=160 min`; EOM `1968-06-24` |

### Group 2: Zond 4–8 (1968–1970, Soyuz 7K-L1)

| Field | `ZOND_4` | `ZOND_5` | `ZOND_6` | `ZOND_7` | `ZOND_8` |
|---|---|---|---|---|---|
| **`cospar_id` / `satcat_id`** | `1968-013A` / `03134` | `1968-076A` / `03394` | `1968-101A` / `03535` | `1969-067A` / `04062` | `1970-088A` / `04591` |
| **`launch_utc`** | `1968-03-02T18:29:23Z` | `1968-09-14T21:42:10Z` | `1968-11-10T19:11:31Z` | `1969-08-07T...Z` | `1970-10-20T19:55:39Z` |
| **Vehicle / Site** | Proton-K/D / Baikonur 81 | Proton-K/D / Baikonur 81 | Proton-K/D / Baikonur 81 | Proton-K/D / Baikonur 81 | Proton-K/D / Baikonur 81/23 |
| **Wet Mass (kg)** | `5,390` (`4,425` Wiki) | `5,390` | `5,375` | `5,379` (`5,680?` Deepcat) | `5,390` |
| **Propulsion** | KTDU-53 (`4,090 N`, `280 s`) | KTDU-53 (`4,090 N`, `280 s`) | KTDU-53 (`4,090 N`, `280 s`) | KTDU-53 (`4,090 N`, `280 s`) | KTDU-53 (`4,090 N`, `280 s`) |
| **Trajectory / EOM** | HEO `191–200 x 400,000 km`, `i=51.53°`; self-destruct `1968-03-07` | Flyby `1968-09-18` (`~1,950 km`); splashdown `1968-09-21` Indian Ocean | Flyby `1968-11-14`; landing `1968-11-17` USSR | Flyby `1969-08-11`; landing `1969-08-14` | Flyby `1970-10-24`; splashdown `1970-10-27` Indian Ocean |

### Group 3 & 4: Luna 15 & Sample Returns (16, 20, 24)

| Field | `LUNA_15` | `LUNA_16` | `LUNA_20` | `LUNA_24` |
|---|---|---|---|---|
| **`cospar_id` / `satcat_id`** | `1969-058A` / `04036` | `1970-072A` / `04527` | `1972-007A` / `05835` | `1976-070A` / `09272` |
| **`launch_utc`** | `1969-07-13T...Z` | `1970-09-12T13:25:52Z` | `1972-02-14T...Z` | `1976-08-09T15:04:12Z` |
| **Wet Mass (kg)** | `5,600` (dry `1,360?` est.) | `5,725` (landed dry `1,880`; ascent `520`) | `~5,600–5,725` est. (VA `39`) | `5,795` (descent dry `1,640.5`, prop `3,539`; ascent `514.8`; VA `34–39`) |
| **Propulsion** | KTDU-417 / KRD-61 | KTDU-417 / KRD-61 | KTDU-417 / KRD-61 | KTDU-417 / KRD-61 |
| **Trajectory / EOM** | LOI `1969-07-17`; impact `1969-07-21` (`17°N, 60°E`) | `111x111 km`, `i=70°`; land `1970-09-20T05:18Z` (`0.5137°S, 56.3638°E`); return `1970-09-24` (`101 g`) | Land `1972-02-21T19:19Z` (`3.57°N, 56.50°E`); ascent `02-22T22:58Z`; return `1972-02-25` (`30–55 g`) | LOI `08-14` (`115x115 km`, `i=120°`, `P=119 min`); land `1976-08-18T06:36Z` (`12.7145°N, 62.2097°E`); ascent `08-19T05:25Z`; return `1976-08-22` (`170.1 g`) |

### Group 5, 6 & 7: Rovers (17, 21), Orbiters (19, 22), and Luna 25 (2023)

| Field | `LUNA_17_LUNOKHOD_1` | `LUNA_21_LUNOKHOD_2` | `LUNA_19` | `LUNA_22` | `LUNA_25` |
|---|---|---|---|---|---|
| **`cospar_id` / `satcat_id`** | `1970-095A` / `04691` | `1973-001A` / `06333` | `1971-082A` / `05488` | `1974-037A` / `07315` | `2023-118A` / unverified |
| **`launch_utc`** | `1970-11-10T14:44:01Z` | `1973-01-08T06:55:38Z` | `1971-09-28T10:00:22Z` | `1974-05-29T08:56:51Z` | `2023-08-10T23:10:57.189Z` |
| **Mass (kg)** | Wet `5,600`; rover `756` (`840` alt) | Landed `1,814`; rover `840` | Wet `5,600` (`5,810` Astro.) | Wet `5,835` (Astro.) | Sep `1,648`; LOI `1,237`; dry `615?` est. |
| **Propulsion** | KTDU-417 | KTDU-417 | KTDU-417 | KTDU-417 | `S5.154.100` (`3.9–4.7 kN`) + 2× `255U.487` (`~600 N`) + 4× `S5.140` + 8× `S5.145` |
| **Trajectory / EOM** | LOI `1970-11-15T22:00Z`; land `11-17T03:47Z` (`38.2378°N, 35.0017°W`); EOM `1971-09-14` (`10.54 km`) | LOI `1973-01-12`; land `01-15T23:35Z` (`25.85°N, 30.45°E`); EOM `1973-05-11` (`39 km`) | LOI `1971-10-03`; `140x140 km` / `e=0.18`, `i=40.58°`, `P=121.13 min`; EOM `1972-11-01` | `220x220 km` init.; EOM Nov 1975 | TLI `08-11T00:07:52Z`; LOI `08-16T08:57Z` (`91.4x112.6 km`, `i=82.087°`); fatal burn `08-19T11:10Z` (127 s vs 84 s); impact `2023-08-19T11:58Z` (`57.865°S, 61.360°E`) |
| **Horizons / Commons** | NONE / `Cat:Luna 17` | NONE / `Cat:Luna 21` | NONE | NONE | `-9901492` (Fregat only) / `File:001 Луна 25 (4).jpg` |

### UNVERIFIED / GAPS:
- Exact `launch_utc` time-of-day missing for `LUNA_12`, `ZOND_7`, `LUNA_15`, `LUNA_20`.
- Exact `dry_mass_kg` / `propellant_mass_kg` splits unverified for `LUNA_12–14`, `ZOND_4–8`, `LUNA_19`, `LUNA_22`.
- `LUNA_25` engine `isp_s` & `satcat_id` (`2023-118A`) unverified.
- `LUNA_24` Earth landing timestamp discrepancy in RSW (`1976-08-22 02:55 MSK` vs `Aug 23 05:55 GMT`); NSSDCA index mislabels `Luna 22`/`Luna 24` launch dates.
- `LUNA_19` infobox mixes `140x140 km` circular and `e=0.18`.
