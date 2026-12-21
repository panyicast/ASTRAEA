# 美日现代火星任务调研档案（1998–2026，11 项）

- **核查日期**: `2026-12-21`
- **亮点**: **全部 11 项均拥有公开 JPL Horizons ID！** 包含 2025-11-13 发射的 `ESCAPADE Blue/Gold`（2026-11-07/09 已完成地球飞掠！）与 2026-10-19 发射的 `JAXA MMX`。

| `mission_id` | Official Name (EN / CN) | Agency | `cospar_id` | `satcat_id` | `launch_utc` | `wet_mass_kg` | Horizons ID | Status (`2026-12-21`) |
|---|---|---|---|---|---|---|---|---|
| `MER_A_SPIRIT` | *Spirit* (MER-2) / 勇气号 | NASA / JPL | `2003-027A` | `27827` | `2003-06-10T17:58:47Z` | `1,063` | **`-254`** | Inactive (EOM `2011-05-25`) |
| `MER_B_OPPORTUNITY` | *Opportunity* (MER-1) / 机遇号 | NASA / JPL | `2003-032A` | `27849` | `2003-07-08T03:18:15Z` | `1,063` | **`-253`** | Inactive (EOM `2019-02-13`) |
| `PHOENIX` | Phoenix Mars Lander / 凤凰号 | NASA / U. Arizona | `2007-034A` | `32003` | `2007-08-04T09:26:34Z` | `670` | **`-84`** | Inactive (Last signal `2008-11-02`) |
| `MSL_CURIOSITY` | *Curiosity* / 好奇号 | NASA / JPL | `2011-070A` | `37936` | `2011-11-26T15:02:00.211Z` | `3,893` | **`-76`** | **Active on Mars** |
| `INSIGHT` | InSight / 洞察号 | NASA / JPL | `2018-042A` | `43457` | `2018-05-05T11:05Z` | `694` | **`-189`** | Inactive (EOM `2022-12-21`) |
| `MARCO_A_WALLE` | MarCO-A (*Wall-E*) | NASA / JPL | `2018-042B` | `43458` | `2018-05-05T11:05Z` | `13.5` | **`-65`** | Inactive (Last contact `2019-01-04`) |
| `MARCO_B_EVA` | MarCO-B (*Eva*) | NASA / JPL | `2018-042C` | `43459` | `2018-05-05T11:05Z` | `13.5` | **`-66`** | Inactive (Last contact `2018-12-29`) |
| `ESCAPADE_BLUE` | ESCAPADE *Blue* | NASA / UC Berkeley | `2025-260A` | `66451` | `2025-11-13T20:55:01Z` | `535` | **`-9`** | **Active, en route to Mars** |
| `ESCAPADE_GOLD` | ESCAPADE *Gold* | NASA / UC Berkeley | `2025-260B` | `66452` | `2025-11-13T20:55:01Z` | `535` | **`-10`** | **Active, en route to Mars** |
| `NOZOMI_PLANET_B` | *Nozomi* (PLANET-B) / 希望号 | ISAS (JAXA) | `1998-041A` | `25383` | `1998-07-03T18:12Z` | `540` | **`-178`** | Inactive (flyby only `2003-12-14`) |
| `MMX` | Martian Moons eXploration | JAXA | `2026-236A` | `101109` | `2026-10-19T19:41:03Z` | `4,480` | **`-239`** | **Active, cruise to Mars** |

### 关键推进、轨道与星历段明细
- **`MER_A_SPIRIT` (`-254`)**: `1,063 kg` wet (`50 kg` prop, `185 kg` rover). EDL `2004-01-04T04:20Z` → `04:25:32Z` (`14.5684°S, 175.4726°E`). Horizons: `mer2_cruise` + `mer2_edl_rcb_v1`.
- **`MER_B_OPPORTUNITY` (`-253`)**: `1,063 kg` wet (`50 kg` prop, `185 kg` rover). EDL `2004-01-25T04:49Z` → `04:54:21Z` (`1.9462°S, 354.4734°E`). Horizons: `mer1_cruise` + `mer1_edl_rcb_v1`.
- **`PHOENIX` (`-84`)**: `670 kg` wet / `350 kg` lander dry, 12× Aerojet `MR-107N` (`302 N`, `Isp 230 s`). Land `2008-05-25T23:38Z` (`68.2188°N, 234.2508°E`).
- **`MSL_CURIOSITY` (`-76`)**: `3,893 kg` wet (`899 kg` rover, `401.3 kg` descent hydrazine), 8× `MR-80B` (`400–3,060 N`, `Isp 222–223.5 s`). Land `2012-08-06T05:17:56Z` (`4.5895°S, 137.4417°E`).
- **`INSIGHT` (`-189`)**: `694 kg` wet (`67 kg` prop), `MR-107N` heritage. Land `2018-11-26T19:52:59Z` ERT. PDS4 `insight_spice`.
- **`MARCO_A_WALLE` (`-65`) / `MARCO_B_EVA` (`-66`)**: `13.5 kg` each (6U), VACCO `R-236FA` cold gas (`25 mN` × 8, `ΔV 68.6 m/s`). Mars flyby `2018-11-26T20:00Z`.
- **`ESCAPADE_BLUE` (`-9`) / `ESCAPADE_GOLD` (`-10`)**: `535 kg` wet / `209 kg` dry / `326 kg` prop each (Rocket Lab *Explorer* bus). Earth–Sun L2 loiter → powered Earth flyby: *Blue* `2026-11-07` (`~1,609 km`), *Gold* `2026-11-09` (`~1,046 km`). Planned MOI `2027-09-07` / `09-09`. Horizons tracking through `2026-12-13` / `12-06`, pred to `2027-09-12`.
- **`NOZOMI_PLANET_B` (`-178`)**: `540 kg` wet / `225 kg` dry / `282 kg` prop. Lunar swingbys `1998-09-24`/`12-18`, Earth flybys `1998-12-20`, Dec 2002, `2003-06-19`; Mars flyby `2003-12-14` (`1,000 km`). Horizons planning-only trajectory (`1999-02-08`–`2003-12-14`); NAIF `NOZOMI/`.
- **`MMX` (`-239`)**: Launched **`2026-10-19T19:41:03Z`** (H3-24L F10, Tanegashima LA-Y2). Mass `4,480 kg` wet / `2,100 kg` dry / `2,380 kg` prop (Horizons). `1× 500 N` biprop + `8× 20 N` monoprop. Planned MOI Aug 2027, Phobos QSO Sep 2027–2030, Earth return 2031. Horizons updated `2026-12-08` (`OEM_P_s261019_e261221_n00000-n0013`, pred to `2027-01-16`).

### UNVERIFIED / GAPS:
- `ESCAPADE` exact ArianeGroup biprop engine thrust/`Isp`.
- `MMX` mass split discrepancy between Horizons (`2,380 kg` prop) and Wikipedia module sum (`1,840 + 1,190 = 3,030 kg`).
- `NOZOMI` exact engine model, thrust, and `Isp`.
