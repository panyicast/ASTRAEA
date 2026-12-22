/**
 * Astronomical coordinate frames, solar ephemeris fallback, and body orientation math.
 * Internal vectors are in km / unitless astronomical coordinates (EME2000/ICRF unless noted),
 * matching hpop/src/lunar_hpop/time_frames.py.
 */

const DEG2RAD = Math.PI / 180.0;
const JD_J2000 = 2451545.0;
const SECONDS_PER_DAY = 86400.0;
const TT_MINUS_TAI = 32.184;
const DEFAULT_SE_Z = [0.0, -0.397777156, 0.917482062]; // J2000 ecliptic north normal

function mod360(deg) {
  const r = deg % 360.0;
  return r < 0 ? r + 360.0 : r;
}

function dot3(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

function cross3(a, b) {
  return [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];
}

function normalize3(v, fallback = [1, 0, 0]) {
  const n = Math.hypot(v[0], v[1], v[2]);
  if (!Number.isFinite(n) || n <= 1e-12) return [...fallback];
  return [v[0] / n, v[1] / n, v[2] / n];
}

function rotX(angle) {
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  return [
    [1, 0, 0],
    [0, c, s],
    [0, -s, c],
  ];
}

function rotZ(angle) {
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  return [
    [c, s, 0],
    [-s, c, 0],
    [0, 0, 1],
  ];
}

export function mat3MulVec(R, v) {
  return [
    R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2],
    R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
    R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2],
  ];
}

export function mat3MulMat3(A, B) {
  const out = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
  ];
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      out[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
    }
  }
  return out;
}

export function mat3Transpose(A) {
  return [
    [A[0][0], A[1][0], A[2][0]],
    [A[0][1], A[1][1], A[2][1]],
    [A[0][2], A[1][2], A[2][2]],
  ];
}

/**
 * Convert an Astro 3x3 rotation matrix R into 16 row-major elements for THREE.Matrix4.set(...),
 * corresponding to M_a2t * R * M_a2t^T where astroToThree([x,y,z]) = [x, z, -y].
 */
export function astroMat3ToThreeElements(R) {
  return [
     R[0][0],  R[0][2], -R[0][1], 0,
     R[2][0],  R[2][2], -R[2][1], 0,
    -R[1][0], -R[1][2],  R[1][1], 0,
     0,        0,        0,       1,
  ];
}

/**
 * Analytical USNO / Astronomical Almanac geocentric Sun unit vector in EME2000/J2000.
 * Accurate to ~0.01 deg across 1950-2050, used as fallback when solar_ephem is absent.
 */
export function computeSunDirEME2000(jdTdb) {
  const d = jdTdb - JD_J2000;
  const g = mod360(357.528 + 0.9856003 * d) * DEG2RAD;
  // Use J2000 sidereal rate (tropical rate minus general precession in longitude)
  // and fixed J2000 mean obliquity so the vector is in EME2000/J2000, not EoD.
  const qJ2000 = mod360(280.4606 + 0.98560912 * d);
  const L = (qJ2000 + 1.915 * Math.sin(g) + 0.020 * Math.sin(2.0 * g)) * DEG2RAD;
  const eps = 23.4392911 * DEG2RAD;
  return normalize3([
    Math.cos(L),
    Math.cos(eps) * Math.sin(L),
    Math.sin(eps) * Math.sin(L),
  ]);
}

/**
 * Sample DE440s solar ephemeris from mission JSON (with analytical fallback).
 */
export function sampleSolarEphem(missionData, jdTdb) {
  const se = missionData && missionData.solar_ephem;
  if (se && Array.isArray(se.jd) && se.jd.length >= 2) {
    const jds = se.jd;
    const n = jds.length;
    let i0 = 0;
    let i1 = 0;
    let f = 0.0;

    if (jdTdb <= jds[0]) {
      i0 = 0;
      i1 = 0;
    } else if (jdTdb >= jds[n - 1]) {
      i0 = n - 1;
      i1 = n - 1;
    } else {
      let lo = 0;
      let hi = n - 1;
      while (lo + 1 < hi) {
        const mid = (lo + hi) >> 1;
        if (jds[mid] <= jdTdb) lo = mid;
        else hi = mid;
      }
      i0 = lo;
      i1 = hi;
      const denom = jds[i1] - jds[i0];
      f = denom > 0 ? (jdTdb - jds[i0]) / denom : 0.0;
    }

    let sunDirEme = [1, 0, 0];
    if (Array.isArray(se.sun_dir_eme2000) && se.sun_dir_eme2000.length === n) {
      const s0 = se.sun_dir_eme2000[i0];
      const s1 = se.sun_dir_eme2000[i1];
      sunDirEme = normalize3([
        s0[0] + (s1[0] - s0[0]) * f,
        s0[1] + (s1[1] - s0[1]) * f,
        s0[2] + (s1[2] - s0[2]) * f,
      ]);
    }

    let moonHEme = null;
    if (Array.isArray(se.moon_h_eme2000) && se.moon_h_eme2000.length === n) {
      const h0 = se.moon_h_eme2000[i0];
      const h1 = se.moon_h_eme2000[i1];
      moonHEme = normalize3([
        h0[0] + (h1[0] - h0[0]) * f,
        h0[1] + (h1[1] - h0[1]) * f,
        h0[2] + (h1[2] - h0[2]) * f,
      ], [0, 0, 1]);
    }

    const seZEme = Array.isArray(se.se_z_eme2000) && se.se_z_eme2000.length === 3
      ? normalize3(se.se_z_eme2000, DEFAULT_SE_Z)
      : [...DEFAULT_SE_Z];

    return { sunDirEme, moonHEme, seZEme };
  }

  return {
    sunDirEme: computeSunDirEME2000(jdTdb),
    moonHEme: null,
    seZEme: [...DEFAULT_SE_Z],
  };
}

function buildOrthonormalBasis(xHat, zHint) {
  const proj = dot3(zHint, xHat);
  let zCand = [
    zHint[0] - proj * xHat[0],
    zHint[1] - proj * xHat[1],
    zHint[2] - proj * xHat[2],
  ];
  if (Math.hypot(zCand[0], zCand[1], zCand[2]) < 1e-8) {
    const fallback = Math.abs(xHat[2]) < 0.9 ? [0, 0, 1] : [0, 1, 0];
    const p2 = dot3(fallback, xHat);
    zCand = [
      fallback[0] - p2 * xHat[0],
      fallback[1] - p2 * xHat[1],
      fallback[2] - p2 * xHat[2],
    ];
  }
  const zHat = normalize3(zCand, [0, 0, 1]);
  const yHat = normalize3(cross3(zHat, xHat), [0, 1, 0]);
  return [xHat, yHat, zHat];
}

/**
 * Compute 3x3 rotation matrix R_frame mapping EME2000 -> active visualization frame.
 */
export function computeFrameRotation(frame, rMoonEme, sunDirEme, moonHEme, seZEme) {
  if (frame === "SYNODIC") {
    const xHat = normalize3(rMoonEme, [1, 0, 0]);
    const zHint = moonHEme || [0, 0, 1];
    return buildOrthonormalBasis(xHat, zHint);
  }
  if (frame === "SE_SYNODIC") {
    // Sun -> Earth is +X (matching build_data.py: x_se = -r_sun / d_sun)
    const xHat = normalize3([-sunDirEme[0], -sunDirEme[1], -sunDirEme[2]], [-1, 0, 0]);
    const zHint = seZEme || DEFAULT_SE_Z;
    return buildOrthonormalBasis(xHat, zHint);
  }
  return [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
}

// Complete IERS Bulletin C 72 leap seconds (TAI - UTC) table valid 1972-01-01 through 2026+
// Matches hpop/src/lunar_hpop/time_frames.py
const LEAP_SECOND_JD_EPOCHS = [
  [Date.UTC(1972, 0, 1) / 86400000 + 2440587.5, 10],
  [Date.UTC(1972, 6, 1) / 86400000 + 2440587.5, 11],
  [Date.UTC(1973, 0, 1) / 86400000 + 2440587.5, 12],
  [Date.UTC(1974, 0, 1) / 86400000 + 2440587.5, 13],
  [Date.UTC(1975, 0, 1) / 86400000 + 2440587.5, 14],
  [Date.UTC(1976, 0, 1) / 86400000 + 2440587.5, 15],
  [Date.UTC(1977, 0, 1) / 86400000 + 2440587.5, 16],
  [Date.UTC(1978, 0, 1) / 86400000 + 2440587.5, 17],
  [Date.UTC(1979, 0, 1) / 86400000 + 2440587.5, 18],
  [Date.UTC(1980, 0, 1) / 86400000 + 2440587.5, 19],
  [Date.UTC(1981, 6, 1) / 86400000 + 2440587.5, 20],
  [Date.UTC(1982, 6, 1) / 86400000 + 2440587.5, 21],
  [Date.UTC(1983, 6, 1) / 86400000 + 2440587.5, 22],
  [Date.UTC(1985, 6, 1) / 86400000 + 2440587.5, 23],
  [Date.UTC(1988, 0, 1) / 86400000 + 2440587.5, 24],
  [Date.UTC(1990, 0, 1) / 86400000 + 2440587.5, 25],
  [Date.UTC(1991, 0, 1) / 86400000 + 2440587.5, 26],
  [Date.UTC(1992, 6, 1) / 86400000 + 2440587.5, 27],
  [Date.UTC(1993, 6, 1) / 86400000 + 2440587.5, 28],
  [Date.UTC(1994, 6, 1) / 86400000 + 2440587.5, 29],
  [Date.UTC(1996, 0, 1) / 86400000 + 2440587.5, 30],
  [Date.UTC(1997, 6, 1) / 86400000 + 2440587.5, 31],
  [Date.UTC(1999, 0, 1) / 86400000 + 2440587.5, 32],
  [Date.UTC(2006, 0, 1) / 86400000 + 2440587.5, 33],
  [Date.UTC(2009, 0, 1) / 86400000 + 2440587.5, 34],
  [Date.UTC(2012, 6, 1) / 86400000 + 2440587.5, 35],
  [Date.UTC(2015, 6, 1) / 86400000 + 2440587.5, 36],
  [Date.UTC(2017, 0, 1) / 86400000 + 2440587.5, 37],
];

// USNO historic_deltat.data half-year knots for pre-1972 Delta-T = TT - UT1 (seconds)
const HISTORICAL_DELTA_T_KNOTS = [
  [1957.0, 31.677], [1957.5, 31.923],
  [1958.0, 32.166], [1958.5, 32.449],
  [1959.0, 32.671], [1959.5, 32.919],
  [1960.0, 33.150], [1960.5, 33.397],
  [1961.0, 33.584], [1961.5, 33.804],
  [1962.0, 33.992], [1962.5, 34.240],
  [1963.0, 34.466], [1963.5, 34.731],
  [1964.0, 35.030], [1964.5, 35.400],
  [1965.0, 35.738], [1965.5, 36.147],
  [1966.0, 36.546], [1966.5, 36.995],
  [1967.0, 37.429], [1967.5, 37.879],
  [1968.0, 38.291], [1968.5, 38.753],
  [1969.0, 39.204], [1969.5, 39.707],
  [1970.0, 40.182], [1970.5, 40.706],
  [1971.0, 41.170], [1971.5, 41.686],
  [1972.0, 42.227],
];

function deltaTSecondsFromJdTdb(jdTdb) {
  const firstJdTdb = LEAP_SECOND_JD_EPOCHS[0][0] + (10 + TT_MINUS_TAI) / SECONDS_PER_DAY;
  if (jdTdb < firstJdTdb) {
    const decYear = 2000.0 + (jdTdb - JD_J2000) / 365.25;
    if (decYear <= HISTORICAL_DELTA_T_KNOTS[0][0]) return HISTORICAL_DELTA_T_KNOTS[0][1];
    const last = HISTORICAL_DELTA_T_KNOTS[HISTORICAL_DELTA_T_KNOTS.length - 1];
    if (decYear >= last[0]) return last[1];
    for (let i = 0; i < HISTORICAL_DELTA_T_KNOTS.length - 1; i += 1) {
      const [y0, dt0] = HISTORICAL_DELTA_T_KNOTS[i];
      const [y1, dt1] = HISTORICAL_DELTA_T_KNOTS[i + 1];
      if (decYear >= y0 && decYear <= y1) {
        return dt0 + ((decYear - y0) / (y1 - y0)) * (dt1 - dt0);
      }
    }
    return last[1];
  }
  let leapSec = 10;
  for (let i = 0; i < LEAP_SECOND_JD_EPOCHS.length; i += 1) {
    const [jdUtc, ls] = LEAP_SECOND_JD_EPOCHS[i];
    if (jdTdb >= jdUtc + (ls + TT_MINUS_TAI) / SECONDS_PER_DAY) {
      leapSec = ls;
    } else {
      break;
    }
  }
  return leapSec + TT_MINUS_TAI;
}

/**
 * IAU 2006/2000A Earth Rotation Angle (ERA) in radians.
 */
export function earthRotationAngleRad(jdTdb) {
  const jdUt1 = jdTdb - deltaTSecondsFromJdTdb(jdTdb) / SECONDS_PER_DAY;
  const dUt1 = jdUt1 - JD_J2000;
  const rawTurns = 0.7790572732640 + 1.00273781191135448 * dUt1;
  const turns = ((rawTurns % 1.0) + 1.0) % 1.0;
  return turns * 2.0 * Math.PI;
}

/**
 * IAU 2015 Moon body-fixed -> EME2000/ICRF rotation matrix (3x3).
 * Exact transpose of moon_rotation_matrix(jd_tdb) in lunar_hpop/time_frames.py.
 */
export function moonBodyToEmeMatrix(jdTdb) {
  const d = jdTdb - JD_J2000;
  const t = d / 36525.0;

  const e1 = (125.045 - 0.0529921 * d) * DEG2RAD;
  const e2 = (250.089 - 0.1059842 * d) * DEG2RAD;
  const e3 = (260.008 + 13.0120009 * d) * DEG2RAD;
  const e4 = (176.625 + 13.3407154 * d) * DEG2RAD;
  const e5 = (357.529 + 0.9856003 * d) * DEG2RAD;
  const e6 = (311.589 + 26.4057084 * d) * DEG2RAD;
  const e7 = (134.963 + 13.0649930 * d) * DEG2RAD;
  const e8 = (276.617 + 0.3287146 * d) * DEG2RAD;
  const e9 = (34.226 + 1.7484877 * d) * DEG2RAD;
  const e10 = (15.134 - 0.1589763 * d) * DEG2RAD;
  const e11 = (119.743 + 0.0036096 * d) * DEG2RAD;
  const e12 = (239.961 + 0.1643573 * d) * DEG2RAD;
  const e13 = (25.053 + 12.9590088 * d) * DEG2RAD;

  const alpha0Deg =
    269.9949 +
    0.0031 * t -
    3.8787 * Math.sin(e1) -
    0.1204 * Math.sin(e2) +
    0.0700 * Math.sin(e3) -
    0.0172 * Math.sin(e4) +
    0.0072 * Math.sin(e6) -
    0.0052 * Math.sin(e10) +
    0.0043 * Math.sin(e13);

  const delta0Deg =
    66.5392 +
    0.0130 * t +
    1.5419 * Math.cos(e1) +
    0.0239 * Math.cos(e2) -
    0.0278 * Math.cos(e3) +
    0.0068 * Math.cos(e4) -
    0.0029 * Math.cos(e6) +
    0.0009 * Math.cos(e7) +
    0.0008 * Math.cos(e10) -
    0.0009 * Math.cos(e13);

  const wDeg =
    38.3213 +
    13.17635815 * d -
    1.4e-12 * d * d +
    3.5610 * Math.sin(e1) +
    0.1208 * Math.sin(e2) -
    0.0642 * Math.sin(e3) +
    0.0158 * Math.sin(e4) +
    0.0252 * Math.sin(e5) -
    0.0066 * Math.sin(e6) -
    0.0047 * Math.sin(e7) -
    0.0046 * Math.sin(e8) +
    0.0028 * Math.sin(e9) +
    0.0052 * Math.sin(e10) +
    0.0040 * Math.sin(e11) +
    0.0019 * Math.sin(e12) -
    0.0044 * Math.sin(e13);

  const alpha0 = alpha0Deg * DEG2RAD;
  const delta0 = delta0Deg * DEG2RAD;
  const w = mod360(wDeg) * DEG2RAD;

  const emeToMoon = mat3MulMat3(
    rotZ(w),
    mat3MulMat3(rotX(Math.PI / 2.0 - delta0), rotZ(Math.PI / 2.0 + alpha0))
  );
  return mat3Transpose(emeToMoon);
}

/**
 * IAU 2015 Mars body-fixed -> EME2000/ICRF rotation matrix (3x3).
 * Exact transpose of mars_rotation_matrix(jd_tdb) in lunar_hpop/time_frames.py.
 */
export function marsBodyToEmeMatrix(jdTdb) {
  const d = jdTdb - JD_J2000;
  const t = d / 36525.0;
  const alpha0 = (317.68143 - 0.1061 * t) * DEG2RAD;
  const delta0 = (52.88650 - 0.0609 * t) * DEG2RAD;
  const w = mod360(176.630 + 350.89198226 * d) * DEG2RAD;

  const emeToMars = mat3MulMat3(
    rotZ(w),
    mat3MulMat3(rotX(Math.PI / 2.0 - delta0), rotZ(Math.PI / 2.0 + alpha0))
  );
  return mat3Transpose(emeToMars);
}

/**
 * IAU 2015 Venus body-fixed -> EME2000/ICRF rotation matrix (3x3).
 * Exact transpose of venus_rotation_matrix(jd_tdb) in lunar_hpop/time_frames.py.
 */
export function venusBodyToEmeMatrix(jdTdb) {
  const d = jdTdb - JD_J2000;
  const alpha0 = 272.76 * DEG2RAD;
  const delta0 = 67.16 * DEG2RAD;
  const w = mod360(160.20 - 1.4813688 * d) * DEG2RAD;

  const emeToVenus = mat3MulMat3(
    rotZ(w),
    mat3MulMat3(rotX(Math.PI / 2.0 - delta0), rotZ(Math.PI / 2.0 + alpha0))
  );
  return mat3Transpose(emeToVenus);
}

/**
 * IAU 2015 Mercury body-fixed -> EME2000/ICRF rotation matrix (3x3).
 * Exact transpose of mercury_rotation_matrix(jd_tdb) in lunar_hpop/time_frames.py.
 */
export function mercuryBodyToEmeMatrix(jdTdb) {
  const d = jdTdb - JD_J2000;
  const t = d / 36525.0;
  const alpha0 = (281.0103 - 0.0328 * t) * DEG2RAD;
  const delta0 = (61.4155 - 0.0049 * t) * DEG2RAD;
  const m1 = (174.7910857 + 4.092335 * d) * DEG2RAD;
  const wDeg = mod360(
    329.5988
      + 6.1385108 * d
      + 0.01067257 * Math.sin(m1)
      - 0.00112309 * Math.sin(2.0 * m1)
      - 0.00011040 * Math.sin(3.0 * m1)
      - 0.00002539 * Math.sin(4.0 * m1)
      - 0.00000571 * Math.sin(5.0 * m1)
  );
  const w = wDeg * DEG2RAD;

  const emeToMercury = mat3MulMat3(
    rotZ(w),
    mat3MulMat3(rotX(Math.PI / 2.0 - delta0), rotZ(Math.PI / 2.0 + alpha0))
  );
  return mat3Transpose(emeToMercury);
}
