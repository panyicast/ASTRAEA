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

    const s0 = se.sun_dir_eme2000[i0];
    const s1 = se.sun_dir_eme2000[i1];
    const sunDirEme = normalize3([
      s0[0] + (s1[0] - s0[0]) * f,
      s0[1] + (s1[1] - s0[1]) * f,
      s0[2] + (s1[2] - s0[2]) * f,
    ]);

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

/**
 * IAU 2006/2000A Earth Rotation Angle (ERA) in radians.
 */
export function earthRotationAngleRad(jdTdb) {
  const jdUt1 = jdTdb - (37.0 + TT_MINUS_TAI) / SECONDS_PER_DAY;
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
