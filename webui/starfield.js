// ASTRAEA — High-Precision Multi-Layer J2000 Celestial Starfield & Sun Corona
// Layer 1: Tone-shaped NASA SVS J2000 Milky Way backdrop (eliminates JPEG haze)
// Layer 2: 9,000 DPR-aware spectral pinpoint stars weighted to the real J2000 Galactic Plane
// Layer 3: 64 real J2000 brightest navigational & constellation stars with subtle optical spikes
// Layer 4: 512x512 crisp solar photosphere + corona glow texture

import * as THREE from "three";

const DEG = Math.PI / 180;

// Deterministic PRNG (Mulberry32) so the sky is identical across sessions
function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// Convert J2000 equatorial (RA deg, Dec deg) to Three.js (X, Z, -Y)
function raDecToThree(raDeg, decDeg, radius) {
  const ra = raDeg * DEG;
  const dec = decDeg * DEG;
  const cd = Math.cos(dec);
  const xEq = cd * Math.cos(ra);
  const yEq = cd * Math.sin(ra);
  const zEq = Math.sin(dec);
  return [radius * xEq, radius * zEq, -radius * yEq];
}

// Exact IAU J2000 Galactic (l, b) -> Equatorial (RA, Dec)
const RA_NGP = 192.85948 * DEG;
const DEC_NGP = 27.12825 * DEG;
const L_NCP = 122.93192 * DEG;
const SIN_DEC_NGP = Math.sin(DEC_NGP);
const COS_DEC_NGP = Math.cos(DEC_NGP);

function galacticToRaDecDeg(lDeg, bDeg) {
  const l = lDeg * DEG;
  const b = bDeg * DEG;
  const sb = Math.sin(b);
  const cb = Math.cos(b);
  const sinDec = sb * SIN_DEC_NGP + cb * COS_DEC_NGP * Math.cos(L_NCP - l);
  const dec = Math.asin(Math.max(-1, Math.min(1, sinDec)));
  const y = cb * Math.sin(L_NCP - l);
  const x = sb * COS_DEC_NGP - cb * SIN_DEC_NGP * Math.cos(L_NCP - l);
  let ra = Math.atan2(y, x) + RA_NGP;
  ra = ((ra % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);
  return [ra / DEG, dec / DEG];
}

// Approximate B-V color index -> crisp sRGB star tint
function bvToRgb(bv) {
  const c = Math.max(-0.35, Math.min(2.0, bv));
  if (c < 0.0) {
    // O/B blue-white
    const t = (c + 0.35) / 0.35;
    return [0.64 + 0.28 * t, 0.78 + 0.17 * t, 1.0];
  }
  if (c < 0.4) {
    // A/F pure white
    const t = c / 0.4;
    return [0.92 + 0.08 * t, 0.95 + 0.03 * t, 1.0 - 0.05 * t];
  }
  if (c < 0.9) {
    // G warm solar white-gold
    const t = (c - 0.4) / 0.5;
    return [1.0, 0.98 - 0.11 * t, 0.95 - 0.25 * t];
  }
  if (c < 1.45) {
    // K golden-amber
    const t = (c - 0.9) / 0.55;
    return [1.0, 0.87 - 0.15 * t, 0.70 - 0.24 * t];
  }
  // M coral-red giant
  const t = (c - 1.45) / 0.55;
  return [1.0, 0.72 - 0.14 * t, 0.46 - 0.12 * t];
}

// 64 Real J2000 Brightest Navigational & Constellation Stars: [raDeg, decDeg, vMag, bv]
const BRIGHT_STARS_J2000 = [
  [101.287, -16.716, -1.46, 0.00],  // Sirius
  [95.988, -52.696, -0.74, 0.15],   // Canopus
  [219.902, -60.834, -0.27, 0.71],  // Rigil Kentaurus
  [213.915, 19.182, -0.05, 1.23],   // Arcturus
  [279.235, 38.784, 0.03, 0.00],    // Vega
  [79.172, 45.998, 0.08, 0.80],     // Capella
  [78.634, -8.202, 0.13, -0.03],    // Rigel
  [114.825, 5.225, 0.34, 0.42],     // Procyon
  [24.429, -57.237, 0.46, -0.16],   // Achernar
  [88.793, 7.407, 0.50, 1.85],      // Betelgeuse
  [210.956, -60.373, 0.61, -0.23],  // Hadar
  [297.696, 8.868, 0.76, 0.22],     // Altair
  [186.650, -63.099, 0.76, -0.24],  // Acrux
  [68.980, 16.509, 0.86, 1.54],     // Aldebaran
  [201.298, -11.161, 0.97, -0.23],  // Spica
  [247.352, -26.432, 0.96, 1.83],   // Antares
  [116.329, 28.026, 1.14, 1.00],    // Pollux
  [344.413, -29.622, 1.16, 0.09],   // Fomalhaut
  [310.358, 45.280, 1.25, 0.09],    // Deneb
  [191.930, -59.689, 1.25, -0.23],  // Mimosa
  [152.093, 11.967, 1.35, -0.11],   // Regulus
  [104.656, -28.972, 1.50, -0.21],  // Adhara
  [113.649, 31.888, 1.58, 0.03],    // Castor
  [187.791, -57.113, 1.63, 1.59],   // Gacrux
  [263.402, -37.104, 1.63, -0.22],  // Shaula
  [81.283, 6.350, 1.64, -0.22],     // Bellatrix
  [81.573, 28.607, 1.65, -0.13],    // Elnath
  [138.300, -69.717, 1.68, 0.00],   // Miaplacidus
  [84.053, -1.202, 1.69, -0.19],    // Alnilam (Orion's Belt)
  [332.058, -46.961, 1.74, -0.13],  // Alnair
  [85.190, -1.943, 1.77, -0.21],    // Alnitak (Orion's Belt)
  [193.507, 55.960, 1.77, -0.02],   // Alioth (Big Dipper)
  [165.932, 61.751, 1.79, 1.07],    // Dubhe (Big Dipper)
  [51.081, 49.861, 1.80, 0.48],     // Mirfak
  [107.098, -26.393, 1.84, 0.68],   // Wezen
  [264.330, -42.998, 1.87, 0.40],   // Sargas
  [276.043, -34.385, 1.85, -0.03],  // Kaus Australis
  [125.628, -59.510, 1.86, 1.28],   // Avior
  [206.885, 49.313, 1.86, -0.19],   // Alkaid (Big Dipper)
  [89.882, 44.947, 1.90, 0.03],     // Menkalinan
  [252.166, -69.028, 1.92, 1.44],   // Atria
  [99.428, 16.399, 1.93, 0.00],     // Alhena
  [306.412, -56.735, 1.94, -0.20],  // Peacock
  [131.176, -54.709, 1.96, 0.04],   // Alsephina
  [95.675, -17.956, 1.98, -0.23],   // Mirzam
  [141.897, -8.659, 1.98, 1.44],    // Alphard
  [37.955, 89.264, 1.98, 0.60],     // Polaris
  [31.793, 23.462, 2.00, 1.15],     // Hamal
  [154.993, 19.841, 2.01, 1.15],    // Algieba
  [10.897, -17.987, 2.04, 1.02],    // Diphda
  [200.981, 54.925, 2.23, 0.02],    // Mizar (Big Dipper)
  [165.460, 56.382, 2.37, -0.02],   // Merak (Big Dipper)
  [178.458, 53.695, 2.44, 0.00],    // Phecda (Big Dipper)
  [183.857, 57.033, 3.31, 0.08],    // Megrez (Big Dipper)
  [83.002, -0.299, 2.23, -0.22],    // Mintaka (Orion's Belt)
  [86.939, -9.670, 2.06, -0.17],    // Saiph
  [10.127, 56.537, 2.23, 1.17],     // Schedar (Cassiopeia)
  [2.295, 59.150, 2.27, 0.34],      // Caph (Cassiopeia)
  [14.177, 60.717, 2.47, -0.15],    // Gamma Cas
  [21.454, 60.235, 2.68, 0.13],     // Ruchbah (Cassiopeia)
  [292.680, 27.960, 3.08, 1.13],    // Albireo
  [263.734, 12.560, 2.08, 0.15],    // Rasalhague
  [177.265, 14.572, 2.14, 0.09],    // Denebola
  [2.097, 29.091, 2.06, -0.11],     // Alpheratz
];

export function createSunGlowTexture() {
  const size = 512;
  const c = document.createElement("canvas");
  c.width = size;
  c.height = size;
  const ctx = c.getContext("2d");
  const cx = size / 2;
  const cy = size / 2;

  // Radial solar photosphere + soft logarithmic corona
  const g = ctx.createRadialGradient(cx, cy, 0, cx, cy, cx);
  g.addColorStop(0.0, "rgba(255, 255, 252, 1.0)");
  g.addColorStop(0.055, "rgba(255, 252, 236, 0.99)");
  g.addColorStop(0.11, "rgba(255, 238, 198, 0.78)");
  g.addColorStop(0.22, "rgba(255, 214, 150, 0.34)");
  g.addColorStop(0.42, "rgba(255, 188, 118, 0.10)");
  g.addColorStop(0.72, "rgba(180, 140, 100, 0.025)");
  g.addColorStop(1.0, "rgba(160, 120, 90, 0.0)");
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, size, size);

  // Subtle 6-ray optical diffraction spikes
  ctx.save();
  ctx.translate(cx, cy);
  ctx.globalCompositeOperation = "lighter";
  for (let i = 0; i < 3; i++) {
    ctx.save();
    ctx.rotate((i * Math.PI) / 3 + 0.22);
    const rg = ctx.createLinearGradient(-cx * 0.72, 0, cx * 0.72, 0);
    rg.addColorStop(0.0, "rgba(255, 235, 195, 0.0)");
    rg.addColorStop(0.36, "rgba(255, 240, 210, 0.06)");
    rg.addColorStop(0.5, "rgba(255, 252, 240, 0.24)");
    rg.addColorStop(0.64, "rgba(255, 240, 210, 0.06)");
    rg.addColorStop(1.0, "rgba(255, 235, 195, 0.0)");
    ctx.fillStyle = rg;
    ctx.fillRect(-cx * 0.72, -1.6, cx * 1.44, 3.2);
    ctx.restore();
  }
  ctx.restore();

  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

export function createCelestialSkyDome(starTex) {
  const skyDomeGroup = new THREE.Group();

  // 1. Tone-shaped J2000 Milky Way backdrop + procedural high-res Galactic Band & Great Rift
  const backdropMat = new THREE.ShaderMaterial({
    uniforms: {
      uMap: { value: starTex },
    },
    vertexShader: `
      varying vec2 vUv;
      varying vec3 vDir;
      void main() {
        vUv = uv;
        vDir = normalize(position);
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: `
      uniform sampler2D uMap;
      varying vec2 vUv;
      varying vec3 vDir;

      // Fast smooth 3D value noise for high-resolution Milky Way clouds & dark dust rifts
      float hash31(vec3 p) {
        p = fract(p * 0.1031);
        p += dot(p, p.yzx + 33.33);
        return fract((p.x + p.y) * p.z);
      }
      float vnoise(vec3 p) {
        vec3 i = floor(p);
        vec3 f = fract(p);
        f = f * f * (3.0 - 2.0 * f);
        float n000 = hash31(i + vec3(0.0, 0.0, 0.0));
        float n100 = hash31(i + vec3(1.0, 0.0, 0.0));
        float n010 = hash31(i + vec3(0.0, 1.0, 0.0));
        float n110 = hash31(i + vec3(1.0, 1.0, 0.0));
        float n001 = hash31(i + vec3(0.0, 0.0, 1.0));
        float n101 = hash31(i + vec3(1.0, 0.0, 1.0));
        float n011 = hash31(i + vec3(0.0, 1.0, 1.0));
        float n111 = hash31(i + vec3(1.0, 1.0, 1.0));
        float nx00 = mix(n000, n100, f.x);
        float nx10 = mix(n010, n110, f.x);
        float nx01 = mix(n001, n101, f.x);
        float nx11 = mix(n011, n111, f.x);
        float nxy0 = mix(nx00, nx10, f.y);
        float nxy1 = mix(nx01, nx11, f.y);
        return mix(nxy0, nxy1, f.z);
      }
      float fbm(vec3 p) {
        float v = 0.0;
        float a = 0.52;
        for (int i = 0; i < 4; i++) {
          v += a * vnoise(p);
          p = p * 2.08 + vec3(17.1, 31.7, 11.3);
          a *= 0.5;
        }
        return v;
      }

      // Equirectangular UV matching Three.js SphereGeometry with repeat(-1,1), offset(1,0)
      vec2 dirToEquirectUv(vec3 dir) {
        vec3 n = normalize(dir);
        float u = fract(1.0 - atan(n.z, -n.x) / 6.28318530718);
        float v = clamp(0.5 + asin(clamp(n.y, -1.0, 1.0)) / 3.14159265359, 0.001, 0.999);
        return vec2(u, v);
      }

      vec3 tapMilky(vec3 dir) {
        vec3 lin = max(texture2D(uMap, dirToEquirectUv(dir)).rgb, vec3(0.0));
        vec3 srgb = pow(lin, vec3(1.0 / 2.2));
        // Clamp sharp baked-in stars per tap so only smooth galactic glow passes through
        return min(srgb, vec3(0.28));
      }

      // Isotropic 13-tap 3D tangent-disk blur on unit sphere (zero polar/anisotropic streaks)
      vec3 sampleSmoothMilky3D(vec3 d) {
        vec3 upRef = abs(d.y) < 0.9 ? vec3(0.0, 1.0, 0.0) : vec3(1.0, 0.0, 0.0);
        vec3 t1 = normalize(cross(upRef, d));
        vec3 t2 = cross(d, t1);
        float r1 = 0.011;
        float r2 = 0.023;
        vec3 s = tapMilky(d) * 0.16;
        s += tapMilky(d + ( t1 * 1.0       + t2 * 0.0      ) * r1) * 0.09;
        s += tapMilky(d + ( t1 * 0.5       + t2 * 0.8660254) * r1) * 0.09;
        s += tapMilky(d + (-t1 * 0.5       + t2 * 0.8660254) * r1) * 0.09;
        s += tapMilky(d + (-t1 * 1.0       + t2 * 0.0      ) * r1) * 0.09;
        s += tapMilky(d + (-t1 * 0.5       - t2 * 0.8660254) * r1) * 0.09;
        s += tapMilky(d + ( t1 * 0.5       - t2 * 0.8660254) * r1) * 0.09;
        s += tapMilky(d + ( t1 * 0.8660254 + t2 * 0.5      ) * r2) * 0.05;
        s += tapMilky(d + ( t1 * 0.0       + t2 * 1.0      ) * r2) * 0.05;
        s += tapMilky(d + (-t1 * 0.8660254 + t2 * 0.5      ) * r2) * 0.05;
        s += tapMilky(d + (-t1 * 0.8660254 - t2 * 0.5      ) * r2) * 0.05;
        s += tapMilky(d + ( t1 * 0.0       - t2 * 1.0      ) * r2) * 0.05;
        s += tapMilky(d + ( t1 * 0.8660254 - t2 * 0.5      ) * r2) * 0.05;
        return s;
      }

      void main() {
        // Exact IAU J2000 Equatorial -> Galactic frame (Three.js dir: X=xEq, Y=zEq, Z=-yEq)
        vec3 d = normalize(vDir);
        vec3 eq = vec3(d.x, -d.z, d.y);
        // IAU J2000 Galactic basis vectors in Equatorial ICRF:
        // NGP (b=+90), GC (l=0, b=0), l=90 b=0
        vec3 gZ = vec3(-0.86766615, -0.19807637,  0.45598378);
        vec3 gX = vec3(-0.05487556, -0.87343709, -0.48383502);
        vec3 gY = vec3( 0.49410943, -0.44482963,  0.74698224);

        float sinB = clamp(dot(eq, gZ), -1.0, 1.0);
        float gLonX = dot(eq, gX);
        float gLonY = dot(eq, gY);
        float absB = abs(sinB);

        // Restrict smoothed J2000 texture strictly to the Galactic plane so deep space stays crisp
        float galEnvelope = exp(-pow(absB / 0.30, 2.0));
        vec3 texMilky = vec3(0.0);
        if (galEnvelope > 0.005) {
          vec3 smoothTex = sampleSmoothMilky3D(d);
          texMilky = pow(max(smoothTex - vec3(0.03), vec3(0.0)), vec3(1.22)) * 0.58 * galEnvelope;
        }

        // Broad luminous galactic halo + tighter core band
        float bandBroad = exp(-pow(absB / 0.23, 2.0));
        float bandCore = exp(-pow(absB / 0.095, 2.0));
        // Galactic center bulge (brightest near Sagittarius, l ~ 0)
        float bulge = 0.52 + 0.48 * smoothstep(-0.65, 0.88, gLonX);

        // Infinite-resolution procedural star-cloud wisps + dark Great Rift dust lane
        vec3 gPos = vec3(gLonX, gLonY, sinB);
        float clouds = fbm(gPos * 5.0);
        float fineClouds = fbm(gPos * 13.5 + vec3(4.2, -3.1, 2.7));
        float microWisps = vnoise(gPos * 32.0 + vec3(-7.3, 5.4, 2.1));
        float riftMask = exp(-pow((sinB + (clouds - 0.5) * 0.082) / 0.038, 2.0));
        float riftDark = 1.0 - riftMask * smoothstep(0.34, 0.70, fineClouds) * 0.78;

        float mwIntensity = (
          bandBroad * (0.32 + 0.68 * clouds) * 0.22 +
          bandCore * (0.38 + 0.44 * fineClouds + 0.18 * microWisps) * 0.30
        ) * bulge * riftDark;

        // Warm golden-ivory galactic core transitioning to cool sapphire-silver spiral arms
        vec3 coreColor = vec3(0.92, 0.82, 0.70);
        vec3 armColor = vec3(0.50, 0.66, 0.94);
        vec3 procMilky = mix(armColor, coreColor, smoothstep(0.10, 0.85, gLonX) * bandCore) * mwIntensity;

        vec3 spaceFloor = vec3(0.007, 0.012, 0.025);
        vec3 finalCol = spaceFloor + texMilky * vec3(0.86, 0.91, 1.05) + procMilky;
        gl_FragColor = vec4(finalCol, 1.0);
      }
    `,
    side: THREE.BackSide,
    depthWrite: false,
    depthTest: false,
    fog: false,
    toneMapped: false,
  });

  const skyMesh = new THREE.Mesh(new THREE.SphereGeometry(3000, 64, 48), backdropMat);
  skyMesh.renderOrder = -1000;
  skyMesh.frustumCulled = false;
  skyDomeGroup.add(skyMesh);

  // 2. 15,000 pin-sharp procedural spectral stars weighted to real J2000 Galactic Plane
  const fieldCount = 15000;
  const fieldPos = new Float32Array(fieldCount * 3);
  const fieldCol = new Float32Array(fieldCount * 3);
  const fieldSize = new Float32Array(fieldCount);
  const fieldAlpha = new Float32Array(fieldCount);
  const fieldPhase = new Float32Array(fieldCount);

  const rand = mulberry32(20261220);
  const R_FIELD = 2880;

  for (let i = 0; i < fieldCount; i++) {
    let raDeg;
    let decDeg;
    const isGalactic = i < fieldCount * 0.66;
    if (isGalactic) {
      // Box-Muller Gaussian around galactic plane b = 0
      const u1 = Math.max(1e-6, rand());
      const u2 = rand();
      const zNorm = Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
      const sigma = i < fieldCount * 0.42 ? 7.5 : 19.5;
      const bDeg = Math.max(-89.5, Math.min(89.5, zNorm * sigma));
      const lDeg = rand() * 360.0;
      [raDeg, decDeg] = galacticToRaDecDeg(lDeg, bDeg);
    } else {
      raDeg = rand() * 360.0;
      decDeg = Math.asin(2.0 * rand() - 1.0) / DEG;
    }

    const [x, y, z] = raDecToThree(raDeg, decDeg, R_FIELD);
    fieldPos[i * 3] = x;
    fieldPos[i * 3 + 1] = y;
    fieldPos[i * 3 + 2] = z;

    // Power-law brightness: abundant needle-sharp faint Milky Way dust-stars, selective medium-bright gems
    const p = rand();
    const bright = Math.pow(p, 3.8);
    fieldSize[i] = 1.15 + bright * 3.05;
    fieldAlpha[i] = 0.24 + bright * 0.76;
    fieldPhase[i] = rand() * 6.28318;

    // Realistic spectral distribution (weighted toward A/F/G/K with occasional hot B & warm M)
    const sp = rand();
    let bv;
    if (sp < 0.16) bv = -0.25 + rand() * 0.22;      // O/B blue-white
    else if (sp < 0.44) bv = 0.0 + rand() * 0.35;   // A/F crisp white
    else if (sp < 0.74) bv = 0.38 + rand() * 0.45;  // G solar warm
    else if (sp < 0.93) bv = 0.85 + rand() * 0.55;  // K amber-gold
    else bv = 1.42 + rand() * 0.48;                 // M coral-orange
    const [r, g, b] = bvToRgb(bv);
    fieldCol[i * 3] = r;
    fieldCol[i * 3 + 1] = g;
    fieldCol[i * 3 + 2] = b;
  }

  const fieldGeo = new THREE.BufferGeometry();
  fieldGeo.setAttribute("position", new THREE.BufferAttribute(fieldPos, 3));
  fieldGeo.setAttribute("aColor", new THREE.BufferAttribute(fieldCol, 3));
  fieldGeo.setAttribute("aSize", new THREE.BufferAttribute(fieldSize, 1));
  fieldGeo.setAttribute("aAlpha", new THREE.BufferAttribute(fieldAlpha, 1));
  fieldGeo.setAttribute("aPhase", new THREE.BufferAttribute(fieldPhase, 1));

  const fieldMat = new THREE.ShaderMaterial({
    uniforms: {
      uPixelRatio: { value: Math.min(window.devicePixelRatio || 1, 2) },
      uTime: { value: 0 },
    },
    vertexShader: `
      attribute vec3 aColor;
      attribute float aSize;
      attribute float aAlpha;
      attribute float aPhase;
      uniform float uPixelRatio;
      uniform float uTime;
      varying vec3 vColor;
      varying float vAlpha;
      void main() {
        vColor = aColor;
        float shimmer = 0.94 + 0.06 * sin(uTime * (0.7 + fract(aPhase) * 0.9) + aPhase);
        vAlpha = aAlpha * shimmer;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
        gl_PointSize = clamp(aSize * uPixelRatio, 1.0, 10.5);
      }
    `,
    fragmentShader: `
      varying vec3 vColor;
      varying float vAlpha;
      void main() {
        vec2 uv = gl_PointCoord - 0.5;
        float r2 = dot(uv, uv) * 4.0;
        if (r2 > 1.0) discard;
        // Razor-sharp optical Airy core + tight halo
        float core = exp(-r2 * 22.0);
        float halo = exp(-r2 * 4.6) * 0.24;
        float intensity = (core + halo) * vAlpha;
        // Hotter white center on bright stars
        vec3 col = mix(vColor, vec3(1.0), core * 0.60);
        gl_FragColor = vec4(col * intensity, intensity);
      }
    `,
    transparent: true,
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    depthTest: false,
    fog: false,
    toneMapped: false,
  });

  const fieldPoints = new THREE.Points(fieldGeo, fieldMat);
  fieldPoints.renderOrder = -990;
  fieldPoints.frustumCulled = false;
  skyDomeGroup.add(fieldPoints);

  // 3. 64 Real J2000 Brightest Navigational & Constellation Stars with Optical Diffraction Spikes
  const bCount = BRIGHT_STARS_J2000.length;
  const bPos = new Float32Array(bCount * 3);
  const bCol = new Float32Array(bCount * 3);
  const bSize = new Float32Array(bCount);
  const bSpike = new Float32Array(bCount);
  const bPhase = new Float32Array(bCount);
  const R_BRIGHT = 2820;

  for (let i = 0; i < bCount; i++) {
    const [raDeg, decDeg, vMag, bv] = BRIGHT_STARS_J2000[i];
    const [x, y, z] = raDecToThree(raDeg, decDeg, R_BRIGHT);
    bPos[i * 3] = x;
    bPos[i * 3 + 1] = y;
    bPos[i * 3 + 2] = z;

    const [r, g, b] = bvToRgb(bv);
    bCol[i * 3] = r;
    bCol[i * 3 + 1] = g;
    bCol[i * 3 + 2] = b;

    // Magnitude-calibrated point size: Sirius (-1.46) ~ 22px, 2nd-mag ~ 8.5px
    const normMag = Math.max(0, Math.min(1, (2.8 - vMag) / 4.26));
    bSize[i] = 6.5 + Math.pow(normMag, 1.35) * 16.5;
    bSpike[i] = vMag < 1.85 ? Math.max(0.18, Math.min(1.0, (1.9 - vMag) / 2.6)) : 0.0;
    bPhase[i] = i * 1.6180339;
  }

  const brightGeo = new THREE.BufferGeometry();
  brightGeo.setAttribute("position", new THREE.BufferAttribute(bPos, 3));
  brightGeo.setAttribute("aColor", new THREE.BufferAttribute(bCol, 3));
  brightGeo.setAttribute("aSize", new THREE.BufferAttribute(bSize, 1));
  brightGeo.setAttribute("aSpike", new THREE.BufferAttribute(bSpike, 1));
  brightGeo.setAttribute("aPhase", new THREE.BufferAttribute(bPhase, 1));

  const brightMat = new THREE.ShaderMaterial({
    uniforms: {
      uPixelRatio: { value: Math.min(window.devicePixelRatio || 1, 2) },
      uTime: { value: 0 },
    },
    vertexShader: `
      attribute vec3 aColor;
      attribute float aSize;
      attribute float aSpike;
      attribute float aPhase;
      uniform float uPixelRatio;
      uniform float uTime;
      varying vec3 vColor;
      varying float vSpike;
      varying float vPulse;
      void main() {
        vColor = aColor;
        vSpike = aSpike;
        vPulse = 0.93 + 0.07 * sin(uTime * 1.15 + aPhase);
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
        gl_PointSize = clamp(aSize * uPixelRatio, 5.0, 44.0);
      }
    `,
    fragmentShader: `
      varying vec3 vColor;
      varying float vSpike;
      varying float vPulse;
      void main() {
        vec2 p = (gl_PointCoord - 0.5) * 2.0;
        float r2 = dot(p, p);
        if (r2 > 1.0) discard;

        // Intense white-hot optical core + spectral halo
        float core = exp(-r2 * 44.0) * 1.15;
        float halo = exp(-r2 * 5.8) * 0.42;

        // Delicate 4-point Hubble-style optical diffraction spikes for top-magnitude stars
        float sx = exp(-abs(p.y) * 26.0) * exp(-abs(p.x) * 3.0);
        float sy = exp(-abs(p.x) * 26.0) * exp(-abs(p.y) * 3.0);
        float spikes = (sx + sy) * 0.48 * vSpike;

        float lum = (core + halo + spikes) * vPulse;
        vec3 col = mix(vColor, vec3(1.0), clamp(core * 0.85, 0.0, 1.0));
        gl_FragColor = vec4(col * lum, clamp(lum, 0.0, 1.0));
      }
    `,
    transparent: true,
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    depthTest: false,
    fog: false,
    toneMapped: false,
  });

  const brightPoints = new THREE.Points(brightGeo, brightMat);
  brightPoints.renderOrder = -980;
  brightPoints.frustumCulled = false;
  skyDomeGroup.add(brightPoints);

  function update(elapsedSec, pixelRatio) {
    fieldMat.uniforms.uTime.value = elapsedSec;
    brightMat.uniforms.uTime.value = elapsedSec;
    if (pixelRatio) {
      fieldMat.uniforms.uPixelRatio.value = pixelRatio;
      brightMat.uniforms.uPixelRatio.value = pixelRatio;
    }
  }

  return { skyDomeGroup, update };
}
