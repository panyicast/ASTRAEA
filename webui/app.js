import { createChronicle, bindDossierSections } from "./exhibition.js?v=2";
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { createSpacecraftAssembly } from "./spacecraft.js?v=8";
import { createCelestialSkyDome, createSunGlowTexture } from "./starfield.js?v=13";
import {
  astroMat3ToThreeElements,
  computeFrameRotation,
  earthRotationAngleRad,
  marsBodyToEmeMatrix,
  mat3MulMat3,
  mat3MulVec,
  mercuryBodyToEmeMatrix,
  moonBodyToEmeMatrix,
  sampleSolarEphem,
  venusBodyToEmeMatrix,
} from "./astro.js?v=5";
import {
  applyStaticI18n,
  branchDisplayName,
  branchShortTag,
  getLang,
  localizeDataText,
  localizeDescription,
  pick,
  setLang,
  t,
} from "./i18n.js?v=11";

const R_EARTH_KM = 6378.137;
const R_MOON_KM = 1737.4;
const R_MERCURY_KM = 2439.7;
const R_VENUS_KM = 6051.8;
const R_MARS_KM = 3396.19;
const AU_KM = 149597870.7;
const KM_PER_UNIT = 10000.0; // 1 scene unit = 10,000 km (Earth/Moon/Mars/Mercury/Venus-centered)
const KM_PER_UNIT_HELIO = 10000000.0; // 1 scene unit = 10,000,000 km in Heliocentric ICRF (Mars/Inner)
const KM_PER_UNIT_OUTER_HELIO = 100000000.0; // 1 scene unit = 100,000,000 km (~0.668 AU) for Outer Planets

function escapeHtml(val) {
  if (val === null || val === undefined) return "";
  return String(val)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function safeHref(url) {
  if (typeof url !== "string") return "#";
  const trimmed = url.trim();
  if (/^https?:\/\//i.test(trimmed)) return escapeHtml(trimmed);
  return "#";
}

function safeCssColor(color, fallback = "#38bdf8") {
  if (typeof color !== "string") return fallback;
  const trimmed = color.trim();
  if (/^#[0-9a-fA-F]{3,8}$/.test(trimmed)) return trimmed;
  return fallback;
}

function isInnerMission(m) {
  return !!(m && (m.domain === "inner" || m.category === "mercury" || m.category === "venus"));
}

function isMercuryMission(m) {
  return !!(m && (m.category === "mercury" || m.target_body === "mercury"));
}

function isVenusMission(m) {
  return !!(m && (m.category === "venus" || m.target_body === "venus"));
}

function isMarsMission(m) {
  return !!(m && (m.domain === "mars" || m.category === "mars"));
}

function isSolarHelioMission(m) {
  return !!(m && (m.domain === "solar_helio" || m.category === "solar_helio"));
}

function isSmallBodyMission(m) {
  return !!(m && (m.domain === "small_body" || m.category === "small_body"));
}

function isOuterMission(m) {
  if (!m) return false;
  if (m.category === "mars" || m.category === "solar_helio" || m.category === "small_body") return false;
  return !!(m.domain === "outer" || m.category === "outer");
}

function getKmPerUnit() {
  if (state.frame === "HELIO") {
    return isOuterMission(state.missionData) ? KM_PER_UNIT_OUTER_HELIO : KM_PER_UNIT_HELIO;
  }
  return KM_PER_UNIT;
}

// ==================== APPLICATION STATE ====================
const state = {
  catalog: [],
  filter: "all",
  search: "",
  activeMissionId: null,
  activeBranchId: "primary",
  missionData: null,
  activeView: "home",
  frame: "EME2000", // "EME2000" | "LCI" | "SYNODIC" | "SE_SYNODIC"
  visualScale: false, // Default 1:1 true physical scale so orbits never intersect planets
  showBurns: true,
  showAtmosphere: true,
  showGrid: true,
  showPhasePanel: true,
  zenMode: false,
  playing: true,
  speed: Number(document.getElementById("speed-select").value), // physical mission days per wall-clock second (1x = 1 d/s)
  progress: 0.0, // [0, 1] normalized physical mission elapsed time
  hiddenPhases: new Set(),
  trackSpacecraft: false,
  activeCamMode: "overview",
  sidebarCollapsed: true,
  dirty3D: false,
  missionLoadToken: 0,
  activeFetchController: null,
  missionCache: new Map(),
};

// Cached DOM references for 60fps hot paths (eliminates per-frame getElementById/querySelectorAll)
const dom = {
  workspace: document.querySelector(".workspace"),
  sidebar: document.getElementById("sidebar"),
  sidebarBackdrop: document.getElementById("sidebar-backdrop"),
  btnToggleSidebar: document.getElementById("btn-toggle-sidebar"),
  btnShortcuts: document.getElementById("btn-shortcuts"),
  shortcutsModal: document.getElementById("shortcuts-modal"),
  hdrMissionBadge: document.getElementById("hdr-mission-badge"),
  hudMissionName: document.getElementById("hud-mission-name"),
  hudMissionSub: document.getElementById("hud-mission-sub"),
  tUtc: document.getElementById("t-utc"),
  tPhase: document.getElementById("t-phase"),
  lblRearth: document.getElementById("lbl-rearth"),
  lblRmoon: document.getElementById("lbl-rmoon"),
  lblVel: document.getElementById("lbl-vel"),
  tRearth: document.getElementById("t-rearth"),
  tRmoon: document.getElementById("t-rmoon"),
  tVel: document.getElementById("t-vel"),
  tMass: document.getElementById("t-mass"),
  pbStart: document.getElementById("pb-start"),
  pbEnd: document.getElementById("pb-end"),
  pbMet: document.getElementById("pb-met"),
  scrubber: document.getElementById("time-scrubber"),
  sceneLoading: document.getElementById("scene-loading"),
  sceneLoadingText: document.getElementById("scene-loading-text"),
  sceneError: document.getElementById("scene-error"),
  sceneErrorText: document.getElementById("scene-error-text"),
  btnSceneRetry: document.getElementById("btn-scene-retry"),
};

let lastTelemPhaseKey = "";
let lastTelemLabelKey = "";
let phaseItemNodes = [];
let tlMarkerItems = [];
let lastActivePhaseIdx = -1;
let cameraTransition = null;
const _tmpVecA = new THREE.Vector3();
const _tmpVecB = new THREE.Vector3();
const _tmpVecC = new THREE.Vector3();
const _tmpTrailColor = new THREE.Color("#38bdf8");
let lastTrailColorHex = "#38bdf8";

// ==================== THREE.JS SCENE SETUP ====================
const container = document.getElementById("canvas-container");
const scene = new THREE.Scene();

const camera = new THREE.PerspectiveCamera(45, 1, 0.01, 8000);
camera.position.set(34, 24, 48);

// The archive and chronology are usable even without a WebGL context.
const canvas = document.createElement("canvas");
container.appendChild(canvas);
let renderer;
function ensureRenderer() {
  if (renderer) return true;
  try {
    renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: false, powerPreference: "high-performance" });
    renderer.toneMapping = THREE.ACESFilmicToneMapping;
    renderer.toneMappingExposure = 1.15;
    return true;
  } catch {
    dom.sceneErrorText.textContent = t("webgl_unavailable");
    dom.sceneError.classList.remove("hidden");
    dom.btnSceneRetry.onclick = () => switchView("3d");
    return false;
  }
}

const controls = new OrbitControls(camera, canvas);
controls.enableDamping = true;
controls.dampingFactor = 0.06;
controls.minDistance = 0.04;
controls.maxDistance = 600;
controls.addEventListener("start", () => {
  cameraTransition = null;
  autoFrame = false;
});

// Physically-based Solar Lighting (true DE440s Sun vector updated per epoch)
const ambientLight = new THREE.AmbientLight(0x24344d, 0.22);
scene.add(ambientLight);

const hemiLight = new THREE.HemisphereLight(0x3a5275, 0x111a2b, 0.10);
scene.add(hemiLight);

const sunLight = new THREE.DirectionalLight(0xfff8ee, 3.1);
sunLight.position.set(1500, 0, 0);
scene.add(sunLight);

// Origin Point Light used in HELIO frame so Mars & outer giant planets receive true radial sunlight
const sunPointLight = new THREE.PointLight(0xfff6e0, 0, 0, 0);
sunPointLight.position.set(0, 0, 0);
scene.add(sunPointLight);

// ==================== REAL J2000 STARFIELD & SUN VISUAL ====================
const texLoader = new THREE.TextureLoader();

function loadTex(url) {
  const t = texLoader.load(url);
  t.colorSpace = THREE.SRGBColorSpace;
  return t;
}

const skyGroup = new THREE.Group();
scene.add(skyGroup);

// Multi-layer J2000 Celestial Sky Dome:
// 1) Tone-shaped NASA SVS Milky Way backdrop
// 2) 9,000 DPR-aware spectral stars weighted to the real J2000 Galactic Plane
// 3) 64 real J2000 brightest navigational & constellation stars with subtle optical spikes
const starTex = loadTex("./assets/textures/starfield_j2000.jpg");
starTex.wrapS = THREE.RepeatWrapping;
starTex.wrapT = THREE.ClampToEdgeWrapping;
starTex.generateMipmaps = false;
starTex.minFilter = THREE.LinearFilter;
starTex.magFilter = THREE.LinearFilter;
starTex.anisotropy = 1;

const { skyDomeGroup, update: updateStarfield } = createCelestialSkyDome(starTex);
skyGroup.add(skyDomeGroup);

const sunSprite = new THREE.Sprite(
  new THREE.SpriteMaterial({
    map: createSunGlowTexture(),
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    depthTest: true,
    transparent: true,
    fog: false,
    toneMapped: false,
  })
);
sunSprite.scale.setScalar(260);
sunSprite.renderOrder = -500;
sunSprite.frustumCulled = false;
sunSprite.position.set(2500, 0, 0);
skyGroup.add(sunSprite);

// Reference Grid (refined ecliptic / orbital plane helper)
const gridHelper = new THREE.PolarGridHelper(50, 12, 5, 96, 0x1b365d, 0x0e1d36);
gridHelper.material.transparent = true;
gridHelper.material.opacity = 0.22;
gridHelper.visible = state.showGrid;
scene.add(gridHelper);

// ==================== REAL TEXTURED EARTH & MOON ====================
// Earth Group (Surface + Toggleable Sun-Aware Atmosphere & Clouds)
const earthGroup = new THREE.Group();
const earthGeom = new THREE.SphereGeometry(1, 64, 48);
const earthMat = new THREE.MeshPhongMaterial({
  map: loadTex("./assets/textures/earth_day.jpg"),
  specularMap: texLoader.load("./assets/textures/earth_specular.jpg"),
  specular: new THREE.Color(0x3b6e9c),
  shininess: 24,
});
const earthMesh = new THREE.Mesh(earthGeom, earthMat);
earthGroup.add(earthMesh);

const earthAtmoGroup = new THREE.Group();
earthAtmoGroup.visible = state.showAtmosphere;
earthGroup.add(earthAtmoGroup);

const cloudMesh = new THREE.Mesh(
  new THREE.SphereGeometry(1.012, 48, 36),
  new THREE.MeshPhongMaterial({
    map: loadTex("./assets/textures/earth_clouds.png"),
    transparent: true,
    opacity: 0.44,
    depthWrite: false,
  })
);
earthAtmoGroup.add(cloudMesh);

// Sun-Aware Atmospheric Rayleigh Scattering Halo (BackSide outer limb)
const atmoMat = new THREE.ShaderMaterial({
  uniforms: {
    uSunDir: { value: new THREE.Vector3(1, 0, 0) },
  },
  vertexShader: `
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec4 worldPos = modelMatrix * vec4(position, 1.0);
      vWorldPos = worldPos.xyz;
      vWorldNormal = normalize(mat3(modelMatrix) * normal);
      gl_Position = projectionMatrix * viewMatrix * worldPos;
    }
  `,
  fragmentShader: `
    uniform vec3 uSunDir;
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec3 N = normalize(vWorldNormal);
      vec3 V = normalize(cameraPosition - vWorldPos);
      float limb = clamp(-dot(N, V) / 0.42, 0.0, 1.0);
      float sunDot = dot(N, normalize(uSunDir));
      float dayFactor = smoothstep(-0.22, 0.38, sunDot);
      float twilight = smoothstep(-0.25, 0.05, sunDot) * (1.0 - smoothstep(0.05, 0.35, sunDot));
      vec3 atmoColor = mix(vec3(0.24, 0.62, 1.0), vec3(0.95, 0.48, 0.22), twilight * 0.45);
      float alpha = pow(limb, 2.2) * 0.90 * dayFactor;
      gl_FragColor = vec4(atmoColor * alpha, alpha);
    }
  `,
  blending: THREE.AdditiveBlending,
  side: THREE.BackSide,
  transparent: true,
  depthWrite: false,
});
const atmoMesh = new THREE.Mesh(new THREE.SphereGeometry(1.09, 48, 36), atmoMat);
earthAtmoGroup.add(atmoMesh);

// Sunlit Horizon Veil (FrontSide Fresnel rim)
const atmoRimMat = new THREE.ShaderMaterial({
  uniforms: {
    uSunDir: { value: new THREE.Vector3(1, 0, 0) },
  },
  vertexShader: `
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec4 worldPos = modelMatrix * vec4(position, 1.0);
      vWorldPos = worldPos.xyz;
      vWorldNormal = normalize(mat3(modelMatrix) * normal);
      gl_Position = projectionMatrix * viewMatrix * worldPos;
    }
  `,
  fragmentShader: `
    uniform vec3 uSunDir;
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec3 N = normalize(vWorldNormal);
      vec3 V = normalize(cameraPosition - vWorldPos);
      float fresnel = pow(1.0 - max(dot(N, V), 0.0), 3.6);
      float sunDot = dot(N, normalize(uSunDir));
      float dayFactor = smoothstep(-0.20, 0.35, sunDot);
      float twilight = smoothstep(-0.22, 0.05, sunDot) * (1.0 - smoothstep(0.05, 0.32, sunDot));
      vec3 rimColor = mix(vec3(0.28, 0.66, 1.0), vec3(0.96, 0.52, 0.25), twilight * 0.38);
      float alpha = fresnel * 0.45 * dayFactor;
      gl_FragColor = vec4(rimColor * alpha, alpha);
    }
  `,
  blending: THREE.AdditiveBlending,
  side: THREE.FrontSide,
  transparent: true,
  depthWrite: false,
});
const atmoRimMesh = new THREE.Mesh(new THREE.SphereGeometry(1.006, 48, 36), atmoRimMat);
earthAtmoGroup.add(atmoRimMesh);
scene.add(earthGroup);

// Moon Group (Real LRO Surface Texture + Relief)
const moonGroup = new THREE.Group();
const moonTex = loadTex("./assets/textures/moon_color.jpg");
const moonMat = new THREE.MeshStandardMaterial({
  map: moonTex,
  bumpMap: moonTex,
  bumpScale: 0.025,
  roughness: 0.92,
  metalness: 0.02,
});
const moonMesh = new THREE.Mesh(new THREE.SphereGeometry(1, 64, 48), moonMat);
moonGroup.add(moonMesh);
scene.add(moonGroup);

// Mars Group (Surface Texture + Dusty Orange Martian Atmosphere Rim + IAU 2015 Rotation)
function createFallbackMarsTexture() {
  const c = document.createElement("canvas");
  c.width = 512;
  c.height = 256;
  const ctx = c.getContext("2d");
  const grad = ctx.createLinearGradient(0, 0, 0, 256);
  grad.addColorStop(0.0, "#e8e0d8");
  grad.addColorStop(0.09, "#b85d38");
  grad.addColorStop(0.45, "#c8683c");
  grad.addColorStop(0.55, "#9c4a2a");
  grad.addColorStop(0.91, "#b45935");
  grad.addColorStop(1.0, "#e6ded6");
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, 512, 256);
  ctx.fillStyle = "rgba(72, 32, 20, 0.42)";
  ctx.beginPath(); ctx.ellipse(295, 130, 55, 28, -0.2, 0, Math.PI * 2); ctx.fill();
  ctx.beginPath(); ctx.ellipse(140, 135, 65, 14, 0.05, 0, Math.PI * 2); ctx.fill();
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const marsGroup = new THREE.Group();
const marsFallbackTex = createFallbackMarsTexture();
const marsMat = new THREE.MeshStandardMaterial({
  map: marsFallbackTex,
  bumpMap: marsFallbackTex,
  bumpScale: 0.02,
  roughness: 0.88,
  metalness: 0.03,
});
texLoader.load(
  "./assets/textures/mars_color.jpg",
  (t) => {
    t.colorSpace = THREE.SRGBColorSpace;
    marsMat.map = t;
    marsMat.bumpMap = t;
    marsMat.needsUpdate = true;
    marsFallbackTex.dispose();
  },
  undefined,
  () => {}
);
const marsMesh = new THREE.Mesh(new THREE.SphereGeometry(1, 64, 48), marsMat);
marsGroup.add(marsMesh);

const marsAtmoGroup = new THREE.Group();
marsAtmoGroup.visible = state.showAtmosphere;
marsGroup.add(marsAtmoGroup);
const marsAtmoMat = new THREE.ShaderMaterial({
  uniforms: { uSunDir: { value: new THREE.Vector3(1, 0, 0) } },
  vertexShader: `
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec4 worldPos = modelMatrix * vec4(position, 1.0);
      vWorldPos = worldPos.xyz;
      vWorldNormal = normalize(mat3(modelMatrix) * normal);
      gl_Position = projectionMatrix * viewMatrix * worldPos;
    }
  `,
  fragmentShader: `
    uniform vec3 uSunDir;
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec3 N = normalize(vWorldNormal);
      vec3 V = normalize(cameraPosition - vWorldPos);
      float limb = clamp(-dot(N, V) / 0.42, 0.0, 1.0);
      float dayFactor = smoothstep(-0.22, 0.40, dot(N, normalize(uSunDir)));
      vec3 col = vec3(0.95, 0.56, 0.34);
      float alpha = pow(limb, 2.4) * 0.62 * dayFactor;
      gl_FragColor = vec4(col * alpha, alpha);
    }
  `,
  blending: THREE.AdditiveBlending,
  side: THREE.BackSide,
  transparent: true,
  depthWrite: false,
});
marsAtmoGroup.add(new THREE.Mesh(new THREE.SphereGeometry(1.065, 48, 36), marsAtmoMat));
marsGroup.visible = false;
scene.add(marsGroup);

// Procedural Mercury visual (cratered silicate grey-brown surface + subtle rim halo)
function createFallbackMercuryTexture() {
  const c = document.createElement("canvas");
  c.width = 512;
  c.height = 256;
  const ctx = c.getContext("2d");
  const grad = ctx.createLinearGradient(0, 0, 0, 256);
  grad.addColorStop(0.0, "#7c7771");
  grad.addColorStop(0.5, "#8f8980");
  grad.addColorStop(1.0, "#726d67");
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, 512, 256);
  let seed = 4201;
  const rnd = () => {
    seed = (seed * 16807) % 2147483647;
    return (seed - 1) / 2147483646;
  };
  for (let i = 0; i < 160; i++) {
    const x = rnd() * 512;
    const y = rnd() * 256;
    const r = 2 + rnd() * 14;
    const shade = rnd() > 0.45 ? "rgba(62,58,54,0.34)" : "rgba(182,175,165,0.25)";
    ctx.fillStyle = shade;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fill();
    if (r > 7) {
      ctx.strokeStyle = "rgba(210,204,195,0.22)";
      ctx.lineWidth = 1.0;
      ctx.stroke();
    }
  }
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const mercuryGroup = new THREE.Group();
const mercuryTex = createFallbackMercuryTexture();
const mercuryMat = new THREE.MeshStandardMaterial({
  map: mercuryTex,
  bumpMap: mercuryTex,
  bumpScale: 0.025,
  roughness: 0.94,
  metalness: 0.04,
});
texLoader.load(
  "./assets/textures/mercury_color.jpg",
  (t) => {
    t.colorSpace = THREE.SRGBColorSpace;
    mercuryMat.map = t;
    mercuryMat.bumpMap = t;
    mercuryMat.needsUpdate = true;
    mercuryTex.dispose();
  },
  undefined,
  () => {}
);
const mercuryMesh = new THREE.Mesh(
  new THREE.SphereGeometry(1, 56, 42),
  mercuryMat
);
mercuryGroup.add(mercuryMesh);
const mercuryRimMat = new THREE.ShaderMaterial({
  uniforms: { uSunDir: { value: new THREE.Vector3(1, 0, 0) } },
  vertexShader: `
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec4 worldPos = modelMatrix * vec4(position, 1.0);
      vWorldPos = worldPos.xyz;
      vWorldNormal = normalize(mat3(modelMatrix) * normal);
      gl_Position = projectionMatrix * viewMatrix * worldPos;
    }
  `,
  fragmentShader: `
    uniform vec3 uSunDir;
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec3 N = normalize(vWorldNormal);
      vec3 V = normalize(cameraPosition - vWorldPos);
      float limb = clamp(-dot(N, V) / 0.35, 0.0, 1.0);
      float dayFactor = smoothstep(-0.2, 0.45, dot(N, normalize(uSunDir)));
      vec3 col = vec3(0.76, 0.72, 0.66);
      float alpha = pow(limb, 3.0) * 0.28 * dayFactor;
      gl_FragColor = vec4(col * alpha, alpha);
    }
  `,
  blending: THREE.AdditiveBlending,
  side: THREE.BackSide,
  transparent: true,
  depthWrite: false,
});
mercuryGroup.add(new THREE.Mesh(new THREE.SphereGeometry(1.035, 36, 28), mercuryRimMat));
mercuryGroup.visible = false;
scene.add(mercuryGroup);

// Procedural Venus visual (creamy golden-amber sulfuric cloud bands + dense Fresnel atmosphere)
function createFallbackVenusTexture() {
  const c = document.createElement("canvas");
  c.width = 512;
  c.height = 256;
  const ctx = c.getContext("2d");
  const grad = ctx.createLinearGradient(0, 0, 0, 256);
  grad.addColorStop(0.0, "#b8965c");
  grad.addColorStop(0.18, "#dfc282");
  grad.addColorStop(0.35, "#f0d8a2");
  grad.addColorStop(0.50, "#e5c37d");
  grad.addColorStop(0.68, "#d4ab62");
  grad.addColorStop(0.84, "#e8cd8e");
  grad.addColorStop(1.0, "#b59256");
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, 512, 256);
  // Subtle chevron-like super-rotating cloud streaks
  let seed = 8904;
  const rnd = () => {
    seed = (seed * 16807) % 2147483647;
    return (seed - 1) / 2147483646;
  };
  for (let i = 0; i < 48; i++) {
    const y = rnd() * 256;
    const h = 4 + rnd() * 14;
    ctx.fillStyle = rnd() > 0.5 ? "rgba(255,244,205,0.16)" : "rgba(165,120,52,0.15)";
    ctx.beginPath();
    ctx.ellipse(rnd() * 512, y, 80 + rnd() * 140, h, (rnd() - 0.5) * 0.08, 0, Math.PI * 2);
    ctx.fill();
  }
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const venusGroup = new THREE.Group();
const venusTex = createFallbackVenusTexture();
const venusMat = new THREE.MeshStandardMaterial({
  map: venusTex,
  roughness: 0.72,
  metalness: 0.02,
});
texLoader.load(
  "./assets/textures/venus_color.jpg",
  (t) => {
    t.colorSpace = THREE.SRGBColorSpace;
    venusMat.map = t;
    venusMat.needsUpdate = true;
    venusTex.dispose();
  },
  undefined,
  () => {}
);
const venusMesh = new THREE.Mesh(
  new THREE.SphereGeometry(1, 64, 48),
  venusMat
);
venusGroup.add(venusMesh);
const venusAtmoGroup = new THREE.Group();
venusAtmoGroup.visible = state.showAtmosphere;
venusGroup.add(venusAtmoGroup);
const venusAtmoMat = new THREE.ShaderMaterial({
  uniforms: { uSunDir: { value: new THREE.Vector3(1, 0, 0) } },
  vertexShader: `
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec4 worldPos = modelMatrix * vec4(position, 1.0);
      vWorldPos = worldPos.xyz;
      vWorldNormal = normalize(mat3(modelMatrix) * normal);
      gl_Position = projectionMatrix * viewMatrix * worldPos;
    }
  `,
  fragmentShader: `
    uniform vec3 uSunDir;
    varying vec3 vWorldNormal;
    varying vec3 vWorldPos;
    void main() {
      vec3 N = normalize(vWorldNormal);
      vec3 V = normalize(cameraPosition - vWorldPos);
      float limb = clamp(-dot(N, V) / 0.45, 0.0, 1.0);
      float dayFactor = smoothstep(-0.26, 0.42, dot(N, normalize(uSunDir)));
      vec3 col = vec3(0.98, 0.84, 0.48);
      float alpha = pow(limb, 2.0) * 0.72 * dayFactor;
      gl_FragColor = vec4(col * alpha, alpha);
    }
  `,
  blending: THREE.AdditiveBlending,
  side: THREE.BackSide,
  transparent: true,
  depthWrite: false,
});
venusAtmoGroup.add(new THREE.Mesh(new THREE.SphereGeometry(1.085, 48, 36), venusAtmoMat));
venusGroup.visible = false;
scene.add(venusGroup);

// Heliocentric Central Sun Visual (animated solar photosphere + golden corona in HELIO frame)
const sunBodyGroup = new THREE.Group();
const sunCoreMat = new THREE.ShaderMaterial({
  uniforms: {
    uTime: { value: 0 },
  },
  vertexShader: `
    varying vec3 vNormal;
    varying vec3 vPos;
    varying vec3 vViewDir;
    void main() {
      vPos = position;
      vec4 worldPos = modelMatrix * vec4(position, 1.0);
      vNormal = normalize(mat3(modelMatrix) * normal);
      vViewDir = normalize(cameraPosition - worldPos.xyz);
      gl_Position = projectionMatrix * viewMatrix * worldPos;
    }
  `,
  fragmentShader: `
    uniform float uTime;
    varying vec3 vNormal;
    varying vec3 vPos;
    varying vec3 vViewDir;
    float sHash(vec3 p) {
      p = fract(p * 0.3183099 + 0.1);
      p *= 17.0;
      return fract(p.x * p.y * p.z * (p.x + p.y + p.z));
    }
    float sNoise(vec3 x) {
      vec3 i = floor(x);
      vec3 f = fract(x);
      f = f * f * (3.0 - 2.0 * f);
      return mix(
        mix(mix(sHash(i + vec3(0,0,0)), sHash(i + vec3(1,0,0)), f.x),
            mix(sHash(i + vec3(0,1,0)), sHash(i + vec3(1,1,0)), f.x), f.y),
        mix(mix(sHash(i + vec3(0,0,1)), sHash(i + vec3(1,0,1)), f.x),
            mix(sHash(i + vec3(0,1,1)), sHash(i + vec3(1,1,1)), f.x), f.y),
        f.z
      );
    }
    void main() {
      vec3 p = normalize(vPos) * 5.2;
      float n1 = sNoise(p + vec3(uTime * 0.14, -uTime * 0.09, uTime * 0.11));
      float n2 = sNoise(p * 2.3 - vec3(uTime * 0.22, uTime * 0.16, -uTime * 0.18));
      float gran = n1 * 0.65 + n2 * 0.35;
      float ndv = clamp(dot(normalize(vNormal), normalize(vViewDir)), 0.0, 1.0);
      float limb = pow(ndv, 0.42);
      vec3 colHot = vec3(1.0, 0.99, 0.93);
      vec3 colMid = vec3(1.0, 0.84, 0.44);
      vec3 colEdge = vec3(1.0, 0.46, 0.12);
      vec3 col = mix(colEdge, mix(colMid, colHot, smoothstep(0.35, 0.92, limb)), smoothstep(0.0, 0.72, limb));
      col *= (0.90 + 0.20 * gran);
      gl_FragColor = vec4(col, 1.0);
    }
  `,
  toneMapped: false,
});
const sunCoreMesh = new THREE.Mesh(new THREE.SphereGeometry(0.88, 40, 32), sunCoreMat);
const sunCoronaSprite = new THREE.Sprite(
  new THREE.SpriteMaterial({
    map: createSunGlowTexture(),
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    transparent: true,
    toneMapped: false,
  })
);
sunCoronaSprite.scale.setScalar(7.4);
sunBodyGroup.add(sunCoreMesh, sunCoronaSprite);
sunBodyGroup.visible = false;
scene.add(sunBodyGroup);

// Outer Solar System Giant Planets (rich procedural textures, radial Saturn rings & Fresnel halos)
function createBandedPlanetTex(stops, options = {}) {
  const c = document.createElement("canvas");
  c.width = 512;
  c.height = 256;
  const ctx = c.getContext("2d");
  const g = ctx.createLinearGradient(0, 0, 0, c.height);
  for (const [pos, col] of stops) g.addColorStop(pos, col);
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, c.width, c.height);
  // Subtle turbulent zonal cloud wisps
  for (let i = 0; i < 24; i++) {
    const y = ((i + 0.5) / 24) * c.height;
    ctx.fillStyle = i % 2 === 0 ? "rgba(255, 255, 255, 0.045)" : "rgba(20, 14, 10, 0.045)";
    ctx.fillRect(0, y, c.width, 3 + (i % 3) * 2);
  }
  if (options.greatRedSpot) {
    ctx.save();
    ctx.translate(c.width * 0.62, c.height * 0.62);
    const rg = ctx.createRadialGradient(0, 0, 2, 0, 0, 22);
    rg.addColorStop(0, "rgba(218, 92, 54, 0.92)");
    rg.addColorStop(0.55, "rgba(196, 84, 48, 0.72)");
    rg.addColorStop(1, "rgba(220, 175, 130, 0.0)");
    ctx.scale(1.65, 0.9);
    ctx.fillStyle = rg;
    ctx.beginPath();
    ctx.arc(0, 0, 22, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

function createSaturnRingTexture() {
  const c = document.createElement("canvas");
  c.width = 512;
  c.height = 16;
  const ctx = c.getContext("2d");
  const g = ctx.createLinearGradient(0, 0, c.width, 0);
  g.addColorStop(0.0, "rgba(180, 160, 128, 0.0)");
  g.addColorStop(0.08, "rgba(175, 158, 130, 0.24)"); // C Ring
  g.addColorStop(0.22, "rgba(225, 206, 168, 0.78)"); // Inner B Ring
  g.addColorStop(0.50, "rgba(242, 226, 188, 0.92)"); // Bright B Ring
  g.addColorStop(0.56, "rgba(110, 96, 76, 0.10)");   // Cassini Division
  g.addColorStop(0.62, "rgba(110, 96, 76, 0.12)");
  g.addColorStop(0.65, "rgba(216, 198, 162, 0.72)"); // A Ring
  g.addColorStop(0.84, "rgba(190, 174, 142, 0.30)"); // Encke Gap hint
  g.addColorStop(0.88, "rgba(206, 188, 152, 0.62)");
  g.addColorStop(0.96, "rgba(190, 172, 138, 0.22)");
  g.addColorStop(1.0, "rgba(180, 160, 128, 0.0)");
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, c.width, c.height);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

function createRadialRingGeometry(innerR, outerR, segments) {
  const geom = new THREE.RingGeometry(innerR, outerR, segments, 1);
  const pos = geom.attributes.position;
  const uv = geom.attributes.uv;
  for (let i = 0; i < pos.count; i++) {
    const r = Math.hypot(pos.getX(i), pos.getY(i));
    uv.setXY(i, (r - innerR) / (outerR - innerR), 0.5);
  }
  return geom;
}

const giantAtmoMeshes = [];
function addPlanetRimHalo(group, colorHex, opacity = 0.42) {
  const mat = new THREE.ShaderMaterial({
    uniforms: {
      uColor: { value: new THREE.Color(colorHex) },
      uOpacity: { value: opacity },
    },
    vertexShader: `
      varying vec3 vN;
      varying vec3 vV;
      void main() {
        vec4 wp = modelMatrix * vec4(position, 1.0);
        vN = normalize(mat3(modelMatrix) * normal);
        vV = normalize(cameraPosition - wp.xyz);
        gl_Position = projectionMatrix * viewMatrix * wp;
      }
    `,
    fragmentShader: `
      uniform vec3 uColor;
      uniform float uOpacity;
      varying vec3 vN;
      varying vec3 vV;
      void main() {
        float f = pow(1.0 - max(dot(normalize(vN), normalize(vV)), 0.0), 3.2);
        gl_FragColor = vec4(uColor * f * uOpacity, f * uOpacity);
      }
    `,
    blending: THREE.AdditiveBlending,
    transparent: true,
    depthWrite: false,
  });
  const mesh = new THREE.Mesh(new THREE.SphereGeometry(1.045, 32, 24), mat);
  mesh.visible = state.showAtmosphere;
  group.add(mesh);
  giantAtmoMeshes.push(mesh);
}

const jupiterGroup = new THREE.Group();
jupiterGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 40, 28),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([
      [0.0, "#7c6552"], [0.16, "#d4b48c"], [0.28, "#a96d46"], [0.42, "#ebd8bd"],
      [0.54, "#c27849"], [0.68, "#dfc5a4"], [0.84, "#9c7054"], [1.0, "#6c584a"],
    ], { greatRedSpot: true }),
    roughness: 0.76, metalness: 0.02,
  })
));
addPlanetRimHalo(jupiterGroup, 0xf3cba0, 0.36);
jupiterGroup.visible = false;
scene.add(jupiterGroup);

const saturnGroup = new THREE.Group();
saturnGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 40, 28),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([
      [0.0, "#a89872"], [0.22, "#e8d9ac"], [0.48, "#d4be8a"], [0.72, "#eedeb4"], [1.0, "#9b8d69"],
    ]),
    roughness: 0.78, metalness: 0.02,
  })
));
addPlanetRimHalo(saturnGroup, 0xf2dfa8, 0.32);
const saturnRing = new THREE.Mesh(
  createRadialRingGeometry(1.28, 2.38, 80),
  new THREE.MeshBasicMaterial({
    map: createSaturnRingTexture(),
    side: THREE.DoubleSide,
    transparent: true,
    opacity: 0.88,
    depthWrite: false,
  })
);
saturnRing.rotation.x = Math.PI / 2 - 0.466; // 26.7 deg axial tilt
saturnGroup.add(saturnRing);
saturnGroup.visible = false;
scene.add(saturnGroup);

const uranusGroup = new THREE.Group();
uranusGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 32, 24),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([[0.0, "#6dc5d1"], [0.5, "#a3e8f0"], [1.0, "#5eb6c4"]]),
    roughness: 0.70, metalness: 0.04,
  })
));
addPlanetRimHalo(uranusGroup, 0x8be9f5, 0.48);
const uranusRing = new THREE.Mesh(
  new THREE.RingGeometry(1.45, 1.72, 48),
  new THREE.MeshBasicMaterial({ color: 0x99e2ec, side: THREE.DoubleSide, transparent: true, opacity: 0.32, depthWrite: false })
);
uranusRing.rotation.y = Math.PI / 2;
uranusGroup.add(uranusRing);
uranusGroup.visible = false;
scene.add(uranusGroup);

const neptuneGroup = new THREE.Group();
neptuneGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 32, 24),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([[0.0, "#2347a8"], [0.45, "#4276f0"], [0.75, "#2b55c7"], [1.0, "#1c388c"]]),
    roughness: 0.70, metalness: 0.04,
  })
));
addPlanetRimHalo(neptuneGroup, 0x60a5fa, 0.54);
neptuneGroup.visible = false;
scene.add(neptuneGroup);

// Shared additive radial glow textures & materials for maneuver beacons & spacecraft reticle
function createBeaconGlowTexture(innerRgba, midRgba) {
  const c = document.createElement("canvas");
  c.width = 128;
  c.height = 128;
  const ctx = c.getContext("2d");
  const g = ctx.createRadialGradient(64, 64, 2, 64, 64, 64);
  g.addColorStop(0.0, innerRgba);
  g.addColorStop(0.28, midRgba);
  g.addColorStop(0.65, "rgba(0, 0, 0, 0)");
  g.addColorStop(1.0, "rgba(0, 0, 0, 0)");
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, 128, 128);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}
const burnGlowTex = createBeaconGlowTexture("rgba(255, 244, 214, 0.95)", "rgba(249, 115, 22, 0.58)");
const burnHaloMat = new THREE.SpriteMaterial({
  map: burnGlowTex,
  blending: THREE.AdditiveBlending,
  transparent: true,
  opacity: 0.92,
  depthWrite: false,
  toneMapped: false,
});
burnHaloMat.userData.shared = true;
const scHaloTex = createBeaconGlowTexture("rgba(224, 242, 254, 0.85)", "rgba(56, 189, 248, 0.42)");

// Subtle 3D Celestial Body Labels (auto-scaled & faded on close-up)
function createBodyLabelSprite(text, colorHex = "#cbd5e1") {
  const c = document.createElement("canvas");
  c.width = 256;
  c.height = 64;
  const ctx = c.getContext("2d");
  ctx.clearRect(0, 0, c.width, c.height);
  ctx.font = "700 22px 'JetBrains Mono', Consolas, monospace";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  ctx.shadowColor = "rgba(3, 6, 13, 0.95)";
  ctx.shadowBlur = 8;
  ctx.fillStyle = colorHex;
  ctx.fillText(text, c.width / 2, c.height / 2);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  const mat = new THREE.SpriteMaterial({
    map: tex,
    transparent: true,
    opacity: 0.72,
    depthTest: false,
    depthWrite: false,
  });
  const sprite = new THREE.Sprite(mat);
  sprite.renderOrder = 40;
  return sprite;
}

const bodyLabels = [
  { group: sunBodyGroup, sprite: createBodyLabelSprite("SUN", "#fde68a"), yMul: 1.55 },
  { group: mercuryGroup, sprite: createBodyLabelSprite("MERCURY", "#d6d3d1"), yMul: 1.65 },
  { group: venusGroup, sprite: createBodyLabelSprite("VENUS", "#fde047"), yMul: 1.55 },
  { group: earthGroup, sprite: createBodyLabelSprite("EARTH", "#bae6fd"), yMul: 1.45 },
  { group: moonGroup, sprite: createBodyLabelSprite("MOON", "#e2e8f0"), yMul: 1.65 },
  { group: marsGroup, sprite: createBodyLabelSprite("MARS", "#fdba74"), yMul: 1.55 },
  { group: jupiterGroup, sprite: createBodyLabelSprite("JUPITER", "#fed7aa"), yMul: 1.45 },
  { group: saturnGroup, sprite: createBodyLabelSprite("SATURN", "#fef08a"), yMul: 1.65 },
  { group: uranusGroup, sprite: createBodyLabelSprite("URANUS", "#a5f3fc"), yMul: 1.55 },
  { group: neptuneGroup, sprite: createBodyLabelSprite("NEPTUNE", "#93c5fd"), yMul: 1.55 },
];
for (const bl of bodyLabels) {
  scene.add(bl.sprite);
}

// Spacecraft 3D Assembly (Mission-specific high-detail PBR model + Attitude + Plume)
const scGroup = new THREE.Group();
const scModelSlot = new THREE.Group();
scGroup.add(scModelSlot);
let activePlume = null;
let activeParts = null;
let activeCraftLabel = null;
const _upVec = new THREE.Vector3(0, 1, 0);
const _dirVec = new THREE.Vector3();
const _sunDirThree = new THREE.Vector3(1, 0, 0);
const _rotMat4 = new THREE.Matrix4();
const _moonMat4 = new THREE.Matrix4();
const _marsMat4 = new THREE.Matrix4();
const _lastTrackedPos = new THREE.Vector3();
const _trackDelta = new THREE.Vector3();
let hasLastTrackedPos = false;

const scRing = new THREE.Mesh(
  new THREE.RingGeometry(0.95, 1.04, 48),
  new THREE.MeshBasicMaterial({ color: 0x38bdf8, side: THREE.DoubleSide, transparent: true, opacity: 0.55 })
);
const scHalo = new THREE.Sprite(
  new THREE.SpriteMaterial({
    map: scHaloTex,
    blending: THREE.AdditiveBlending,
    transparent: true,
    opacity: 0.75,
    depthWrite: false,
    toneMapped: false,
  })
);
scHalo.scale.setScalar(3.4);
scGroup.add(scRing, scHalo);
scene.add(scGroup);

// Live Luminous Motion Comet-Trail behind active spacecraft
const SC_TRAIL_LEN = 56;
const scTrailPositions = new Float32Array(SC_TRAIL_LEN * 3);
const scTrailColors = new Float32Array(SC_TRAIL_LEN * 3);
const scTrailGeom = new THREE.BufferGeometry();
scTrailGeom.setAttribute("position", new THREE.BufferAttribute(scTrailPositions, 3));
scTrailGeom.setAttribute("color", new THREE.BufferAttribute(scTrailColors, 3));
scTrailGeom.setDrawRange(0, 0);
const scTrailMat = new THREE.LineBasicMaterial({
  vertexColors: true,
  blending: THREE.AdditiveBlending,
  transparent: true,
  opacity: 0.85,
  depthWrite: false,
});
const scTrailLine = new THREE.Line(scTrailGeom, scTrailMat);
scTrailLine.frustumCulled = false;
scTrailLine.renderOrder = 20;
scene.add(scTrailLine);
const _trailPrevDir = new THREE.Vector3();
const _trailCurDir = new THREE.Vector3();
const _trailPrevPt = new THREE.Vector3();
const _trailPtsBuf = Array.from({ length: SC_TRAIL_LEN }, () => new THREE.Vector3());

const companionGroup = new THREE.Group();
scene.add(companionGroup);
let companionCrafts = [];

function disposeObjectTree(root) {
  while (root.children.length > 0) {
    const child = root.children.pop();
    child.traverse((node) => {
      if (node.geometry && !node.isSprite && !node.geometry.userData?.shared) node.geometry.dispose();
      if (node.material) {
        const mats = Array.isArray(node.material) ? node.material : [node.material];
        mats.forEach((mat) => {
          if (mat.userData?.shared) return;
          if (mat.userData?.ownMap && mat.map) mat.map.dispose();
          mat.dispose();
        });
      }
    });
  }
}

function getBranchDisplayName(mission, branch) {
  return branchDisplayName(mission, branch);
}

function getBranchShortTag(mission, branch) {
  return branchShortTag(mission, branch);
}

function createCraftTagSprite(text, colorHex = "#38bdf8") {
  const canvas = document.createElement("canvas");
  canvas.width = 224;
  canvas.height = 56;
  const ctx = canvas.getContext("2d");

  ctx.clearRect(0, 0, canvas.width, canvas.height);
  const padX = 10;
  const padY = 8;
  const w = canvas.width - padX * 2;
  const h = canvas.height - padY * 2;
  const r = h / 2;

  ctx.beginPath();
  ctx.moveTo(padX + r, padY);
  ctx.arcTo(padX + w, padY, padX + w, padY + h, r);
  ctx.arcTo(padX + w, padY + h, padX, padY + h, r);
  ctx.arcTo(padX, padY + h, padX, padY, r);
  ctx.arcTo(padX, padY, padX + w, padY, r);
  ctx.closePath();
  ctx.fillStyle = "rgba(5, 8, 17, 0.82)";
  ctx.fill();
  ctx.lineWidth = 2.5;
  ctx.strokeStyle = colorHex;
  ctx.stroke();

  ctx.font = "600 22px Consolas, 'Courier New', sans-serif";
  ctx.fillStyle = "#f8fafc";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  ctx.fillText(text, canvas.width / 2, canvas.height / 2 + 1);

  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  const mat = new THREE.SpriteMaterial({
    map: tex,
    transparent: true,
    depthTest: false,
    depthWrite: false,
  });
  mat.userData.ownMap = true;
  const sprite = new THREE.Sprite(mat);
  sprite.scale.set(2.1, 0.525, 1);
  sprite.renderOrder = 50;
  return sprite;
}

function rebuildSpacecraftForMission(mission, activeBranch) {
  disposeObjectTree(scModelSlot);
  if (activeCraftLabel) {
    scGroup.remove(activeCraftLabel);
    if (activeCraftLabel.material?.userData?.ownMap && activeCraftLabel.material.map) {
      activeCraftLabel.material.map.dispose();
    }
    activeCraftLabel.material?.dispose();
    activeCraftLabel = null;
  }
  activePlume = null;
  activeParts = null;
  if (!mission) return;

  const branchId = activeBranch?.branch_id || "primary";
  const { model, plume, parts } = createSpacecraftAssembly(mission, branchId);
  scModelSlot.add(model);
  activePlume = plume || null;
  activeParts = parts || null;

  if (Array.isArray(mission.branches) && mission.branches.length > 1) {
    const tag = getBranchShortTag(mission, activeBranch);
    activeCraftLabel = createCraftTagSprite(tag, activeBranch?.color || "#38bdf8");
    activeCraftLabel.position.set(0, 1.35, 0);
    scGroup.add(activeCraftLabel);
  }
}

function rebuildCompanionCrafts(mission, activeBranch) {
  disposeObjectTree(companionGroup);
  companionCrafts = [];
  if (!mission || !Array.isArray(mission.branches) || mission.branches.length <= 1) return;

  for (const b of mission.branches) {
    if (b.branch_id === activeBranch.branch_id) continue;
    const bTraj = b.is_primary ? mission.trajectory : b.trajectory;
    if (!bTraj || !bTraj.jd || bTraj.jd.length < 2) continue;

    const group = new THREE.Group();
    const modelSlot = new THREE.Group();
    group.add(modelSlot);

    const { model, plume, parts } = createSpacecraftAssembly(mission, b.branch_id);
    modelSlot.add(model);

    const colorHex = b.color || "#f472b6";
    const ring = new THREE.Mesh(
      new THREE.RingGeometry(0.95, 1.04, 36),
      new THREE.MeshBasicMaterial({ color: new THREE.Color(colorHex), side: THREE.DoubleSide, transparent: true, opacity: 0.65 })
    );
    group.add(ring);

    const labelSprite = createCraftTagSprite(getBranchShortTag(mission, b), colorHex);
    labelSprite.position.set(0, 1.35, 0);
    group.add(labelSprite);

    group.visible = false;
    companionGroup.add(group);

    companionCrafts.push({
      branch: b,
      branchId: b.branch_id,
      traj: bTraj,
      phases: b.is_primary ? mission.phases : (b.phases || mission.phases),
      jdStart: bTraj.jd[0],
      jdEnd: bTraj.jd[bTraj.jd.length - 1],
      group,
      modelSlot,
      ring,
      labelSprite,
      plume: plume || null,
      parts: parts || null,
      isSubsat: b.branch_id === "pfs1" || b.branch_id === "pfs2" || b.branch_id === "icube_q",
    });
  }
}

// Dynamic Groups for Orbit Segments, Moon Path, Burn Markers & L-Points
const orbitGroup = new THREE.Group();
const moonOrbitGroup = new THREE.Group();
const burnGroup = new THREE.Group();
const auxGroup = new THREE.Group();
scene.add(orbitGroup, moonOrbitGroup, burnGroup, auxGroup);

// Coordinate mapping: Astro (X, Y, Z) -> Three.js (X, Z, -Y) so +Z is Up
function astroToThree(v) {
  const s = getKmPerUnit();
  return new THREE.Vector3(v[0] / s, v[2] / s, -v[1] / s);
}

function astroToThreeInto(v, out) {
  const s = getKmPerUnit();
  return out.set(v[0] / s, v[2] / s, -v[1] / s);
}

function disposeMaterialWithTextures(mat) {
  if (!mat || mat.userData?.shared) return;
  for (const key of ["map", "emissiveMap", "alphaMap", "bumpMap", "normalMap", "roughnessMap", "metalnessMap"]) {
    if (mat[key] && !mat[key].userData?.shared && typeof mat[key].dispose === "function") {
      mat[key].dispose();
    }
  }
  if (typeof mat.dispose === "function") mat.dispose();
}

function clearGroup(group) {
  while (group.children.length > 0) {
    const child = group.children.pop();
    if (child.children && child.children.length > 0) {
      clearGroup(child);
    }
    if (child.geometry && !child.isSprite && !child.geometry.userData?.shared && typeof child.geometry.dispose === "function") {
      child.geometry.dispose();
    }
    if (child.material) {
      if (Array.isArray(child.material)) child.material.forEach(disposeMaterialWithTextures);
      else disposeMaterialWithTextures(child.material);
    }
  }
}

function updateBodyScales() {
  const innerMode = isInnerMission(state.missionData);
  const mercMode = isMercuryMission(state.missionData);
  const venMode = isVenusMission(state.missionData);
  const marsMode = isMarsMission(state.missionData);
  const solarHelioMode = isSolarHelioMission(state.missionData);
  const smallBodyMode = isSmallBodyMission(state.missionData);
  const outerMode = isOuterMission(state.missionData);
  const traj = state.missionData?.trajectory;
  const trueRE = R_EARTH_KM / KM_PER_UNIT; // 0.6378137
  const trueRM = R_MOON_KM / KM_PER_UNIT;  // 0.17374
  const trueRMerc = R_MERCURY_KM / KM_PER_UNIT; // 0.24397
  const trueRVen = R_VENUS_KM / KM_PER_UNIT;    // 0.60518
  const trueRMars = R_MARS_KM / KM_PER_UNIT;    // 0.339619

  mercuryGroup.visible = false;
  venusGroup.visible = false;
  jupiterGroup.visible = false;
  saturnGroup.visible = false;
  uranusGroup.visible = false;
  neptuneGroup.visible = false;

  if (state.frame === "HELIO") {
    sunBodyGroup.visible = true;
    sunSprite.visible = false;
    sunLight.intensity = 0;
    sunPointLight.intensity = 3.2;
    controls.maxDistance = outerMode ? 1400 : 600;
    earthGroup.visible = true;
    moonGroup.visible = false;
    if (outerMode) {
      marsGroup.visible = false;
      jupiterGroup.visible = true;
      saturnGroup.visible = true;
      uranusGroup.visible = true;
      neptuneGroup.visible = true;
      earthGroup.scale.setScalar(0.32);
      jupiterGroup.scale.setScalar(1.05);
      saturnGroup.scale.setScalar(0.92);
      uranusGroup.scale.setScalar(0.68);
      neptuneGroup.scale.setScalar(0.66);
    } else if (solarHelioMode || smallBodyMode) {
      const hasMars = !!(traj?.r_mars_helio);
      const hasJup = !!(traj?.r_jupiter_helio && (smallBodyMode || (state.missionData?.metrics?.max_sun_au || 0) > 2.0));
      marsGroup.visible = hasMars;
      jupiterGroup.visible = hasJup;
      earthGroup.scale.setScalar(0.52);
      if (hasMars) marsGroup.scale.setScalar(0.42);
      if (hasJup) jupiterGroup.scale.setScalar(0.95);
    } else if (innerMode) {
      const hasMars = !!(state.missionData?.helio_orbits?.mars);
      mercuryGroup.visible = true;
      venusGroup.visible = true;
      marsGroup.visible = hasMars;
      mercuryGroup.scale.setScalar(0.32);
      venusGroup.scale.setScalar(0.49);
      earthGroup.scale.setScalar(0.52);
      if (hasMars) marsGroup.scale.setScalar(0.40);
    } else {
      marsGroup.visible = !!(traj?.r_mars_helio || marsMode);
      earthGroup.scale.setScalar(0.55);
      marsGroup.scale.setScalar(0.45);
    }
    return;
  }

  sunBodyGroup.visible = false;
  sunSprite.visible = true;
  sunLight.intensity = 3.1;
  sunPointLight.intensity = 0;
  controls.maxDistance = 600;

  if (mercMode && state.frame === "MECI") {
    earthGroup.visible = false;
    moonGroup.visible = false;
    marsGroup.visible = false;
    mercuryGroup.visible = true;
    if (state.visualScale) {
      const dM = camera.position.distanceTo(mercuryGroup.position);
      const blend = Math.max(0, Math.min(1, (dM - 4.0) / 14.0));
      mercuryGroup.scale.setScalar(trueRMerc + (1.0 - trueRMerc) * blend);
    } else {
      mercuryGroup.scale.setScalar(trueRMerc);
    }
    return;
  }

  if (venMode && state.frame === "VCI") {
    earthGroup.visible = false;
    moonGroup.visible = false;
    marsGroup.visible = false;
    venusGroup.visible = true;
    if (state.visualScale) {
      const dV = camera.position.distanceTo(venusGroup.position);
      const blend = Math.max(0, Math.min(1, (dV - 4.0) / 14.0));
      venusGroup.scale.setScalar(trueRVen + (1.5 - trueRVen) * blend);
    } else {
      venusGroup.scale.setScalar(trueRVen);
    }
    return;
  }

  if (marsMode && state.frame === "MCI") {
    earthGroup.visible = false;
    moonGroup.visible = false;
    marsGroup.visible = true;
    if (state.visualScale) {
      const dMars = camera.position.distanceTo(marsGroup.position);
      const blendMars = Math.max(0, Math.min(1, (dMars - 4.0) / 14.0));
      marsGroup.scale.setScalar(trueRMars + (1.2 - trueRMars) * blendMars);
    } else {
      marsGroup.scale.setScalar(trueRMars);
    }
    return;
  }

  earthGroup.visible = true;
  moonGroup.visible = !marsMode && !innerMode;
  marsGroup.visible = false;

  if (state.visualScale && state.frame !== "LCI") {
    const dE = camera.position.distanceTo(earthGroup.position);
    const dM = camera.position.distanceTo(moonGroup.position);
    const blendE = Math.max(0, Math.min(1, (dE - 6.0) / 18.0));
    const blendM = Math.max(0, Math.min(1, (dM - 4.0) / 14.0));
    earthGroup.scale.setScalar(trueRE + (1.85 - trueRE) * blendE);
    moonGroup.scale.setScalar(trueRM + (0.9 - trueRM) * blendM);
  } else {
    earthGroup.scale.setScalar(trueRE);
    moonGroup.scale.setScalar(trueRM);
  }
}

// ==================== TRAJECTORY & SCENE BUILDER ====================
let phaseLineMap = new Map();
let burnMeshes = [];

function getActiveBranchData() {
  const m = state.missionData;
  if (!m) return null;
  if (state.activeBranchId !== "primary" && Array.isArray(m.branches)) {
    const b = m.branches.find((x) => x.branch_id === state.activeBranchId && !x.is_primary);
    if (b && b.trajectory) return b;
  }
  return {
    branch_id: "primary",
    phases: m.phases,
    maneuvers: m.maneuvers,
    trajectory: m.trajectory,
  };
}

const D_EM_MEAN_KM = 384400.0; // CR3BP pulsating-normalized Earth-Moon distance

function getPointPos(traj, idx, frame) {
  if (frame === "HELIO") return (traj.r_helio || traj.r_eme2000)[idx];
  if (frame === "MECI") return (traj.r_target || traj.r_meci || traj.r_eme2000)[idx];
  if (frame === "VCI") return (traj.r_target || traj.r_vci || traj.r_eme2000)[idx];
  if (frame === "MCI") return (traj.r_mci || traj.r_eme2000)[idx];
  if (frame === "LCI") return (traj.r_lci || traj.r_target || traj.r_eme2000)[idx];
  if (frame === "SYNODIC") {
    const p = traj.r_synodic[idx];
    const rm = traj.r_moon_eme2000[idx];
    const dEM = Math.hypot(rm[0], rm[1], rm[2]);
    if (dEM > 1e-3) {
      const scale = D_EM_MEAN_KM / dEM;
      return [p[0] * scale, p[1] * scale, p[2] * scale];
    }
    return p;
  }
  if (frame === "SE_SYNODIC") return (traj.r_se_synodic || traj.r_eme2000)[idx];
  return traj.r_eme2000[idx];
}

function getEarthMoonPos(traj, idx, frame) {
  if (frame === "HELIO") {
    const re = (traj.r_earth_helio || [[AU_KM, 0, 0]])[idx] || [AU_KM, 0, 0];
    const rme = traj.r_mercury_helio ? traj.r_mercury_helio[idx] : null;
    const rve = traj.r_venus_helio ? traj.r_venus_helio[idx] : null;
    const rma = traj.r_mars_helio ? traj.r_mars_helio[idx] : null;
    const rj = traj.r_jupiter_helio ? traj.r_jupiter_helio[idx] : null;
    const rs = traj.r_saturn_helio ? traj.r_saturn_helio[idx] : null;
    const ru = traj.r_uranus_helio ? traj.r_uranus_helio[idx] : null;
    const rn = traj.r_neptune_helio ? traj.r_neptune_helio[idx] : null;
    return { earth: re, moon: re, mercury: rme, venus: rve, mars: rma, jupiter: rj, saturn: rs, uranus: ru, neptune: rn };
  }
  if (frame === "MECI") {
    return { earth: [0, 0, 0], moon: [0, 0, 0], mercury: [0, 0, 0], venus: [0, 0, 0], mars: [0, 0, 0] };
  }
  if (frame === "VCI") {
    return { earth: [0, 0, 0], moon: [0, 0, 0], mercury: [0, 0, 0], venus: [0, 0, 0], mars: [0, 0, 0] };
  }
  if (frame === "MCI") {
    return { earth: [0, 0, 0], moon: [0, 0, 0], mars: [0, 0, 0] };
  }
  const rm = traj.r_moon_eme2000[idx];
  if (frame === "LCI") {
    return { earth: [-rm[0], -rm[1], -rm[2]], moon: [0, 0, 0], mars: [0, 0, 0] };
  }
  if (frame === "SYNODIC") {
    return { earth: [0, 0, 0], moon: [D_EM_MEAN_KM, 0, 0], mars: [0, 0, 0] };
  }
  if (frame === "SE_SYNODIC") {
    const rmse = (traj.r_moon_se_synodic || traj.r_moon_eme2000)[idx];
    return { earth: [0, 0, 0], moon: rmse, mars: [0, 0, 0] };
  }
  return { earth: [0, 0, 0], moon: rm, mars: [0, 0, 0] };
}

// Adaptive centripetal Catmull-Rom curve smoother (alpha = 0.5, guaranteed no overshoot/loops)
// Preserves every original HPOP/Horizons vertex verbatim and only subdivides curved segments.
function smoothCurvePoints(pts, triggerDeg = 3.0, targetDeg = 2.0, maxSubdiv = 16) {
  const n = pts.length;
  if (n < 3) return pts;
  const triggerRad = (triggerDeg * Math.PI) / 180;
  const targetRad = (targetDeg * Math.PI) / 180;
  const maxBreakRad = (135 * Math.PI) / 180; // Avoid looping across true reversal/aliasing spikes

  const d01 = new THREE.Vector3();
  const d12 = new THREE.Vector3();
  const ang = new Float32Array(n);
  for (let i = 1; i < n - 1; i++) {
    d01.subVectors(pts[i], pts[i - 1]);
    d12.subVectors(pts[i + 1], pts[i]);
    const l1 = d01.length();
    const l2 = d12.length();
    if (l1 < 1e-6 || l2 < 1e-6) continue;
    const c = Math.max(-1, Math.min(1, d01.dot(d12) / (l1 * l2)));
    ang[i] = Math.acos(c);
  }

  const evalCR = (p0, p1, p2, p3, u) => {
    const a = 0.5;
    const dt0 = Math.max(1e-5, Math.pow(p0.distanceTo(p1), a));
    const dt1 = Math.max(1e-5, Math.pow(p1.distanceTo(p2), a));
    const dt2 = Math.max(1e-5, Math.pow(p2.distanceTo(p3), a));
    const t1 = dt0;
    const t2 = t1 + dt1;
    const t3 = t2 + dt2;
    const t = t1 + u * dt1;
    const lerpP = (pa, pb, ta, tb) => {
      const f = (t - ta) / (tb - ta);
      return new THREE.Vector3(
        pa.x + (pb.x - pa.x) * f,
        pa.y + (pb.y - pa.y) * f,
        pa.z + (pb.z - pa.z) * f
      );
    };
    const A1 = lerpP(p0, p1, 0, t1);
    const A2 = lerpP(p1, p2, t1, t2);
    const A3 = lerpP(p2, p3, t2, t3);
    const B1 = lerpP(A1, A2, 0, t2);
    const B2 = lerpP(A2, A3, t1, t3);
    return lerpP(B1, B2, t1, t2);
  };

  const out = [pts[0]];
  for (let i = 0; i < n - 1; i++) {
    const aL = ang[i];
    const aR = ang[i + 1];
    const maxA = Math.max(aL, aR);
    if (maxA > triggerRad && maxA < maxBreakRad) {
      const steps = Math.max(2, Math.min(maxSubdiv, Math.ceil(maxA / targetRad)));
      const p1 = pts[i];
      const p2 = pts[i + 1];
      const p0 = i > 0 && aL < maxBreakRad ? pts[i - 1] : p1.clone().add(p1).sub(p2);
      const p3 = i + 2 < n && aR < maxBreakRad ? pts[i + 2] : p2.clone().add(p2).sub(p1);
      for (let s = 1; s < steps; s++) {
        out.push(evalCR(p0, p1, p2, p3, s / steps));
      }
    }
    out.push(pts[i + 1]);
  }
  return out;
}

function rebuildOrbitScene() {
  const m = state.missionData;
  if (!m) return;

  clearGroup(orbitGroup);
  clearGroup(moonOrbitGroup);
  clearGroup(burnGroup);
  clearGroup(auxGroup);
  phaseLineMap.clear();
  burnMeshes = [];
  const activeBranch = getActiveBranchData();
  updateFrameSummary();
  rebuildSpacecraftForMission(m, activeBranch);
  rebuildCompanionCrafts(m, activeBranch);
  const traj = activeBranch.trajectory;
  const n = traj.jd.length;

  // Build segmented phase polylines
  const segPoints = new Map();
  for (let i = 0; i < n; i++) {
    const pIdx = traj.phase_idx[i];
    if (!segPoints.has(pIdx)) segPoints.set(pIdx, []);
    segPoints.get(pIdx).push(astroToThree(getPointPos(traj, i, state.frame)));
    // Stitch boundary point to next segment for visual continuity
    if (i + 1 < n && traj.phase_idx[i + 1] !== pIdx) {
      segPoints.get(pIdx).push(astroToThree(getPointPos(traj, i + 1, state.frame)));
    }
  }

  activeBranch.phases.forEach((ph, idx) => {
    const rawPts = segPoints.get(idx);
    if (!rawPts || rawPts.length < 2) return;
    const pts = smoothCurvePoints(rawPts, 3.0, 2.0, 16);
    const geom = new THREE.BufferGeometry().setFromPoints(pts);
    const mat = new THREE.LineBasicMaterial({
      color: new THREE.Color(ph.color),
      transparent: true,
      opacity: 0.94,
    });
    const line = new THREE.Line(geom, mat);
    line.visible = !state.hiddenPhases.has(idx);
    orbitGroup.add(line);
    phaseLineMap.set(idx, line);
  });

  // Render inactive companion branches as translucent context trajectories
  if (Array.isArray(m.branches) && m.branches.length > 1) {
    m.branches.forEach((b) => {
      if (b.branch_id === activeBranch.branch_id) return;
      const bTraj = b.is_primary ? m.trajectory : b.trajectory;
      if (!bTraj || !bTraj.jd || bTraj.jd.length < 2) return;
      const bPts = [];
      for (let i = 0; i < bTraj.jd.length; i++) {
        bPts.push(astroToThree(getPointPos(bTraj, i, state.frame)));
      }
      const bSmooth = smoothCurvePoints(bPts, 3.5, 2.2, 12);
      const bGeom = new THREE.BufferGeometry().setFromPoints(bSmooth);
      const bMat = new THREE.LineBasicMaterial({
        color: new THREE.Color(b.color || "#94a3b8"),
        transparent: true,
        opacity: 0.58,
      });
      auxGroup.add(new THREE.Line(bGeom, bMat));
    });
  }

  // In EME2000 (lunar), draw Moon's real DE440 orbital path during mission
  if (
    state.frame === "EME2000" &&
    !isMarsMission(m) &&
    !isOuterMission(m) &&
    !isInnerMission(m) &&
    !isSolarHelioMission(m) &&
    !isSmallBodyMission(m)
  ) {
    const moonPts = traj.r_moon_eme2000.map((v) => astroToThree(v));
    const mGeom = new THREE.BufferGeometry().setFromPoints(moonPts);
    const mMat = new THREE.LineDashedMaterial({
      color: 0x64748b,
      dashSize: 0.9,
      gapSize: 0.6,
      transparent: true,
      opacity: 0.55,
    });
    const mLine = new THREE.Line(mGeom, mMat);
    mLine.computeLineDistances();
    moonOrbitGroup.add(mLine);
  }

  // In HELIO, draw real DE440s heliocentric planet orbit rings
  if (state.frame === "HELIO") {
    const ringSpecs = isOuterMission(m)
      ? [
          { arr: m.helio_orbits?.earth, color: 0x38bdf8, opacity: 0.35, dash: 0.4, gap: 0.3 },
          { arr: m.helio_orbits?.jupiter, color: 0xf59e0b, opacity: 0.45, dash: 1.0, gap: 0.6 },
          { arr: m.helio_orbits?.saturn, color: 0xeab308, opacity: 0.45, dash: 1.2, gap: 0.7 },
          { arr: m.helio_orbits?.uranus, color: 0x22d3ee, opacity: 0.42, dash: 1.6, gap: 0.9 },
          { arr: m.helio_orbits?.neptune, color: 0x3b82f6, opacity: 0.45, dash: 2.0, gap: 1.0 },
        ]
      : isSolarHelioMission(m) || isSmallBodyMission(m)
      ? [
          { arr: m.helio_orbits?.earth || traj.r_earth_helio, color: 0x38bdf8, opacity: 0.46, dash: 0.8, gap: 0.5 },
          ...(m.helio_orbits?.mars ? [{ arr: m.helio_orbits.mars, color: 0xf97316, opacity: 0.42, dash: 0.9, gap: 0.5 }] : []),
          ...(m.helio_orbits?.jupiter ? [{ arr: m.helio_orbits.jupiter, color: 0xf59e0b, opacity: 0.42, dash: 1.2, gap: 0.7 }] : []),
        ]
      : isInnerMission(m)
      ? [
          { arr: m.helio_orbits?.mercury || traj.r_mercury_helio, color: 0xa8a29e, opacity: 0.48, dash: 0.5, gap: 0.35 },
          { arr: m.helio_orbits?.venus || traj.r_venus_helio, color: 0xfacc15, opacity: 0.52, dash: 0.65, gap: 0.4 },
          { arr: m.helio_orbits?.earth || traj.r_earth_helio, color: 0x38bdf8, opacity: 0.46, dash: 0.8, gap: 0.5 },
          ...(m.helio_orbits?.mars ? [{ arr: m.helio_orbits.mars, color: 0xf97316, opacity: 0.38, dash: 0.9, gap: 0.5 }] : []),
        ]
      : [
          { arr: m.helio_orbits?.earth || traj.r_earth_helio, color: 0x38bdf8, opacity: 0.45, dash: 0.8, gap: 0.5 },
          { arr: m.helio_orbits?.mars || traj.r_mars_helio, color: 0xf97316, opacity: 0.52, dash: 0.9, gap: 0.5 },
        ];
    for (const sp of ringSpecs) {
      const pts = (sp.arr || []).map((v) => astroToThree(v));
      if (pts.length >= 2) {
        const line = new THREE.Line(
          new THREE.BufferGeometry().setFromPoints(pts),
          new THREE.LineDashedMaterial({ color: sp.color, dashSize: sp.dash, gapSize: sp.gap, transparent: true, opacity: sp.opacity })
        );
        line.computeLineDistances();
        moonOrbitGroup.add(line);
      }
    }
  }

  // In SYNODIC, mark Earth-Moon L1 & L2 positions + dashed axis line
  if (state.frame === "SYNODIC") {
    const axisPts = [astroToThree([0, 0, 0]), astroToThree([D_EM_MEAN_KM * 1.24, 0, 0])];
    const axisLine = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints(axisPts),
      new THREE.LineDashedMaterial({ color: 0x334155, dashSize: 0.9, gapSize: 0.7, transparent: true, opacity: 0.55 })
    );
    axisLine.computeLineDistances();
    auxGroup.add(axisLine);

    const lPoints = [
      { pos: [D_EM_MEAN_KM * 0.849, 0, 0], color: 0x38bdf8, label: "EM-L1", textCol: "#7dd3fc" },
      { pos: [D_EM_MEAN_KM * 1.168, 0, 0], color: 0x34d399, label: "EM-L2", textCol: "#6ee7b7" },
    ];
    for (const lp of lPoints) {
      const p = astroToThree(lp.pos);
      const mesh = new THREE.Mesh(
        new THREE.OctahedronGeometry(0.28, 0),
        new THREE.MeshBasicMaterial({ color: lp.color, wireframe: true })
      );
      mesh.position.copy(p);
      auxGroup.add(mesh);

      const lbl = createBodyLabelSprite(lp.label, lp.textCol);
      lbl.material.userData.ownMap = true;
      lbl.scale.set(2.8, 0.7, 1);
      lbl.position.set(p.x, p.y + 1.05, p.z);
      auxGroup.add(lbl);
    }
  }

  // In SE_SYNODIC, mark Sun-Earth L1 (-1.5M km) & L2 (+1.5M km) + dashed axis line
  if (state.frame === "SE_SYNODIC") {
    const seAxisPts = [astroToThree([-2200000, 0, 0]), astroToThree([2200000, 0, 0])];
    const seAxisLine = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints(seAxisPts),
      new THREE.LineDashedMaterial({ color: 0x334155, dashSize: 6.0, gapSize: 4.5, transparent: true, opacity: 0.55 })
    );
    seAxisLine.computeLineDistances();
    auxGroup.add(seAxisLine);

    const sePoints = [
      { pos: [-1500000, 0, 0], color: 0x22d3ee, label: "SE-L1", textCol: "#67e8f9" },
      { pos: [1500000, 0, 0], color: 0x34d399, label: "SE-L2", textCol: "#6ee7b7" },
    ];
    for (const lp of sePoints) {
      const p = astroToThree(lp.pos);
      const mesh = new THREE.Mesh(
        new THREE.OctahedronGeometry(1.4, 0),
        new THREE.MeshBasicMaterial({ color: lp.color, wireframe: true })
      );
      mesh.position.copy(p);
      auxGroup.add(mesh);

      const lbl = createBodyLabelSprite(lp.label, lp.textCol);
      lbl.material.userData.ownMap = true;
      lbl.scale.set(16.0, 4.0, 1);
      lbl.position.set(p.x, p.y + 6.2, p.z);
      auxGroup.add(lbl);
    }
  }

  // Luminous Maneuver Burn Beacons (hot core + shared additive glowing halo)
  (activeBranch.maneuvers || []).forEach((b) => {
    let bestIdx = 0;
    let bestDiff = Infinity;
    for (let i = 0; i < n; i++) {
      const diff = Math.abs(traj.jd[i] - b.jd);
      if (diff < bestDiff) {
        bestDiff = diff;
        bestIdx = i;
      }
    }
    const pos = astroToThree(getPointPos(traj, bestIdx, state.frame));
    const marker = new THREE.Mesh(
      new THREE.SphereGeometry(0.72, 16, 16),
      new THREE.MeshBasicMaterial({ color: 0xffedd5, toneMapped: false })
    );
    const halo = new THREE.Sprite(burnHaloMat);
    halo.scale.setScalar(4.4);
    marker.add(halo);
    marker.position.copy(pos);
    marker.userData = { burn: b, sampleIdx: bestIdx };
    marker.visible = state.showBurns;
    burnGroup.add(marker);
    burnMeshes.push(marker);
  });

  updateBodyScales();
  updateAtProgress();
}

function updateViewDependentScales() {
  const fovRad = THREE.MathUtils.degToRad(camera.fov);
  const viewH = Math.max(300, canvas.clientHeight || window.innerHeight);
  const pxToWorld = (2 * Math.tan(fovRad / 2)) / viewH;

  // Spacecraft auto-scale: lock to fixed close-up floor when tracking so zooming in enlarges the model
  const camDist = camera.position.distanceTo(scGroup.position);
  const minScScale = state.trackSpacecraft ? 0.08 : 0.035;
  const scScale = Math.max(minScScale, Math.min(1.4, camDist * 0.022));
  scGroup.scale.setScalar(scScale);
  scRing.lookAt(camera.position);
  const scBeaconAlpha = Math.max(0, Math.min(0.62, (camDist - 0.7) / 2.2));
  scRing.material.opacity = scBeaconAlpha;
  scHalo.material.opacity = scBeaconAlpha * 1.15;

  // Auto-scale subtle 3D celestial body labels & fade smoothly when zoomed close
  for (const bl of bodyLabels) {
    if (!bl.group.visible) {
      bl.sprite.visible = false;
      continue;
    }
    const d = camera.position.distanceTo(bl.group.position);
    const bodyR = bl.group.scale.x || 1;
    const labelFade = Math.max(0, Math.min(0.76, (d - bodyR * 3.8) / (bodyR * 5.0 + 1.5)));
    bl.sprite.visible = labelFade > 0.04;
    if (!bl.sprite.visible) continue;
    bl.sprite.material.opacity = labelFade;
    const hWorld = Math.max(0.18, d * pxToWorld * 22);
    bl.sprite.scale.set(hWorld * 4.0, hWorld, 1);
    bl.sprite.position.copy(bl.group.position);
    bl.sprite.position.y += bodyR * bl.yMul + hWorld * 0.45;
  }

  // Adaptive near clip plane so close-up inspection never clips spacecraft geometry
  const targetNear = camDist < 1.0 ? 0.002 : 0.01;
  if (Math.abs(camera.near - targetNear) > 0.0005) {
    camera.near = targetNear;
    camera.updateProjectionMatrix();
  }

  for (const c of companionCrafts) {
    if (!c.group.visible) continue;
    const cDist = camera.position.distanceTo(c.group.position);
    const mult = c.isSubsat ? 0.72 : 1.0;
    const minCScale = (state.trackSpacecraft ? 0.08 : 0.028) * mult;
    const cScale = Math.max(minCScale, Math.min(1.25, cDist * 0.022 * mult));
    c.group.scale.setScalar(cScale);
    c.ring.lookAt(camera.position);
    c.ring.material.opacity = Math.max(0, Math.min(0.65, (cDist - 0.5) / 2.0));
  }

  // Burn markers: constant ~4.5px screen-space radius so they stay crisp & never swallow the Moon
  for (const bm of burnMeshes) {
    const bd = camera.position.distanceTo(bm.position);
    const rWorld = Math.max(0.0022, Math.min(0.28, bd * pxToWorld * 4.5));
    bm.scale.setScalar(rWorld);
  }
}

const branchTimeCache = new WeakMap();

function getBranchTimeInfo(traj) {
  if (!traj || !traj.jd || traj.jd.length === 0) {
    return { cumJd: [0], totalDays: 1 };
  }
  let cached = branchTimeCache.get(traj);
  if (cached) return cached;
  const n = traj.jd.length;
  const cumJd = new Float64Array(n);
  cumJd[0] = traj.jd[0];
  for (let i = 1; i < n; i++) {
    cumJd[i] = Math.max(cumJd[i - 1], traj.jd[i]);
  }
  const totalDays = Math.max(1e-9, cumJd[n - 1] - cumJd[0]);
  cached = { cumJd, totalDays };
  branchTimeCache.set(traj, cached);
  return cached;
}

function jdToSample(traj, targetJd) {
  const n = traj.jd.length;
  if (n <= 1) return { i0: 0, i1: 0, t: 0 };
  const { cumJd } = getBranchTimeInfo(traj);
  if (targetJd <= cumJd[0]) return { i0: 0, i1: 1, t: 0 };
  if (targetJd >= cumJd[n - 1]) return { i0: n - 1, i1: n - 1, t: 0 };
  let lo = 0;
  let hi = n - 1;
  while (lo + 1 < hi) {
    const mid = (lo + hi) >> 1;
    if (cumJd[mid] <= targetJd) lo = mid;
    else hi = mid;
  }
  const span = cumJd[hi] - cumJd[lo];
  const t = span > 1e-12 ? (targetJd - cumJd[lo]) / span : 0;
  return { i0: lo, i1: hi, t: Math.max(0, Math.min(1, t)) };
}

function progressToSample(traj, progress) {
  const n = traj.jd.length;
  if (n <= 1) return { i0: 0, i1: 0, t: 0 };
  const { cumJd, totalDays } = getBranchTimeInfo(traj);
  const p = Math.max(0, Math.min(1, progress));
  return jdToSample(traj, cumJd[0] + p * totalDays);
}

function indexToProgress(traj, idx) {
  const n = traj.jd.length;
  if (n <= 1) return 0;
  const { cumJd, totalDays } = getBranchTimeInfo(traj);
  const clampedIdx = Math.max(0, Math.min(n - 1, idx));
  return Math.max(0, Math.min(1, (cumJd[clampedIdx] - cumJd[0]) / totalDays));
}

function jdToProgress(traj, jd) {
  const n = traj.jd.length;
  if (n <= 1) return 0;
  const { cumJd, totalDays } = getBranchTimeInfo(traj);
  return Math.max(0, Math.min(1, (jd - cumJd[0]) / totalDays));
}

function formatInterpolatedUtc(baseUtcStr, deltaDays) {
  const ms = Date.parse(baseUtcStr);
  if (!Number.isFinite(ms)) return baseUtcStr.replace("T", " ").slice(0, 19) + "Z";
  return new Date(ms + deltaDays * 86400000).toISOString().replace("T", " ").slice(0, 19) + "Z";
}

function applyCraftKinematics(craftState, mission, branchId, traj, phases, i0, i1, t, jd) {
  const n = traj.jd.length;
  const p0 = getPointPos(traj, i0, state.frame);
  const p1 = getPointPos(traj, i1, state.frame);
  const posKm = [
    p0[0] + (p1[0] - p0[0]) * t,
    p0[1] + (p1[1] - p0[1]) * t,
    p0[2] + (p1[2] - p0[2]) * t,
  ];
  const worldPos = astroToThreeInto(posKm, craftState.group.position);

  const pIdx = traj.phase_idx[i0];
  const ph = (phases || mission.phases)[pIdx] || { name_cn: "—", color: "#94a3b8", phase: "" };
  const ve = traj.v_eme2000[i0];
  const vl = (traj.v_lci || traj.v_target || traj.v_eme2000)[i0];
  const vh = (traj.v_helio || traj.v_eme2000)[i0];
  const vm = (traj.v_target || traj.v_mci || traj.v_lci || traj.v_eme2000)[i0];

  if (state.frame === "HELIO") {
    astroToThreeInto(vh, _dirVec);
  } else if (state.frame === "MCI" || state.frame === "MECI" || state.frame === "VCI") {
    astroToThreeInto(vm, _dirVec);
  } else if (state.frame === "LCI") {
    astroToThreeInto(vl, _dirVec);
  } else if (state.frame === "SYNODIC" || state.frame === "SE_SYNODIC") {
    const j0 = Math.max(0, i0 - 1);
    const j1 = Math.min(n - 1, i0 + 1);
    astroToThreeInto(getPointPos(traj, j1, state.frame), _dirVec)
      .sub(astroToThreeInto(getPointPos(traj, j0, state.frame), _tmpVecA));
  } else {
    astroToThreeInto(ve, _dirVec);
  }

  const phKey = (ph.phase || ph.name_cn || "").toLowerCase();
  const isRetroBurn = /loi|moi|poi|roi|rsoi|descent|brake|deorbit|制动|捕获|降落|离轨|进入/.test(phKey);
  const isBurn = /tli|loi|moi|dsm|poi|roi|rsoi|pullup|plane_change|tei|hoi|pc2|tcm|rescue|descent|ascent|doi|lor_circ|deorbit|burn|机动|制动|加速|捕获|变轨|起飞|降轨|抬升|离轨/.test(phKey);

  if (_dirVec.lengthSq() > 1e-12) {
    _dirVec.normalize();
    if (isRetroBurn) _dirVec.negate();
    craftState.modelSlot.quaternion.setFromUnitVectors(_upVec, _dirVec);
  }

  // Dynamic multi-module separation & staging (Apollo CSM/LM, CE-5T1, DRO-A/B, CE-5, CE-6)
  const parts = craftState.parts;
  if (parts) {
    if (branchId === "primary" && parts.lmGroup) {
      const lmBranch = mission.branches?.find((b) => b.branch_id === "lm_ops" && b.trajectory);
      const separated = lmBranch ? jd >= lmBranch.trajectory.jd[0] : false;
      parts.lmGroup.visible = !separated;
      if (parts.probeGroup) parts.probeGroup.visible = separated;
    }
    if (branchId === "lm_ops" && parts.descentGroup) {
      const ascentOnly = /ascent|lor|asc_deorbit|impact|交会|上升|撞月/.test(phKey);
      parts.descentGroup.visible = !ascentOnly;
      if (parts.descentPlume) parts.descentPlume.visible = isBurn && !ascentOnly;
      if (parts.ascentPlume) parts.ascentPlume.visible = isBurn && ascentOnly;
      craftState.plume = ascentOnly ? parts.ascentPlume : parts.descentPlume;
    }
    if (branchId === "primary" && parts.serviceModuleGroup) {
      const smBranch = mission.branches?.find((b) => b.branch_id === "service_module_ext" && b.trajectory);
      const smSep = smBranch ? jd >= smBranch.trajectory.jd[0] : /entry|再入/.test(phKey);
      parts.serviceModuleGroup.visible = !smSep;
    }
    if (branchId === "primary" && parts.droBGroup) {
      const droBBranch = mission.branches?.find((b) => b.branch_id === "dro_b_resonant" && b.trajectory);
      const droBSep = droBBranch ? jd >= droBBranch.trajectory.jd[0] : false;
      parts.droBGroup.visible = !droBSep;
    }
    if (branchId === "primary" && parts.landerAscenderGroup) {
      const laBranch = mission.branches?.find((b) => b.branch_id === "lander_ascender" && b.trajectory);
      const laSep = laBranch
        ? jd >= laBranch.trajectory.jd[0]
        : /rendezvous|tei|transearth|ret_tcm|avoidance|sel1|dro|flyby_trim|交会|返回|日地|拓展/.test(phKey);
      parts.landerAscenderGroup.visible = !laSep;
      if (parts.returnerGroup) {
        const retSep = /avoidance|sel1|cislunar_dro|dro_tcm|droi|dro_extended|flyby_trim|规避|日地|拓展/.test(phKey);
        parts.returnerGroup.visible = !retSep;
      }
    }
    if (branchId === "lander_ascender" && parts.landerGroup) {
      const ascentOnly = /ascent|lor|rendezvous|impact|起飞|上升|交会|撞月/.test(phKey);
      parts.landerGroup.visible = !ascentOnly;
      if (parts.descentPlume) parts.descentPlume.visible = isBurn && !ascentOnly;
      if (parts.ascentPlume) parts.ascentPlume.visible = isBurn && ascentOnly;
      craftState.plume = ascentOnly ? parts.ascentPlume : parts.descentPlume;
    }
    if (branchId === "primary" && parts.edlCapsuleGroup) {
      const edlBranch = mission.branches?.find((b) => b.branch_id === "lander_zhurong" && b.trajectory);
      const edlSep = edlBranch
        ? jd >= edlBranch.trajectory.jd[0]
        : /pullup|post_sep|safe_orbit|relay|remote_sensing|抬升|中继|遥感/.test(phKey);
      parts.edlCapsuleGroup.visible = !edlSep;
    }
  }

  if (craftState.plume) craftState.plume.visible = isBurn;
  return { worldPos, pIdx, ph, ve, vl, vh, vm };
}

function updateAtProgress(skipViewScales = false) {
  const m = state.missionData;
  if (!m) return;
  const activeBranch = getActiveBranchData();
  const traj = activeBranch.trajectory;
  const { i0, i1, t: blend } = progressToSample(traj, state.progress);

  const lerp3 = (a, b) => [
    a[0] + (b[0] - a[0]) * blend,
    a[1] + (b[1] - a[1]) * blend,
    a[2] + (b[2] - a[2]) * blend,
  ];

  const em0 = getEarthMoonPos(traj, i0, state.frame);
  const em1 = getEarthMoonPos(traj, i1, state.frame);
  astroToThreeInto(lerp3(em0.earth, em1.earth), earthGroup.position);
  astroToThreeInto(lerp3(em0.moon, em1.moon), moonGroup.position);
  if (em0.mercury && em1.mercury) astroToThreeInto(lerp3(em0.mercury, em1.mercury), mercuryGroup.position);
  if (em0.venus && em1.venus) astroToThreeInto(lerp3(em0.venus, em1.venus), venusGroup.position);
  if (em0.mars && em1.mars) astroToThreeInto(lerp3(em0.mars, em1.mars), marsGroup.position);
  if (em0.jupiter && em1.jupiter) astroToThreeInto(lerp3(em0.jupiter, em1.jupiter), jupiterGroup.position);
  if (em0.saturn && em1.saturn) astroToThreeInto(lerp3(em0.saturn, em1.saturn), saturnGroup.position);
  if (em0.uranus && em1.uranus) astroToThreeInto(lerp3(em0.uranus, em1.uranus), uranusGroup.position);
  if (em0.neptune && em1.neptune) astroToThreeInto(lerp3(em0.neptune, em1.neptune), neptuneGroup.position);

  // Real instantaneous epoch, Sun lighting, Starfield alignment & Earth/Moon/Mars/Inner orientations
  const jd = traj.jd[i0] + (traj.jd[i1] - traj.jd[i0]) * blend;
  const rMoonEme = lerp3(traj.r_moon_eme2000[i0], traj.r_moon_eme2000[i1]);
  const { sunDirEme, moonHEme, seZEme } = sampleSolarEphem(m, jd);
  const rFrame = computeFrameRotation(state.frame, rMoonEme, sunDirEme, moonHEme, seZEme);
  let sunDirFrame = mat3MulVec(rFrame, sunDirEme);
  if (state.frame === "MCI" && traj.r_mars_helio) {
    const rmh = lerp3(traj.r_mars_helio[i0], traj.r_mars_helio[i1]);
    const rmhN = Math.hypot(rmh[0], rmh[1], rmh[2]);
    if (rmhN > 1e3) sunDirFrame = [-rmh[0] / rmhN, -rmh[1] / rmhN, -rmh[2] / rmhN];
  } else if (state.frame === "MECI" && traj.r_mercury_helio) {
    const rmeh = lerp3(traj.r_mercury_helio[i0], traj.r_mercury_helio[i1]);
    const rmehN = Math.hypot(rmeh[0], rmeh[1], rmeh[2]);
    if (rmehN > 1e3) sunDirFrame = [-rmeh[0] / rmehN, -rmeh[1] / rmehN, -rmeh[2] / rmehN];
  } else if (state.frame === "VCI" && traj.r_venus_helio) {
    const rvh = lerp3(traj.r_venus_helio[i0], traj.r_venus_helio[i1]);
    const rvhN = Math.hypot(rvh[0], rvh[1], rvh[2]);
    if (rvhN > 1e3) sunDirFrame = [-rvh[0] / rvhN, -rvh[1] / rvhN, -rvh[2] / rvhN];
  }

  astroToThreeInto(sunDirFrame, _sunDirThree).normalize();
  sunLight.position.copy(_sunDirThree).multiplyScalar(1500);
  sunSprite.position.copy(_sunDirThree).multiplyScalar(2500);
  atmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
  atmoRimMat.uniforms.uSunDir.value.copy(_sunDirThree);
  if (state.frame === "HELIO") {
    if (marsGroup.position.lengthSq() > 1e-6) {
      marsAtmoMat.uniforms.uSunDir.value.copy(marsGroup.position).negate().normalize();
    } else {
      marsAtmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
    }
    if (mercuryGroup.position.lengthSq() > 1e-6) {
      mercuryRimMat.uniforms.uSunDir.value.copy(mercuryGroup.position).negate().normalize();
    } else {
      mercuryRimMat.uniforms.uSunDir.value.copy(_sunDirThree);
    }
    if (venusGroup.position.lengthSq() > 1e-6) {
      venusAtmoMat.uniforms.uSunDir.value.copy(venusGroup.position).negate().normalize();
    } else {
      venusAtmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
    }
  } else {
    marsAtmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
    mercuryRimMat.uniforms.uSunDir.value.copy(_sunDirThree);
    venusAtmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
  }
  marsAtmoGroup.visible = state.showAtmosphere;
  venusAtmoGroup.visible = state.showAtmosphere;

  _rotMat4.set(...astroMat3ToThreeElements(rFrame));
  skyDomeGroup.quaternion.setFromRotationMatrix(_rotMat4);
  earthGroup.quaternion.setFromRotationMatrix(_rotMat4);

  const era = earthRotationAngleRad(jd);
  earthMesh.rotation.y = era;
  cloudMesh.rotation.y = era + 0.025;

  const rMoonToEme = moonBodyToEmeMatrix(jd);
  const rMoonToFrame = mat3MulMat3(rFrame, rMoonToEme);
  _moonMat4.set(...astroMat3ToThreeElements(rMoonToFrame));
  moonGroup.quaternion.setFromRotationMatrix(_moonMat4);

  const rMarsToEme = marsBodyToEmeMatrix(jd);
  const rMarsToFrame = mat3MulMat3(rFrame, rMarsToEme);
  _marsMat4.set(...astroMat3ToThreeElements(rMarsToFrame));
  marsGroup.quaternion.setFromRotationMatrix(_marsMat4);

  const rVenusToFrame = mat3MulMat3(rFrame, venusBodyToEmeMatrix(jd));
  _marsMat4.set(...astroMat3ToThreeElements(rVenusToFrame));
  venusGroup.quaternion.setFromRotationMatrix(_marsMat4);

  const rMercToFrame = mat3MulMat3(rFrame, mercuryBodyToEmeMatrix(jd));
  _marsMat4.set(...astroMat3ToThreeElements(rMercToFrame));
  mercuryGroup.quaternion.setFromRotationMatrix(_marsMat4);

  const activeState = {
    group: scGroup,
    modelSlot: scModelSlot,
    plume: activePlume,
    parts: activeParts,
  };
  const { worldPos: scPos, pIdx, ph, ve, vl, vh, vm } = applyCraftKinematics(
    activeState, m, activeBranch.branch_id, traj, activeBranch.phases || m.phases, i0, i1, blend, jd
  );
  activePlume = activeState.plume;

  // Simultaneously update all companion spacecraft flying on separate orbits
  for (const c of companionCrafts) {
    const inFlight = jd >= c.jdStart && jd <= c.jdEnd;
    c.group.visible = inFlight;
    if (!inFlight) continue;
    const { i0: ci0, i1: ci1, t: ct } = jdToSample(c.traj, jd);
    applyCraftKinematics(c, m, c.branchId, c.traj, c.phases, ci0, ci1, ct, jd);
  }

  // Update luminous comet-tail motion trail by walking actual consecutive trajectory vertices
  // backward from current position (never skipping samples, so it hugs the curve and never cuts chords).
  const trailHex = ph.color || "#38bdf8";
  if (trailHex !== lastTrailColorHex) {
    lastTrailColorHex = trailHex;
    _tmpTrailColor.set(trailHex);
  }
  const trailColor = _tmpTrailColor;
  let trailCount = 0;
  _trailPtsBuf[trailCount++].copy(scPos);
  _trailPrevPt.copy(scPos);
  let hasPrevDir = false;
  let accumAngle = 0;
  const MAX_TRAIL_ANGLE = (72 * Math.PI) / 180; // ~72 deg arc max so small orbits never wrap/cross
  const MAX_KINK_ANGLE = (115 * Math.PI) / 180; // Stop at stroboscopic/aliasing spikes

  for (let idx = i0; idx >= 0 && trailCount < SC_TRAIL_LEN; idx--) {
    astroToThreeInto(getPointPos(traj, idx, state.frame), _tmpVecC);
    _trailCurDir.subVectors(_tmpVecC, _trailPrevPt);
    const segLen = _trailCurDir.length();
    if (segLen < 1e-5) continue;
    _trailCurDir.divideScalar(segLen);
    if (hasPrevDir) {
      const dot = Math.max(-1, Math.min(1, _trailPrevDir.dot(_trailCurDir)));
      const turn = Math.acos(dot);
      if (turn > MAX_KINK_ANGLE) break;
      accumAngle += turn;
      if (accumAngle > MAX_TRAIL_ANGLE) break;
    }
    _trailPtsBuf[trailCount++].copy(_tmpVecC);
    _trailPrevPt.copy(_tmpVecC);
    _trailPrevDir.copy(_trailCurDir);
    hasPrevDir = true;
  }

  if (trailCount >= 2) {
    scTrailLine.visible = true;
    for (let k = 0; k < trailCount; k++) {
      // Reverse so k=0 is fading tail, k=trailCount-1 is bright spacecraft head
      const pt = _trailPtsBuf[trailCount - 1 - k];
      scTrailPositions[k * 3] = pt.x;
      scTrailPositions[k * 3 + 1] = pt.y;
      scTrailPositions[k * 3 + 2] = pt.z;
      const frac = k / (trailCount - 1);
      const glow = Math.pow(frac, 2.2);
      const hot = Math.pow(frac, 6.0) * 0.28;
      scTrailColors[k * 3] = Math.min(1, (trailColor.r + hot) * glow);
      scTrailColors[k * 3 + 1] = Math.min(1, (trailColor.g + hot) * glow);
      scTrailColors[k * 3 + 2] = Math.min(1, (trailColor.b + hot) * glow);
    }
    scTrailGeom.setDrawRange(0, trailCount);
    scTrailGeom.attributes.position.needsUpdate = true;
    scTrailGeom.attributes.color.needsUpdate = true;
  } else {
    scTrailLine.visible = false;
    scTrailGeom.setDrawRange(0, 0);
  }

  if (!skipViewScales) {
    updateViewDependentScales();
  }

  if (state.trackSpacecraft) {
    if (hasLastTrackedPos) {
      _trackDelta.copy(scPos).sub(_lastTrackedPos);
      camera.position.add(_trackDelta);
    }
    controls.target.copy(scPos);
    _lastTrackedPos.copy(scPos);
    hasLastTrackedPos = true;
  }

  // Update Live Telemetry HUD (cached DOM refs + change detection to avoid 60fps thrashing)
  const innerMode = isInnerMission(m);
  const mercMode = isMercuryMission(m);
  const venMode = isVenusMission(m);
  const marsMode = isMarsMission(m);
  const solarHelioMode = isSolarHelioMission(m);
  const smallBodyMode = isSmallBodyMission(m);
  const outerMode = isOuterMission(m);
  const isMarsTelem = !!(marsMode && traj.r_mars_km);
  const isMercuryTelem = !!(innerMode && mercMode && traj.r_mercury_km);
  const isVenusTelem = !!(innerMode && venMode && traj.r_venus_km);
  const isOuterTelem = !!((outerMode || solarHelioMode || smallBodyMode || (marsMode && !traj.r_mars_km)) && traj.r_jupiter_km);
  const rEarth = traj.r_earth_km[i0] + (traj.r_earth_km[i1] - traj.r_earth_km[i0]) * blend;
  const rMoon = traj.r_moon_km[i0] + (traj.r_moon_km[i1] - traj.r_moon_km[i0]) * blend;
  const mass = traj.mass_kg[i0] + (traj.mass_kg[i1] - traj.mass_kg[i0]) * blend;
  const vEci = Math.hypot(ve[0], ve[1], ve[2]);
  const vLci = Math.hypot(vl[0], vl[1], vl[2]);
  const metDays = jd - traj.jd[0];
  const metDigits = state.speed < 0.1 ? 3 : 2;
  const lang = getLang();

  dom.tUtc.textContent = formatInterpolatedUtc(traj.utc[i0], jd - traj.jd[i0]);

  const phaseKey = `${state.activeMissionId}:${state.activeBranchId}:${pIdx}:${lang}`;
  if (phaseKey !== lastTelemPhaseKey) {
    lastTelemPhaseKey = phaseKey;
    dom.tPhase.innerHTML = `<span class="phase-swatch" style="background:${safeCssColor(ph.color)};color:${safeCssColor(ph.color)}"></span>${escapeHtml(pick(ph, "name_cn", "name_en"))}`;
  }

  const telemKind = isOuterTelem ? "outer" : isMarsTelem ? "mars" : isMercuryTelem ? "mercury" : isVenusTelem ? "venus" : "lunar";
  const labelKey = `${telemKind}:${lang}`;
  if (labelKey !== lastTelemLabelKey) {
    lastTelemLabelKey = labelKey;
    dom.lblRearth.textContent = t(`telem_rearth_${telemKind}`);
    dom.lblRmoon.textContent = t(`telem_rmoon_${telemKind}`);
    dom.lblVel.textContent = t(`telem_vel_${telemKind}`);
  }

  if (isOuterTelem) {
    const rSun = traj.r_sun_km ? traj.r_sun_km[i0] + (traj.r_sun_km[i1] - traj.r_sun_km[i0]) * blend : AU_KM;
    const vHelio = Math.hypot(vh[0], vh[1], vh[2]);
    const rJ = traj.r_jupiter_km[i0] + (traj.r_jupiter_km[i1] - traj.r_jupiter_km[i0]) * blend;
    const rS = traj.r_saturn_km[i0] + (traj.r_saturn_km[i1] - traj.r_saturn_km[i0]) * blend;
    const rU = traj.r_uranus_km[i0] + (traj.r_uranus_km[i1] - traj.r_uranus_km[i0]) * blend;
    const rN = traj.r_neptune_km[i0] + (traj.r_neptune_km[i1] - traj.r_neptune_km[i0]) * blend;
    const nearest = [
      { n: lang === "en" ? "Jup" : "木", r: rJ },
      { n: lang === "en" ? "Sat" : "土", r: rS },
      { n: lang === "en" ? "Ura" : "天", r: rU },
      { n: lang === "en" ? "Nep" : "海", r: rN },
    ].reduce((a, b) => (b.r < a.r ? b : a));
    const nearTxt = nearest.r >= 1e6 ? `${(nearest.r / AU_KM).toFixed(2)} AU` : `${Math.round(nearest.r).toLocaleString()} km`;
    dom.tRearth.textContent = `${(rSun / AU_KM).toFixed(2)} AU / ${(rEarth / AU_KM).toFixed(2)} AU`;
    dom.tRmoon.textContent = `${nearest.n} ${nearTxt}`;
    dom.tVel.textContent = `${vHelio.toFixed(3)} km/s`;
  } else if (isMercuryTelem || isVenusTelem) {
    const rArr = isMercuryTelem ? traj.r_mercury_km : traj.r_venus_km;
    const rBody = isMercuryTelem ? R_MERCURY_KM : R_VENUS_KM;
    const rTgt = rArr[i0] + (rArr[i1] - rArr[i0]) * blend;
    const rSun = traj.r_sun_km ? traj.r_sun_km[i0] + (traj.r_sun_km[i1] - traj.r_sun_km[i0]) * blend : AU_KM;
    const vHelio = Math.hypot(vh[0], vh[1], vh[2]);
    const vTgt = Math.hypot(vm[0], vm[1], vm[2]);
    const reTxt = rEarth >= 1e6 ? `${(rEarth / 1e6).toFixed(2)}M km` : `${Math.round(rEarth).toLocaleString()} km`;
    dom.tRearth.textContent = `${(rSun / AU_KM).toFixed(3)} AU / ${reTxt}`;
    dom.tRmoon.textContent = `${Math.round(rTgt).toLocaleString()} / ${Math.round(rTgt - rBody).toLocaleString()} km`;
    dom.tVel.textContent = `${vHelio.toFixed(3)} / ${vTgt.toFixed(3)} km/s`;
  } else if (isMarsTelem) {
    const rMars = traj.r_mars_km[i0] + (traj.r_mars_km[i1] - traj.r_mars_km[i0]) * blend;
    const rSun = traj.r_sun_km ? traj.r_sun_km[i0] + (traj.r_sun_km[i1] - traj.r_sun_km[i0]) * blend : AU_KM;
    const vHelio = Math.hypot(vh[0], vh[1], vh[2]);
    const vMci = Math.hypot(vm[0], vm[1], vm[2]);
    const reTxt = rEarth >= 1e6 ? `${(rEarth / 1e6).toFixed(2)}M km` : `${Math.round(rEarth).toLocaleString()} km`;
    dom.tRearth.textContent = `${(rSun / AU_KM).toFixed(3)} AU / ${reTxt}`;
    dom.tRmoon.textContent = `${Math.round(rMars).toLocaleString()} / ${Math.round(rMars - R_MARS_KM).toLocaleString()} km`;
    dom.tVel.textContent = `${vHelio.toFixed(3)} / ${vMci.toFixed(3)} km/s`;
  } else {
    dom.tRearth.textContent = `${Math.round(rEarth).toLocaleString()} / ${Math.round(rEarth - R_EARTH_KM).toLocaleString()} km`;
    dom.tRmoon.textContent = `${Math.round(rMoon).toLocaleString()} / ${Math.round(rMoon - R_MOON_KM).toLocaleString()} km`;
    dom.tVel.textContent = `${vEci.toFixed(3)} / ${vLci.toFixed(3)} km/s`;
  }
  dom.tMass.textContent = `${mass.toLocaleString(undefined, { maximumFractionDigits: 1 })} kg`;
  dom.pbMet.textContent = `MET +${metDays.toFixed(metDigits)} d (${(state.progress * 100).toFixed(1)}%)`;

  dom.scrubber.value = String(Math.round(state.progress * 10000));
  dom.scrubber.style.setProperty("--scrubber-pct", `${(state.progress * 100).toFixed(2)}%`);

  // Highlight active phase in legend & 3D orbit opacity only when phase index changes
  if (pIdx !== lastActivePhaseIdx) {
    lastActivePhaseIdx = pIdx;
    for (let i = 0; i < phaseItemNodes.length; i++) {
      const node = phaseItemNodes[i];
      node.el.classList.toggle("active-phase", node.idx === pIdx);
    }
    phaseLineMap.forEach((line, idx) => {
      if (line.material) line.material.opacity = idx === pIdx ? 1.0 : 0.78;
    });
  }
  for (let i = 0; i < tlMarkerItems.length; i++) {
    const item = tlMarkerItems[i];
    const active = Math.abs(item.progress - state.progress) < 0.015;
    if (item.active !== active) {
      item.active = active;
      item.el.classList.toggle("tl-active", active);
    }
  }
}

function renderTimelineMarkers() {
  const host = document.getElementById("timeline-markers");
  const m = state.missionData;
  if (!host || !m) return;
  const activeBranch = getActiveBranchData();
  const traj = activeBranch.trajectory;
  const n = traj.jd.length;
  if (n < 2) {
    host.innerHTML = "";
    return;
  }

  document.getElementById("pb-start").textContent = traj.utc[0].slice(0, 10);
  document.getElementById("pb-end").textContent = traj.utc[n - 1].slice(0, 10);

  // Paint mission phase color ribbon directly into #time-scrubber track
  const barPhases = activeBranch.phases || m.phases || [];
  if (dom.scrubber && barPhases.length > 0 && traj.phase_idx && traj.phase_idx.length === n) {
    const stops = [];
    let segStartIdx = 0;
    const pArrBar = traj.phase_idx;
    for (let i = 1; i <= n; i++) {
      if (i === n || pArrBar[i] !== pArrBar[segStartIdx]) {
        const phObj = barPhases[pArrBar[segStartIdx]];
        const col = (phObj && phObj.color) || "#38bdf8";
        const p0 = (indexToProgress(traj, segStartIdx) * 100).toFixed(2);
        const p1 = (indexToProgress(traj, i === n ? n - 1 : i) * 100).toFixed(2);
        stops.push(`${col} ${p0}%`, `${col} ${p1}%`);
        segStartIdx = i;
      }
    }
    if (stops.length >= 2) {
      dom.scrubber.style.setProperty("--phase-bar-bg", `linear-gradient(90deg, ${stops.join(", ")})`);
    }
  }

  const events = [];
  // 1. All finite-burn maneuvers
  (activeBranch.maneuvers || []).forEach((b) => {
    const locName = localizeDataText(b.name || "Burn");
    const shortName = locName.split(/[\s(（]/)[0].slice(0, 10);
    events.push({
      progress: jdToProgress(traj, b.jd),
      label: shortName,
      title: `🔥 ${locName}\n${(b.ignition_utc || "").replace("T", " ").slice(0, 19)}Z\nΔv: ${b.dv_mag_ms} m/s · ${t("tt_duration")}: ${b.burn_duration_s} s · ${t("tt_prop")}: ${b.propellant_used_kg} kg`,
      kind: "burn",
    });
  });

  // 2. Major phase transitions not already covered by a close burn marker
  const pArr = traj.phase_idx;
  const phases = activeBranch.phases || m.phases;
  for (let i = 1; i < n; i++) {
    if (pArr[i] !== pArr[i - 1]) {
      const prog = indexToProgress(traj, i);
      const nearBurn = events.some((ev) => Math.abs(ev.progress - prog) < 0.018);
      if (!nearBurn) {
        const ph = phases[pArr[i]];
        if (ph) {
          const phLabel = pick(ph, "name_cn", "name_en", ph.phase || "");
          const shortPh = phLabel.slice(0, getLang() === "en" ? 10 : 6);
          events.push({
            progress: prog,
            label: shortPh,
            title: `▸ ${t("tl_phase_switch")}${phLabel}\n${traj.utc[i].replace("T", " ").slice(0, 19)}Z`,
            kind: "phase",
          });
        }
      }
    }
  }

  // 3. Companion spacecraft separation markers when viewing primary branch
  if (activeBranch.branch_id === "primary" && Array.isArray(m.branches) && m.branches.length > 1) {
    m.branches.forEach((b) => {
      if (b.is_primary || !b.trajectory || !b.trajectory.jd || b.trajectory.jd.length < 2) return;
      const splitJd = b.trajectory.jd[0];
      const prog = jdToProgress(traj, splitJd);
      const bName = getBranchDisplayName(m, b);
      events.push({
        progress: prog,
        label: `${t("tl_sep_prefix")}${getBranchShortTag(m, b)}`,
        title: `▸ ${t("tl_sep_event")}${bName}\n${(b.trajectory.utc[0] || "").replace("T", " ").slice(0, 19)}Z`,
        kind: "phase",
      });
    });
  }

  events.sort((a, b) => a.progress - b.progress);

  // De-overlap inline labels: hide label text by default (reveal on hover) when too close
  let previousEdge = -Infinity;
  const width = host.clientWidth;
  host.innerHTML = events
    .map((ev) => {
      const pct = Math.max(0.5, Math.min(99.5, ev.progress * 100));
      const x = width * pct / 100;
      const half = 7 + ev.label.length * 5.5;
      const compact = x - half < Math.max(0, previousEdge + 6) || x + half > width;
      if (!compact) previousEdge = x + half;
      const cls = `tl-marker ${ev.kind === "phase" ? "tl-phase" : "tl-burn"}${compact ? " tl-compact" : ""}`;
      return `<div class="${cls}" style="left:${pct.toFixed(2)}%" data-progress="${ev.progress.toFixed(6)}" title="${escapeHtml(ev.title)}">
        <span class="tl-label">${escapeHtml(ev.label)}</span>
        <span class="tl-dot"></span>
      </div>`;
    })
    .join("");

  tlMarkerItems = [];
  host.querySelectorAll(".tl-marker").forEach((el) => {
    tlMarkerItems.push({ el, progress: Number(el.dataset.progress), active: false });
    el.addEventListener("click", () => {
      state.progress = Number(el.dataset.progress);
      updateAtProgress();
    });
  });
}

function updateActiveCamButtons(mode) {
  state.activeCamMode = mode;
  document.querySelectorAll("[data-cam]").forEach((btn) => {
    btn.classList.toggle("active-cam", btn.dataset.cam === mode);
  });
}

// Fit the exported trajectory in camera space. The astronomy data stays unchanged.
// Use an orthonormal basis so portrait screens keep both ends of the transfer.
let autoFrame = true;
function frameTransfer(target, position) {
  if (!orbitGroup.children.length) return;
  const axis = position.clone().sub(target).normalize();
  const right = new THREE.Vector3().crossVectors(camera.up, axis).normalize();
  const up = new THREE.Vector3().crossVectors(axis, right);
  const project = new THREE.Matrix4().makeBasis(right, up, axis).transpose();
  const bounds = new THREE.Box3();
  const point = new THREE.Vector3();
  for (const line of orbitGroup.children) {
    const vertices = line.geometry.attributes.position;
    for (let i = 0; i < vertices.count; i++) {
      bounds.expandByPoint(point.fromBufferAttribute(vertices, i).applyMatrix4(project));
    }
  }
  if (bounds.isEmpty()) return;
  const half = bounds.getSize(new THREE.Vector3()).multiplyScalar(0.5);
  const tan = Math.tan(THREE.MathUtils.degToRad(camera.fov / 2));
  const distance = half.z + Math.max(4, half.x / (camera.aspect * 0.76), half.y / 0.48) / tan;
  bounds.getCenter(target).applyMatrix4(project.transpose());
  position.copy(target).addScaledVector(axis, distance);
}

function focusCamera(mode, instant = false) {
  autoFrame = mode === "overview";
  state.trackSpacecraft = mode === "sc";
  hasLastTrackedPos = false;
  updateActiveCamButtons(mode);

  const dstTarget = new THREE.Vector3();
  const dstPos = new THREE.Vector3();

  if (mode === "sun") {
    dstTarget.set(0, 0, 0);
    dstPos.set(0, isOuterMission(state.missionData) ? 28 : 26, isOuterMission(state.missionData) ? 40 : 36);
  } else if (mode === "earth") {
    dstTarget.copy(earthGroup.position);
    const off = state.frame === "HELIO" ? _tmpVecB.set(3.5, 2.5, 4.5) : _tmpVecB.set(2.2, 1.5, 2.8);
    dstPos.copy(earthGroup.position).add(off);
  } else if (mode === "moon") {
    dstTarget.copy(moonGroup.position);
    const offset = state.frame === "LCI" ? _tmpVecB.set(1.1, 0.8, 1.5) : _tmpVecB.set(1.6, 1.1, 2.0);
    dstPos.copy(moonGroup.position).add(offset);
  } else if (mode === "mercury") {
    dstTarget.copy(mercuryGroup.position);
    const off = state.frame === "MECI" ? _tmpVecB.set(1.5, 1.1, 2.0) : _tmpVecB.set(3.2, 2.2, 4.0);
    dstPos.copy(mercuryGroup.position).add(off);
  } else if (mode === "venus") {
    dstTarget.copy(venusGroup.position);
    const off = state.frame === "VCI" ? _tmpVecB.set(2.2, 1.6, 2.9) : _tmpVecB.set(3.4, 2.4, 4.2);
    dstPos.copy(venusGroup.position).add(off);
  } else if (mode === "mars") {
    dstTarget.copy(marsGroup.position);
    const off = state.frame === "MCI" ? _tmpVecB.set(1.8, 1.3, 2.4) : _tmpVecB.set(3.5, 2.5, 4.5);
    dstPos.copy(marsGroup.position).add(off);
  } else if (mode === "jupiter" || mode === "saturn" || mode === "uranus" || mode === "neptune") {
    const grpMap = { jupiter: jupiterGroup, saturn: saturnGroup, uranus: uranusGroup, neptune: neptuneGroup };
    const grp = grpMap[mode];
    dstTarget.copy(grp.position);
    dstPos.copy(grp.position).add(_tmpVecB.set(5.5, 4.0, 7.0));
  } else if (mode === "sc") {
    dstTarget.copy(scGroup.position);
    dstPos.copy(scGroup.position).add(_tmpVecB.set(0.24, 0.16, 0.30));
    _lastTrackedPos.copy(scGroup.position);
    hasLastTrackedPos = true;
  } else {
    // Overview
    if (state.frame === "HELIO") {
      dstTarget.set(0, 0, 0);
      if (isOuterMission(state.missionData)) {
        dstPos.set(0, 78, 115);
      } else if (isInnerMission(state.missionData)) {
        dstPos.set(0, 22, 32);
      } else {
        dstPos.set(0, 32, 46);
      }
    } else if (state.frame === "MECI") {
      dstTarget.set(0, 0, 0);
      dstPos.set(3.2, 2.6, 4.8);
    } else if (state.frame === "VCI") {
      dstTarget.set(0, 0, 0);
      dstPos.set(3.8, 3.0, 5.4);
    } else if (state.frame === "MCI") {
      dstTarget.set(0, 0, 0);
      dstPos.set(6.5, 5.2, 9.5);
    } else if (state.frame === "LCI") {
      dstTarget.set(0, 0, 0);
      dstPos.set(2.4, 1.8, 3.2);
    } else if (state.frame === "SYNODIC") {
      dstTarget.set(19, 0, 0);
      dstPos.set(19, 52, 26);
    } else if (state.frame === "SE_SYNODIC") {
      dstTarget.set(0, 0, 0);
      dstPos.set(0, 140, 220);
    } else {
      dstTarget.set(0, 0, 0);
      dstPos.set(32, 26, 48);
    }
  }

  if (autoFrame && ["SYNODIC", "EME2000", "HELIO"].includes(state.frame)) {
    frameTransfer(dstTarget, dstPos);
  }
  if (instant || mode === "sc") {
    cameraTransition = null;
    controls.target.copy(dstTarget);
    camera.position.copy(dstPos);
    controls.update();
    updateBodyScales();
  } else {
    const travel = controls.target.distanceTo(dstTarget);
    cameraTransition = {
      startTime: performance.now(),
      duration: Math.min(720, Math.max(420, 360 + travel * 2.5)),
      fromTarget: controls.target.clone(),
      toTarget: dstTarget,
      fromPos: camera.position.clone(),
      toPos: dstPos,
      arcLift: Math.min(28, travel * 0.22),
    };
  }
}

// Raycaster for Burn Marker Hover Tooltip & Click-to-Jump
const raycaster = new THREE.Raycaster();
const mouseNDC = new THREE.Vector2();
const tooltip = document.getElementById("scene-tooltip");
let pointerDownXY = null;

function raycastBurnMarker(ev) {
  if (!state.showBurns || burnMeshes.length === 0) return null;
  const rect = canvas.getBoundingClientRect();
  mouseNDC.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
  mouseNDC.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
  raycaster.setFromCamera(mouseNDC, camera);
  const hits = raycaster.intersectObjects(burnMeshes, false);
  return hits.length > 0 ? { hit: hits[0], rect } : null;
}

canvas.addEventListener("pointerdown", (ev) => {
  pointerDownXY = { x: ev.clientX, y: ev.clientY };
});

canvas.addEventListener("pointerup", (ev) => {
  if (!pointerDownXY) return;
  const dist = Math.hypot(ev.clientX - pointerDownXY.x, ev.clientY - pointerDownXY.y);
  pointerDownXY = null;
  if (dist > 5) return;
  const res = raycastBurnMarker(ev);
  if (res && state.missionData) {
    const b = res.hit.object.userData.burn;
    const activeBranch = getActiveBranchData();
    const traj = activeBranch && activeBranch.trajectory;
    if (b && traj) {
      state.progress = jdToProgress(traj, b.jd);
      updateAtProgress();
    }
  }
});

canvas.addEventListener("pointermove", (ev) => {
  const res = raycastBurnMarker(ev);
  if (res) {
    const { hit, rect } = res;
    const b = hit.object.userData.burn;
    canvas.style.cursor = "pointer";
    tooltip.innerHTML = `
      <div style="font-weight:700;color:#fbbf24;margin-bottom:3px;">🔥 ${escapeHtml(localizeDataText(b.name))}</div>
      <div class="mono" style="font-size:11px;color:#cbd5e1;">${escapeHtml(b.ignition_utc)}</div>
      <div style="margin-top:4px;">${t("tt_engine")}${escapeHtml(localizeDataText(b.engine_name))}</div>
      <div class="mono">Δv: ${escapeHtml(b.dv_mag_ms)} m/s · ${t("tt_duration")}: ${escapeHtml(b.burn_duration_s)} s · ${t("tt_prop")}: ${escapeHtml(b.propellant_used_kg)} kg</div>
      <div style="margin-top:4px;font-size:10.5px;color:#38bdf8;">↳ ${t("tt_click_jump")}</div>
    `;
    tooltip.classList.remove("hidden");
    const tw = tooltip.offsetWidth || 260;
    const th = tooltip.offsetHeight || 96;
    let left = ev.clientX - rect.left + 14;
    let top = ev.clientY - rect.top + 14;
    if (left + tw + 12 > rect.width) left = Math.max(12, ev.clientX - rect.left - tw - 14);
    if (top + th + 12 > rect.height) top = Math.max(12, ev.clientY - rect.top - th - 14);
    tooltip.style.left = `${left}px`;
    tooltip.style.top = `${top}px`;
  } else {
    canvas.style.cursor = "";
    tooltip.classList.add("hidden");
  }
});

canvas.addEventListener("pointerleave", () => {
  canvas.style.cursor = "";
  tooltip.classList.add("hidden");
});

// Double-click any visible celestial body to smoothly focus on it
canvas.addEventListener("dblclick", (ev) => {
  const rect = canvas.getBoundingClientRect();
  mouseNDC.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
  mouseNDC.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
  raycaster.setFromCamera(mouseNDC, camera);
  const targets = [
    { group: sunBodyGroup, mode: "sun" },
    { group: mercuryGroup, mode: "mercury" },
    { group: venusGroup, mode: "venus" },
    { group: earthGroup, mode: "earth" },
    { group: moonGroup, mode: "moon" },
    { group: marsGroup, mode: "mars" },
    { group: jupiterGroup, mode: "jupiter" },
    { group: saturnGroup, mode: "saturn" },
    { group: uranusGroup, mode: "uranus" },
    { group: neptuneGroup, mode: "neptune" },
  ];
  for (const tObj of targets) {
    if (!tObj.group.visible) continue;
    const hits = raycaster.intersectObject(tObj.group, true);
    if (hits.length > 0) {
      focusCamera(tObj.mode);
      return;
    }
  }
});

// ==================== SIDEBAR & PHASE LEGEND ====================
function getFilteredCatalog() {
  const q = state.search.trim().toLowerCase();
  return state.catalog.filter((m) => {
    if (state.filter !== "all" && m.category !== state.filter) return false;
    if (!q) return true;
    return (
      m.mission_id.toLowerCase().includes(q) ||
      m.name_cn.toLowerCase().includes(q) ||
      m.name_en.toLowerCase().includes(q) ||
      String(m.year).includes(q) ||
      (m.agency || "").toLowerCase().includes(q) ||
      (m.orbit_type_cn || "").toLowerCase().includes(q) ||
      (m.orbit_type_en || "").toLowerCase().includes(q)
    );
  });
}

function renderMissionList() {
  const listEl = document.getElementById("mission-list");
  const filtered = getFilteredCatalog();

  const isEn = getLang() === "en";
  const countEl = document.getElementById("mission-count");
  countEl.textContent =
    filtered.length === state.catalog.length
      ? String(state.catalog.length)
      : `${filtered.length} / ${state.catalog.length}`;

  if (filtered.length === 0) {
    listEl.innerHTML = `
      <div class="empty-state">
        <div>${t("empty_missions")}</div>
        <button type="button" id="btn-reset-filters" class="link-btn">${t("reset_filters")}</button>
      </div>
    `;
    document.getElementById("btn-reset-filters")?.addEventListener("click", () => {
      state.filter = "all";
      state.search = "";
      document.getElementById("mission-search").value = "";
      document.querySelectorAll(".pill").forEach((b) => {
        const active = b.dataset.filter === "all";
        b.classList.toggle("active", active);
        b.setAttribute("aria-pressed", String(active));
      });
      renderMissionList();
    });
    return;
  }

  listEl.innerHTML = filtered
    .map((m) => {
      const isSelected = m.mission_id === state.activeMissionId;
      const tofLabel =
        m.tof_days >= 1000
          ? `${(m.tof_days / 365.25).toFixed(1)} ${isEn ? "yr" : "年"}`
          : `${m.tof_days.toFixed(1)} d`;
      return `
    <div class="mission-card ${isSelected ? "active" : ""}" role="option" tabindex="0" aria-selected="${isSelected ? "true" : "false"}" data-id="${escapeHtml(m.mission_id)}" data-cat="${escapeHtml(m.category || "")}">
      <div class="mc-top">
        <span class="mc-name">${escapeHtml(isEn ? m.name_en : m.name_cn)}</span>
        <span class="mc-year">${escapeHtml(m.year)}</span>
      </div>
      <div class="mc-sub">${escapeHtml(isEn ? m.name_cn : m.name_en)} · ${escapeHtml(m.agency)}</div>
      <div class="mc-foot">
        <span>${escapeHtml(tofLabel)} · ${escapeHtml(m.phase_count)} ${t("unit_phases")}</span>
        <span class="mc-dv">Δv ${Math.round(m.total_dv_ms)} m/s</span>
      </div>
    </div>
  `;
    })
    .join("");
}

function updateMissionSelectionUI(missionId) {
  const listEl = document.getElementById("mission-list");
  if (!listEl) return;
  listEl.querySelectorAll(".mission-card").forEach((card) => {
    const active = card.dataset.id === missionId;
    card.classList.toggle("active", active);
    card.setAttribute("aria-selected", String(active));
  });
}

function renderBranchSwitcher() {
  const m = state.missionData;
  const group = document.getElementById("branch-group");
  const sw = document.getElementById("branch-switcher");
  if (!group || !sw) return;
  if (!m || !Array.isArray(m.branches) || m.branches.length <= 1) {
    group.style.display = "none";
    sw.innerHTML = "";
    return;
  }
  group.style.display = "";
  sw.innerHTML = m.branches
    .map((b) => {
      const active = b.branch_id === state.activeBranchId;
      return `<button type="button" class="seg-btn ${active ? "active" : ""}" aria-pressed="${active ? "true" : "false"}" data-branch="${escapeHtml(b.branch_id)}">${escapeHtml(getBranchDisplayName(m, b))}</button>`;
    })
    .join("");
  sw.querySelectorAll(".seg-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      state.activeBranchId = btn.dataset.branch;
      state.hiddenPhases.clear();
      state.progress = 0.0;
      renderBranchSwitcher();
      renderPhaseLegend();
      renderTimelineMarkers();
      rebuildOrbitScene();
      if (autoFrame) focusCamera("overview", true);
    });
  });
}

function renderPhaseLegend() {
  const m = state.missionData;
  if (!m) return;
  const activeBranch = getActiveBranchData();
  const phases = activeBranch.phases || m.phases;
  const el = document.getElementById("phase-legend");
  el.innerHTML = phases
    .map(
      (ph, idx) => `
    <div class="phase-item" data-phase-idx="${idx}">
      <input type="checkbox" aria-label="${escapeHtml(pick(ph, "name_cn", "name_en"))}" ${state.hiddenPhases.has(idx) ? "" : "checked"} data-toggle-idx="${idx}" />
      <span class="phase-swatch" style="background:${safeCssColor(ph.color)};color:${safeCssColor(ph.color)}"></span>
      <span class="phase-label" title="${escapeHtml(ph.name_cn)} (${escapeHtml(ph.name_en)})">${escapeHtml(pick(ph, "name_cn", "name_en"))}</span>
      <span class="phase-dur">${ph.duration_h >= 24 ? (ph.duration_h / 24).toFixed(1) + "d" : ph.duration_h.toFixed(1) + "h"}</span>
    </div>
  `
    )
    .join("");

  el.querySelectorAll("input[type='checkbox']").forEach((cb) => {
    cb.addEventListener("click", (e) => {
      e.stopPropagation();
      const idx = Number(cb.dataset.toggleIdx);
      if (cb.checked) state.hiddenPhases.delete(idx);
      else state.hiddenPhases.add(idx);
      const line = phaseLineMap.get(idx);
      if (line) line.visible = cb.checked;
    });
  });

  phaseItemNodes = [];
  lastActivePhaseIdx = -1;
  el.querySelectorAll(".phase-item").forEach((row) => {
    const idx = Number(row.dataset.phaseIdx);
    phaseItemNodes.push({ el: row, idx });
    row.addEventListener("click", () => {
      const activeBranch = getActiveBranchData();
      const traj = activeBranch && activeBranch.trajectory;
      if (!traj) return;
      const firstI = traj.phase_idx.indexOf(idx);
      if (firstI >= 0) {
        state.progress = indexToProgress(traj, firstI);
        updateAtProgress();
      }
    });
  });
}

// ==================== MISSION DATA DOSSIER PAGE ====================
const chartStateMap = new WeakMap();

function fmtAxisTick(val) {
  if (Math.abs(val) >= 1e6) return (val / 1e6).toFixed(1) + "M";
  if (Math.abs(val) >= 10000) return (val / 1000).toFixed(0) + "k";
  if (Math.abs(val) >= 100) return val.toFixed(0);
  if (Math.abs(val) >= 10) return val.toFixed(1);
  return val.toFixed(2);
}

function drawLineChart(canvas, xVals, seriesList, yUnit, hoverIdx = -1) {
  const ctx = canvas.getContext("2d");
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = canvas.clientWidth || 320;
  const h = canvas.clientHeight || 170;
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  ctx.scale(dpr, dpr);

  const hasRight = seriesList.some((s) => s.axis === "right");
  const padL = 48, padR = hasRight ? 44 : 14, padT = 18, padB = 24;
  const pw = Math.max(40, w - padL - padR);
  const ph = Math.max(40, h - padT - padB);

  const computeRange = (list) => {
    let lo = Infinity, hi = -Infinity;
    list.forEach((s) => {
      for (const v of s.data) {
        if (Number.isFinite(v)) {
          if (v < lo) lo = v;
          if (v > hi) hi = v;
        }
      }
    });
    if (!Number.isFinite(lo)) return { min: 0, max: 1 };
    if (hi <= lo) hi = lo + 1;
    const pad = (hi - lo) * 0.08;
    return { min: Math.max(0, lo - pad), max: hi + pad };
  };

  const leftSeries = seriesList.filter((s) => s.axis !== "right");
  const rightSeries = seriesList.filter((s) => s.axis === "right");
  const leftRange = computeRange(leftSeries.length ? leftSeries : seriesList);
  const rightRange = hasRight ? computeRange(rightSeries) : leftRange;

  const xMin = xVals[0] ?? 0;
  const xMax = xVals[xVals.length - 1] ?? 1;
  const xSpan = Math.max(xMax - xMin, 1e-6);

  ctx.clearRect(0, 0, w, h);

  // Grid lines & Y labels
  ctx.strokeStyle = "rgba(148, 163, 184, 0.14)";
  ctx.font = "10px JetBrains Mono, Consolas, monospace";
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const frac = i / 4;
    const y = padT + ph * (1 - frac);
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(w - padR, y);
    ctx.stroke();

    const lVal = leftRange.min + (leftRange.max - leftRange.min) * frac;
    ctx.fillStyle = hasRight ? (leftSeries[0]?.color || "#94a3b8") : "#94a3b8";
    ctx.textAlign = "right";
    ctx.fillText(fmtAxisTick(lVal), padL - 5, y + 3);

    if (hasRight) {
      const rVal = rightRange.min + (rightRange.max - rightRange.min) * frac;
      ctx.fillStyle = rightSeries[0]?.color || "#38bdf8";
      ctx.textAlign = "left";
      ctx.fillText(fmtAxisTick(rVal), w - padR + 5, y + 3);
    }
  }
  ctx.textAlign = "left";

  // X labels
  ctx.fillStyle = "#94a3b8";
  ctx.fillText("0 d", padL, h - 6);
  ctx.textAlign = "center";
  ctx.fillText(`${(xSpan * 0.5).toFixed(1)} d`, padL + pw * 0.5, h - 6);
  ctx.textAlign = "right";
  ctx.fillText(`${xSpan.toFixed(1)} d`, w - padR, h - 6);
  ctx.textAlign = "left";

  // Plot series
  seriesList.forEach((s) => {
    const rng = s.axis === "right" ? rightRange : leftRange;
    const ySpan = Math.max(rng.max - rng.min, 1e-9);
    ctx.strokeStyle = s.color;
    ctx.lineWidth = 1.8;
    ctx.beginPath();
    let started = false;
    for (let idx = 0; idx < s.data.length; idx++) {
      const v = s.data[idx];
      if (!Number.isFinite(v)) continue;
      const x = padL + ((xVals[idx] - xMin) / xSpan) * pw;
      const y = padT + ph * (1 - (v - rng.min) / ySpan);
      if (!started) {
        ctx.moveTo(x, y);
        started = true;
      } else {
        ctx.lineTo(x, y);
      }
    }
    ctx.stroke();
  });

  // Legend top-left (auto-measured spacing so labels never overlap)
  let lx = padL + 4;
  seriesList.forEach((s) => {
    const u = s.unit || yUnit;
    const lbl = `${s.label} (${u})`;
    ctx.fillStyle = s.color;
    ctx.fillRect(lx, 4, 9, 3);
    ctx.fillStyle = "#cbd5e1";
    ctx.fillText(lbl, lx + 12, 9);
    lx += ctx.measureText(lbl).width + 22;
  });

  // Interactive hover crosshair + value readout
  if (hoverIdx >= 0 && hoverIdx < xVals.length) {
    const hx = padL + ((xVals[hoverIdx] - xMin) / xSpan) * pw;
    ctx.save();
    ctx.strokeStyle = "rgba(148, 163, 184, 0.5)";
    ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.moveTo(hx, padT);
    ctx.lineTo(hx, padT + ph);
    ctx.stroke();
    ctx.setLineDash([]);

    const lines = [`MET ${(xVals[hoverIdx] - xMin).toFixed(2)} d`];
    seriesList.forEach((s) => {
      const v = s.data[hoverIdx];
      if (!Number.isFinite(v)) return;
      const rng = s.axis === "right" ? rightRange : leftRange;
      const ySpan = Math.max(rng.max - rng.min, 1e-9);
      const hy = padT + ph * (1 - (v - rng.min) / ySpan);
      ctx.fillStyle = s.color;
      ctx.beginPath();
      ctx.arc(hx, hy, 3.2, 0, Math.PI * 2);
      ctx.fill();
      const u = s.unit || yUnit;
      const valStr = Math.abs(v) >= 100 ? Math.round(v).toLocaleString() : v.toFixed(3);
      lines.push(`${s.label}: ${valStr} ${u}`);
    });

    const boxW = Math.max(...lines.map((l) => ctx.measureText(l).width)) + 14;
    const boxH = lines.length * 13 + 8;
    const bx = hx + 8 + boxW > w - padR ? Math.max(padL, hx - boxW - 8) : hx + 8;
    const by = padT + 4;
    ctx.fillStyle = "rgba(5, 8, 17, 0.9)";
    ctx.strokeStyle = "rgba(56, 189, 248, 0.45)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.roundRect(bx, by, boxW, boxH, 5);
    ctx.fill();
    ctx.stroke();
    lines.forEach((l, li) => {
      ctx.fillStyle = li === 0 ? "#38bdf8" : "#f1f5f9";
      ctx.fillText(l, bx + 7, by + 13 + li * 13);
    });
    ctx.restore();
  }

  if (!chartStateMap.has(canvas)) {
    canvas.addEventListener("mousemove", (ev) => {
      const st = chartStateMap.get(canvas);
      if (!st) return;
      const rect = canvas.getBoundingClientRect();
      const mx = ev.clientX - rect.left;
      const frac = Math.max(0, Math.min(1, (mx - st.padL) / st.pw));
      const targetX = st.xMin + frac * st.xSpan;
      let lo = 0, hi = st.xVals.length - 1;
      while (lo + 1 < hi) {
        const mid = (lo + hi) >> 1;
        if (st.xVals[mid] <= targetX) lo = mid;
        else hi = mid;
      }
      const idx = Math.abs(st.xVals[hi] - targetX) < Math.abs(st.xVals[lo] - targetX) ? hi : lo;
      if (idx !== st.hoverIdx) {
        st.hoverIdx = idx;
        drawLineChart(canvas, st.xVals, st.seriesList, st.yUnit, idx);
      }
    });
    canvas.addEventListener("mouseleave", () => {
      const st = chartStateMap.get(canvas);
      if (!st || st.hoverIdx === -1) return;
      st.hoverIdx = -1;
      drawLineChart(canvas, st.xVals, st.seriesList, st.yUnit, -1);
    });
  }
  chartStateMap.set(canvas, { xVals, seriesList, yUnit, padL, pw, xMin, xSpan, hoverIdx });
}

function fmtNum(v, digits = null) {
  if (typeof v !== "number" || !Number.isFinite(v)) return "—";
  if (digits !== null) return v.toLocaleString(undefined, { maximumFractionDigits: digits, minimumFractionDigits: digits });
  return v.toLocaleString();
}

function fmtInt(v) {
  if (typeof v !== "number" || !Number.isFinite(v)) return "—";
  return Math.round(v).toLocaleString();
}

const SVG_ICONS = {
  clock: `<circle cx="12" cy="12" r="9"/><polyline points="12 7 12 12 15.5 14"/>`,
  flame: `<path d="M12 3c.5 3.5-2.5 5.2-2.5 8.5a4.5 4.5 0 0 0 9 0c0-3-2-5.5-3.5-7.5-.3 1.5-1.2 2.4-2.2 2.5C13.2 5 12.6 3.7 12 3z"/>`,
  fuel: `<path d="M6 4h8a2 2 0 0 1 2 2v14H4V6a2 2 0 0 1 2-2z"/><path d="M16 9h2a2 2 0 0 1 2 2v5a2 2 0 0 1-2 2h-2"/><line x1="7" y1="9" x2="13" y2="9"/>`,
  altitude: `<circle cx="12" cy="16" r="5"/><path d="M12 3v6"/><polyline points="9 6 12 3 15 6"/>`,
  scale: `<path d="M12 3v18"/><path d="M5 7h14"/><path d="M7 7l-2.5 6h5L7 7z"/><path d="M17 7l-2.5 6h5L17 7z"/>`,
  speed: `<path d="M4.5 16.5a8.5 8.5 0 1 1 15 0"/><line x1="12" y1="13" x2="16.5" y2="8.5"/><circle cx="12" cy="13" r="1.5"/>`,
  agency: `<path d="M3 10l9-6 9 6"/><path d="M5 10v8M9 10v8M15 10v8M19 10v8M3 18h18"/>`,
  sat: `<rect x="9" y="9" width="6" height="6" rx="1"/><path d="M2 10h5v4H2zM17 10h5v4h-5zM12 15v5"/>`,
  rocket: `<path d="M12 2c3.5 2.5 5 6.5 5 11l-5 3-5-3c0-4.5 1.5-8.5 5-11z"/><circle cx="12" cy="9" r="1.5"/><path d="M7 13l-3 3 3 1M17 13l3 3-3 1"/>`,
  pin: `<path d="M12 21s-6-5.5-6-10a6 6 0 1 1 12 0c0 4.5-6 10-6 10z"/><circle cx="12" cy="11" r="2"/>`,
  calendar: `<rect x="3" y="5" width="18" height="16" rx="2"/><line x1="3" y1="10" x2="21" y2="10"/><line x1="8" y1="3" x2="8" y2="7"/><line x1="16" y1="3" x2="16" y2="7"/>`,
  orbit: `<circle cx="12" cy="12" r="3"/><ellipse cx="12" cy="12" rx="10" ry="4.5" transform="rotate(-25 12 12)"/>`,
  cpu: `<rect x="6" y="6" width="12" height="12" rx="2"/><rect x="9.5" y="9.5" width="5" height="5"/><path d="M9 2v4M15 2v4M9 18v4M15 18v4M2 9h4M2 15h4M18 9h4M18 15h4"/>`,
  chart: `<polyline points="3 17 9 11 13 15 21 7"/><polyline points="16 7 21 7 21 12"/>`,
  check: `<path d="M12 3l8 4v5c0 5-3.5 8-8 9-4.5-1-8-4-8-9V7l8-4z"/><polyline points="8.5 12.5 11 15 16 9.5"/>`,
  layers: `<polygon points="12 3 21 8 12 13 3 8 12 3"/><polyline points="3 12.5 12 17.5 21 12.5"/><polyline points="3 16.5 12 21.5 21 16.5"/>`,
  book: `<path d="M4 5.5A2.5 2.5 0 0 1 6.5 3H20v18H6.5A2.5 2.5 0 0 1 4 18.5z"/><line x1="8" y1="7" x2="16" y2="7"/><line x1="8" y1="11" x2="15" y2="11"/>`,
  branches: `<circle cx="6" cy="6" r="2.5"/><circle cx="18" cy="8" r="2.5"/><circle cx="6" cy="18" r="2.5"/><path d="M6 8.5v7M6 12c0-2 3-4 9.5-4"/>`,
};

function ico(name) {
  const body = SVG_ICONS[name] || "";
  return `<svg class="svg-ico" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.9" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${body}</svg>`;
}

const barChartStateMap = new WeakMap();

function drawBurnBarChart(canvas, maneuvers) {
  if (!canvas || !Array.isArray(maneuvers) || maneuvers.length === 0) return;
  const ctx = canvas.getContext("2d");
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = canvas.clientWidth || 640;
  const h = canvas.clientHeight || 170;
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, w, h);

  const padL = 48, padR = 16, padT = 22, padB = 34;
  const pw = Math.max(60, w - padL - padR);
  const ph = Math.max(40, h - padT - padB);

  const maxVal = Math.max(1, ...maneuvers.map((b) => Math.max(Number(b.dv_mag_ms) || 0, Number(b.gravity_loss_ms) || 0))) * 1.15;

  ctx.strokeStyle = "rgba(148, 163, 184, 0.14)";
  ctx.fillStyle = "#94a3b8";
  ctx.font = "10px JetBrains Mono, Consolas, monospace";
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const frac = i / 4;
    const y = padT + ph * (1 - frac);
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(w - padR, y);
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText(fmtAxisTick(maxVal * frac), padL - 5, y + 3);
  }
  ctx.textAlign = "left";

  // Legend
  ctx.fillStyle = "#f59e0b";
  ctx.fillRect(padL + 4, 5, 9, 6);
  ctx.fillStyle = "#cbd5e1";
  ctx.fillText("Δv (m/s)", padL + 17, 11);
  ctx.fillStyle = "#fb7185";
  ctx.fillRect(padL + 84, 5, 9, 6);
  ctx.fillStyle = "#cbd5e1";
  ctx.fillText("Gravity Loss (m/s)", padL + 97, 11);

  const count = maneuvers.length;
  const slotW = pw / count;
  const barW = Math.max(6, Math.min(34, slotW * 0.52));
  const glW = Math.max(3, Math.min(10, barW * 0.35));

  maneuvers.forEach((b, i) => {
    const dv = Math.max(0, Number(b.dv_mag_ms) || 0);
    const gl = Math.max(0, Number(b.gravity_loss_ms) || 0);
    const cx = padL + slotW * (i + 0.5);
    const bh = (dv / maxVal) * ph;
    const gh = (gl / maxVal) * ph;

    // Δv bar
    const x0 = cx - barW / 2;
    const y0 = padT + ph - bh;
    ctx.fillStyle = "rgba(245, 158, 11, 0.85)";
    ctx.fillRect(x0, y0, barW, bh);

    // Gravity loss overlay bar
    if (gh > 0.5) {
      ctx.fillStyle = "rgba(251, 113, 133, 0.9)";
      ctx.fillRect(x0 + barW - glW, padT + ph - gh, glW, gh);
    }

    // Top numeric label
    if (count <= 14) {
      ctx.fillStyle = "#fde68a";
      ctx.textAlign = "center";
      ctx.fillText(dv >= 100 ? Math.round(dv).toString() : dv.toFixed(1), cx, Math.max(padT + 9, y0 - 3));
    }

    // X label
    const shortLbl = localizeDataText(b.name || `#${i + 1}`).split(/[\s(（]/)[0].slice(0, count > 10 ? 5 : 9);
    ctx.fillStyle = "#94a3b8";
    ctx.textAlign = "center";
    ctx.fillText(shortLbl, cx, h - 10);
  });
  ctx.textAlign = "left";
  barChartStateMap.set(canvas, maneuvers);
}

function jumpToDossierEpoch(jd, branchId = null) {
  if (branchId && branchId !== state.activeBranchId) {
    state.activeBranchId = branchId;
    state.hiddenPhases.clear();
    state.dirty3D = true;
  }
  setPlaying(false);
  switchView("3d");
  const activeBranch = getActiveBranchData();
  const traj = activeBranch && activeBranch.trajectory;
  if (renderer && traj && Number.isFinite(jd)) {
    state.progress = jdToProgress(traj, jd);
    updateAtProgress();
  }
}

function buildPhaseStatsFallback(m) {
  const stats = new Map();
  const tr = m && m.trajectory;
  if (!tr || !Array.isArray(tr.phase_idx)) return stats;
  const pArr = tr.phase_idx;
  const rE = tr.r_earth_km || [];
  const rM = tr.r_moon_km || [];
  const mass = tr.mass_kg || [];
  for (let i = 0; i < pArr.length; i++) {
    const idx = pArr[i];
    let st = stats.get(idx);
    if (!st) {
      st = {
        min_r_earth_km: Infinity,
        max_r_earth_km: -Infinity,
        min_r_moon_km: Infinity,
        max_r_moon_km: -Infinity,
        mass_start_kg: mass[i],
        mass_end_kg: mass[i],
      };
      stats.set(idx, st);
    }
    if (Number.isFinite(rE[i])) {
      if (rE[i] < st.min_r_earth_km) st.min_r_earth_km = rE[i];
      if (rE[i] > st.max_r_earth_km) st.max_r_earth_km = rE[i];
    }
    if (Number.isFinite(rM[i])) {
      if (rM[i] < st.min_r_moon_km) st.min_r_moon_km = rM[i];
      if (rM[i] > st.max_r_moon_km) st.max_r_moon_km = rM[i];
    }
    if (Number.isFinite(mass[i])) {
      st.mass_end_kg = mass[i];
    }
  }
  return stats;
}

let validationEvidence = {};
let modelVariants = {};
let primaryAcceptance = {};
// Validation artefacts remain available for local engineering review only.
const localValidationMode = ["127.0.0.1", "localhost", "[::1]"].includes(window.location.hostname)
  && new URLSearchParams(window.location.search).get("internal_validation") === "1";

function renderPrimaryAcceptance(m) {
  const q = primaryAcceptance[m.mission_id];
  if (!q || q.full_life_accepted !== false) return "";
  const en = getLang() === "en";
  return '<div class="card" id="primary-acceptance" data-section="overview"><div class="card-title"><span class="card-title-left">' +
    (en ? "Full-lifecycle primary trajectory" : "全生命周期主轨验收") +
    '</span></div><p>' +
    (en ? "Full-lifecycle high-precision dynamics acceptance is pending. This is the existing primary trajectory; validated partial experiments are not published as alternative primary trajectories." : "全生命周期高精度动力学验收尚未通过。当前为既有主轨，已验证的局部试验不会作为并列正式轨迹发布。") +
    '</p></div>';
}

// Separate, explicitly scoped historical reconstruction variants. The primary
// trajectory is never silently replaced by a partial or reference-calibrated arc.
function renderModelVariants(m) {
  const variants = modelVariants[m.mission_id];
  if (!Array.isArray(variants) || !variants.length) return "";
  const en = getLang() === "en";
  const L = (zh, english) => en ? english : zh;
  const e = escapeHtml;
  const localized = (v, key) => v[key + (en ? "_en" : "_zh")] ?? v[key + (en ? "_zh" : "_en")] ?? "";
  const val = x => Array.isArray(x) ? x.map(e).join("; ") : e(x);
  const number = x => typeof x === "number" && Number.isFinite(x) ? e(x.toLocaleString(en ? "en-US" : "zh-CN", {maximumFractionDigits: 4})) : "—";
  const row = (label, value) => "<tr><th>" + e(label) + "</th><td>" + value + "</td></tr>";
  const safeLocalCsv = url => {
    if (typeof url !== "string") return "";
    const path = url.replace(/^\.\//, "");
    return /^data\/model_variants\/[A-Za-z0-9_/-]+(?:\.[A-Za-z0-9_-]+)*\.csv$/.test(path)
      && !path.split("/").some(s => !s || s === "." || s === "..") ? "./" + e(path) : "";
  };
  return '<div class="card" id="model-variants" data-section="overview"><div class="card-title"><span class="card-title-left">' +
    L("独立动力学重构变体", "Independent dynamics reconstruction variants") +
    '</span></div><p>' + L("以下为标明适用时段的独立重构结果，原主轨迹与验证基线保持不变；留出点残差不代表全程精度。", "These are separately scoped reconstructions. The primary trajectory and its validation baseline are unchanged. Holdout residuals do not establish whole-flight accuracy.") + '</p>' +
    variants.map(v => {
      const link = safeLocalCsv(v.trajectory_url);
      return "<details open><summary><strong>" + e(localized(v, "title") || v.id) + "</strong></summary><table class='kv-table'>" +
        row(L("实际覆盖时段", "Actual reconstruction span"), e(v.start_utc || "—") + " → " + e(v.end_utc || "—")) +
        row(L("留出参考点", "Held-out reference samples"), number(v.holdout_n)) +
        row(L("位置 RMSE 原模型→变体", "Position RMSE, baseline → variant"), number(v.baseline_pos_rmse_km) + " → " + number(v.pos_rmse_km) + " km") +
        row(L("速度 RMSE 原模型→变体", "Velocity RMSE, baseline → variant"), number(v.baseline_vel_rmse_ms) + " → " + number(v.vel_rmse_ms) + " m/s") +
        row(L("方法", "Method"), val(localized(v, "method"))) +
        row(L("验收依据", "Acceptance evidence"), val(localized(v, "criteria"))) +
        row(L("适用范围与限制", "Scope and limitations"), val(localized(v, "limits"))) +
        (v.summary_path ? row(L("仓库复算说明", "Repository reproducibility report"), "<code>" + e(v.summary_path) + "</code>") : "") +
        "</table>" +
        (link ? '<p><a href="' + link + '" download>' + L("下载独立变体轨迹 CSV", "Download independent variant trajectory CSV") + '</a></p>' : "") +
        "</details>";
    }).join("") + "</div>";
}

function renderQualityEvidence(m) {
  const q = validationEvidence[m.mission_id];
  const en = getLang() === "en";
  const L = (zh, english) => en ? english : zh;
  const e = escapeHtml;
  const title = L("验证证据与采样范围", "Validation evidence and sample coverage");
  const row = (label, val) => `<tr><th>${e(label)}</th><td>${val}</td></tr>`;
  const bounds = b => b ? `${e(b.start_utc)} → ${e(b.end_utc)} (${e(b.n_samples)} ${L("点","samples")})` : "—";
  const trajectory = m.trajectory || {};
  const fallback = trajectory.utc?.length ? {start_utc: trajectory.utc[0],
    end_utc: trajectory.utc[trajectory.utc.length-1], n_samples: trajectory.utc.length} : null;
  const grade = {A:L("A · 已按航天器原始缓存复算", "A · Recomputed from cached spacecraft ephemeris"),
    B:L("B · 旧报告有残差，本次未复算","B · Residuals in a legacy report; not rerun"),
    C:L("C · 有记录，无航天器残差","C · Documented, no spacecraft residuals"),
    D:L("D · 未匹配验证报告","D · No matched validation report")};
  const states = {explicit_no_comparison:L("报告明确未比对，或当时未找到航天器星历。","The report records no comparison or no available spacecraft ephemeris."),
    target_only:L("仅有目的天体星历，不是航天器飞行星历。","Destination-body vectors only; not spacecraft flight ephemerides."),
    unmapped:L("未匹配到机器可读的验证报告；不代表没有历史资料。","No machine-readable validation report matched. Historical sources may still exist."),
    no_overlap:L("没有足够的共同历元。","Insufficient overlapping epochs."),
    report_without_rmse:L("报告未给出成对的位置和速度 RMSE。","The report gives no paired position/velocity RMSE.")};
  const sections = (q?.arcs || []).map(a => {
    const measured = a.status === "compared" || a.status === "reported";
    const span = a.sample_start_jd_tdb != null ? `${a.sample_start_jd_tdb} → ${a.sample_end_jd_tdb} JD TDB`
      : a.sample_start_utc && a.sample_end_utc ? `${a.sample_start_utc} → ${a.sample_end_utc}` : L("未报告首末历元","Epoch bounds not reported");
    const note = a.status === "insufficient_overlap" ? L("无足够重叠采样", "Insufficient overlap")
      : L("未比对","Not compared") + (a.reason ? ": " + a.reason : "");
    return `<li><strong>${e(a.arc)}</strong>: ${measured
      ? `${e(span)}; ${a.n_samples != null ? e(a.n_samples) + " " + L("点","samples") + "; " : ""}RMSE ${e(a.pos_rmse_km)} km / ${e(a.vel_rmse_ms)} m/s`
      : e(note)}${a.center ? "; " + e(a.center) : ""}</li>`;
  }).join("");
  const b = Object.entries(q?.branches || {}).map(([id,v]) => `<li>${e(id)}: ${bounds(v)}</li>`).join("");
  return `<div class="card" id="validation-evidence" data-section="overview">
    <div class="card-title"><span class="card-title-left">${title}</span></div>
    <table class="kv-table">
      ${row(L("发射时间（任务元数据）","Launch time (mission metadata)"), e(m.launch_utc || "—"))}
      ${row(L("主轨迹实际采样首末","Primary trajectory: first and last sample"), bounds(fallback || q?.primary))}
      ${row(L("证据等级（不是精度评级）","Evidence grade (not an accuracy rating)"), q ? e(grade[q.grade] || "—") : L("未载入质量清单","Evidence index unavailable"))}
      ${q && states[q.state] ? row(L("比对状态","Comparison status"), e(states[q.state])) : ""}
      ${q ? row(L("网页资料","Web dossier sources"), e(q.web_references) + " " + L("条文献","references") + " / " + e(q.web_benchmarks) + " " + L("条历史基准","historical benchmarks")) : ""}
    </table>
    <p>${L("采样首末不代表中间连续覆盖。残差只适用于列出的样本或弧段，不代表全程达到精度要求；本清单未设验收阈值，也未认定独立留出验证。","Sample endpoints do not guarantee continuous coverage. Residuals describe only the reported samples or arcs. No acceptance threshold, independent holdout or whole-flight accuracy is asserted.")}</p>
    ${q?.report || b ? `<details><summary>${L("查看来源、弧段与分支","Sources, comparison arcs and branches")}</summary>
      ${q.report ? `<p>${L("仓库报告","Repository report")}: <code>${e(q.report)}</code></p>` : ""}
      ${q.source ? `<p>${e(q.source)}</p>` : ""}
      ${q.reference_relation === "same_series_arc_endpoints" ? `<p>${L("各段以同一 Horizons 序列的状态起算，统计段末误差；不是独立的全程验证。","Each arc starts from the same Horizons series. The residuals are endpoint errors, not an independent whole-flight test.")}</p>` : ""}
      ${q.reference_role === "spacecraft_fragment" ? `<p>${L("参考对象为 CONTOUR-A 残骸，不是完整航天器的全程轨迹。","The reference target is the CONTOUR-A fragment, not an intact spacecraft trajectory for the whole mission.")}</p>` : ""}
      ${sections ? `<ul>${sections}</ul>` : ""}
      ${b ? `<p>${L("分支采样首末","Branch sample bounds")}</p><ul>${b}</ul>` : ""}
    </details>` : ""}</div>`;
}

function renderDossier() {
  const m = state.missionData;
  if (!m) return;
  const el = document.getElementById("dossier-content");
  const sc = m.spacecraft || {};
  const met = m.metrics || {};
  const phases = Array.isArray(m.phases) ? m.phases : [];
  const phaseStatsFallback = buildPhaseStatsFallback(m);

  const lunarCoe = met.final_lunar_coe && met.final_lunar_coe.hp_km !== undefined
    ? `${met.final_lunar_coe.hp_km} × ${met.final_lunar_coe.ha_km} km (i=${met.final_lunar_coe.inc_deg}°, T=${met.final_lunar_coe.period_h}h)`
    : met.final_hp_moon_km !== undefined
    ? `${Number(met.final_hp_moon_km).toFixed(1)} × ${Number(met.final_ha_moon_km).toFixed(1)} km (i=${Number(met.final_inc_moon_deg).toFixed(2)}°)`
    : t("kpi_min_lunar_fallback", { v: fmtNum(met.min_lunar_alt_km) });

  const initMassKg = sc.initial_mass_kg ?? sc.wet_mass_kg;
  const massRows = [
    [t("kv_init_mass"), `${fmtNum(initMassKg)} kg`],
    [t("kv_dry_mass"), `${fmtNum(sc.dry_mass_kg)} kg`],
  ];
  if (sc.csm_lm_loi_mass_kg) massRows.push([t("kv_csm_lm_mass"), `${fmtNum(sc.csm_lm_loi_mass_kg)} kg`]);
  if (sc.csm_tei_mass_kg) massRows.push([t("kv_csm_tei_mass"), `${fmtNum(sc.csm_tei_mass_kg)} kg`]);
  massRows.push(
    [t("kv_main_prop"), localizeDataText(sc.engine_name) || "—"],
    [t("kv_thrust_isp"), `${fmtNum(sc.main_thrust_n)} N / ${sc.isp_s ?? "—"} s`]
  );
  if (sc.tcm_thrust_n) {
    massRows.push([t("kv_tcm_prop"), `${fmtNum(sc.tcm_thrust_n)} N / ${sc.tcm_isp_s ?? "—"} s`]);
  }
  if (typeof sc.main_thrust_n === "number" && typeof initMassKg === "number" && initMassKg > 0) {
    const a0 = sc.main_thrust_n / initMassKg;
    const ve = typeof sc.isp_s === "number" ? sc.isp_s * 9.80665 : null;
    massRows.push([
      t("kv_init_accel"),
      `${a0.toFixed(3)} m/s² (${(a0 / 9.80665).toFixed(4)} g)${ve ? ` / ${Math.round(ve).toLocaleString()} m/s` : ""}`,
    ]);
  }
  if (typeof sc.area_m2 === "number" && typeof initMassKg === "number" && initMassKg > 0) {
    const amr = sc.area_m2 / initMassKg;
    massRows.push([t("kv_area_amr"), `${sc.area_m2.toFixed(1)} m² / ${amr.toFixed(5)} m²/kg`]);
  }
  massRows.push([t("kv_cr_cd"), `${sc.cr ?? "—"} / ${sc.cd ?? "—"}${t("kv_cr_cd_note")}`]);

  // Derived mission-level engineering stats from true HPOP outputs
  const maneuvers = Array.isArray(m.maneuvers) ? m.maneuvers : [];
  const totalBurnDur = maneuvers.reduce((acc, b) => acc + (Number(b.burn_duration_s) || 0), 0);
  const totalGravLoss = maneuvers.reduce((acc, b) => acc + (Number(b.gravity_loss_ms) || 0), 0);
  const tr = m.trajectory || {};
  const primaryVArr = ((isMarsMission(m) || isOuterMission(m) || isInnerMission(m) || isSolarHelioMission(m) || isSmallBodyMission(m)) && tr.v_helio ? tr.v_helio : tr.v_eme2000) || [];
  let maxPrimaryV = 0;
  for (let i = 0; i < primaryVArr.length; i++) {
    const v = primaryVArr[i];
    const spd = Math.hypot(v[0], v[1], v[2]);
    if (spd > maxPrimaryV) maxPrimaryV = spd;
  }
  const initMass = Number(met.mass_initial_kg ?? sc.initial_mass_kg) || 0;
  const dryMass = Number(sc.dry_mass_kg) || 0;
  const propUsed = Number(met.propellant_used_kg) || 0;
  const finalMass = Number(met.mass_final_kg) || Math.max(0, initMass - propUsed);
  const propFracPct = initMass > 0 ? ((propUsed / initMass) * 100).toFixed(1) : "0.0";
  const marginKg = finalMass - dryMass;

  // Mass budget bar segments
  const mbSegs = [];
  if (initMass > 0) {
    const stagedKg = Math.max(0, initMass - propUsed - finalMass);
    const effectiveDry = Math.min(dryMass, finalMass);
    const residualProp = Math.max(0, finalMass - effectiveDry);
    if (effectiveDry > 0.5) mbSegs.push({ label: t("mb_dry"), kg: effectiveDry, color: "#38bdf8" });
    if (residualProp > 0.5) mbSegs.push({ label: t("mb_margin"), kg: residualProp, color: "#34d399" });
    if (propUsed > 0.5) mbSegs.push({ label: t("mb_prop"), kg: propUsed, color: "#f59e0b" });
    if (stagedKg > 1.0) mbSegs.push({ label: t("mb_staged"), kg: stagedKg, color: "#818cf8" });
  }
  const mbTotal = mbSegs.reduce((s, x) => s + x.kg, 0) || 1;
  const massBudgetHtml = mbSegs.length
    ? `
      <div class="mass-budget">
        <div class="mass-budget-label">${t("mass_budget_title")}</div>
        <div class="stacked-bar">
          ${mbSegs
            .map((s) => `<div class="stacked-seg" style="width:${((s.kg / mbTotal) * 100).toFixed(2)}%;background:${s.color}" title="${s.label}: ${fmtNum(s.kg, 1)} kg (${((s.kg / mbTotal) * 100).toFixed(1)}%)"></div>`)
            .join("")}
        </div>
        <div class="stacked-legend">
          ${mbSegs
            .map((s) => `<span class="stacked-legend-item"><span class="stacked-dot" style="background:${s.color}"></span>${s.label} <strong class="mono">${fmtNum(s.kg, 0)} kg</strong> (${((s.kg / mbTotal) * 100).toFixed(1)}%)</span>`)
            .join("")}
        </div>
      </div>`
    : "";

  const totalPhaseHours = phases.reduce((acc, p) => acc + (Number(p.duration_h) || 0), 0) || 1;
  const phaseTimelineHtml = phases.length
    ? `
      <div style="margin-bottom:14px;">
        <div class="mass-budget-label">${t("phase_timeline_title")}</div>
        <div class="stacked-bar" style="height:13px;">
          ${phases
            .map((p, idx) => {
              const pct = Math.max(1.2, ((Number(p.duration_h) || 0) / totalPhaseHours) * 100);
              const name = pick(p, "name_cn", "name_en");
              const durTxt = p.duration_h >= 24 ? `${(p.duration_h / 24).toFixed(1)} d` : `${Number(p.duration_h || 0).toFixed(1)} h`;
              return `<div class="stacked-seg clickable" data-jump-phase="${idx}" style="width:${pct.toFixed(2)}%;background:${safeCssColor(p.color)}" title="${escapeHtml(name)} · ${escapeHtml(durTxt)}"></div>`;
            })
            .join("")}
        </div>
      </div>`
    : "";

  const branchesList = Array.isArray(m.branches) && m.branches.length > 1 ? m.branches : [];
  const branchesCardHtml = branchesList.length
    ? `
    <div class="card" data-section="overview">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("branches")}</span>${t("card_branches", { n: branchesList.length })}</span></div>
      <div class="branch-grid">
        ${branchesList
          .map((b) => {
            const bPhases = b.is_primary ? phases.length : (b.phases?.length || 0);
            const bBurns = b.is_primary ? maneuvers.length : (b.maneuvers?.length || 0);
            const bTof = b.is_primary ? met.tof_days : b.tof_days;
            return `
            <div class="branch-card">
              <div class="branch-card-left">
                <span class="branch-dot" style="background:${safeCssColor(b.color, "#38bdf8")}"></span>
                <div style="min-width:0;">
                  <div class="branch-name">${escapeHtml(getBranchDisplayName(m, b))} <span class="badge ${b.is_primary ? "badge-cyan" : "badge-emerald"}" style="padding:1px 6px;font-size:10px;margin-left:4px;">${b.is_primary ? t("branch_primary_tag") : t("branch_sub_tag")}</span></div>
                  <div class="branch-meta">${typeof bTof === "number" ? bTof.toFixed(2) + " d" : "—"} · ${bPhases} ${t("unit_phases")} · ${bBurns} burns</div>
                </div>
              </div>
              <button type="button" class="jump-3d-btn" data-jump-branch="${escapeHtml(b.branch_id)}">${t("branch_view_3d")}</button>
            </div>`;
          })
          .join("")}
      </div>
    </div>`
    : "";

  const scImg = m.spacecraft_image || {};
  const isEn = getLang() === "en";
  const innerMode = isInnerMission(m);
  const mercMode = isMercuryMission(m);
  const venMode = isVenusMission(m);
  const marsMode = isMarsMission(m);
  const solarHelioMode = isSolarHelioMission(m);
  const smallBodyMode = isSmallBodyMission(m);
  const outerMode = isOuterMission(m);
  const helioDeepMode = outerMode || solarHelioMode || smallBodyMode;
  const finalDistAu = met.final_dist_au ?? (tr.r_sun_km && tr.r_sun_km.length ? tr.r_sun_km[tr.r_sun_km.length - 1] / AU_KM : null);
  const scoped = met.metric_scope === "primary_trajectory";
  const allSpan = met.all_branch_coverage?.span_days;
  const extension = met.mission_with_extension;
  const heroPrimary = isEn ? m.name_en : m.name_cn;
  const heroSecondary = isEn ? "" : m.name_en;
  const scTag = isEn ? (scImg.tag_en || t("sc_img_tag_default")) : (scImg.tag_cn || t("sc_img_tag_default"));
  const scCapMain = isEn ? (scImg.caption_en || scImg.caption_cn) : (scImg.caption_cn || scImg.caption_en);
  const scCapSub = isEn ? "" : (scImg.caption_en || "");
  const scCreditText = localizeDataText(scImg.credit);
  const marsOrbitSub =
    met.science_orbit_label && !met.science_orbit_label.startsWith("0 × 0")
      ? met.science_orbit_label
      : met.science_orbit_label && met.science_orbit_label.startsWith("0 × 0")
      ? t("mars_edl_label")
      : t("kpi_mars_sci_fallback");
  const trajStartUtc = tr.utc && tr.utc.length ? tr.utc[0].slice(0, 10) : "—";
  const trajEndUtc = tr.utc && tr.utc.length ? tr.utc[tr.utc.length - 1].slice(0, 10) : "—";
  const trajPts = tr.jd ? tr.jd.length : 0;

  const creditHtml = scImg.source_url
    ? `<a class="sc-cap-credit" href="${safeHref(scImg.source_url)}" target="_blank" rel="noopener noreferrer">${escapeHtml(scCreditText)} ↗</a>`
    : `<span class="sc-cap-credit">${escapeHtml(scCreditText)}</span>`;

  el.innerHTML = `
    <div class="dossier-hero">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${escapeHtml(heroPrimary)}${heroSecondary ? `<span class="hero-en">${escapeHtml(heroSecondary)}</span>` : ""}</h1>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <span class="badge ${m.converged ? "badge-emerald" : "badge-amber"}">${m.converged ? t("dossier_pass") : t("dossier_check")}</span>
          <button id="btn-back-3d" class="link-btn">${t("dossier_back_3d")}</button>
        </div>
      </div>
      <div class="hero-body">
        <div class="hero-info">
          <div class="hero-meta-row">
            ${[m.country, m.agency].filter(Boolean).length ? `<span class="meta-chip">${ico("agency")}${t("meta_agency")}<strong>${escapeHtml([m.country, m.agency].filter(Boolean).map((x) => localizeDataText(x)).join(" · "))}</strong></span>` : ""}
            ${m.cospar_id ? `<span class="meta-chip">${ico("sat")}COSPAR <strong class="mono">${escapeHtml(m.cospar_id)}</strong></span>` : ""}
            ${m.launch_vehicle ? `<span class="meta-chip">${ico("rocket")}${t("meta_lv")}<strong>${escapeHtml(localizeDataText(m.launch_vehicle))}</strong></span>` : ""}
            ${m.launch_site ? `<span class="meta-chip">${ico("pin")}${t("meta_site")}<strong>${escapeHtml(localizeDataText(m.launch_site))}</strong></span>` : ""}
            <span class="meta-chip">${ico("calendar")}${t("meta_launch")}<strong class="mono">${escapeHtml(m.launch_utc)}</strong></span>
            ${m.trajectory_start_utc && m.trajectory_end_utc ? `<span class="meta-chip">${isEn ? "Primary trajectory (UTC)" : "主轨迹覆盖（UTC）"} <strong class="mono">${escapeHtml(m.trajectory_start_utc.slice(0, 10))} → ${escapeHtml(m.trajectory_end_utc.slice(0, 10))}</strong></span>` : ""}
            <span class="meta-chip">${ico("orbit")}${t("meta_orbit_type")}<strong>${escapeHtml(pick(m, "orbit_type_cn", "orbit_type_en"))}</strong></span>
          </div>
          <p class="hero-desc">${escapeHtml(localizeDescription(m))}</p>
        </div>
        ${scImg.url ? `<figure class="spacecraft-figure-card">
          <div class="spacecraft-img-wrap" id="dossier-sc-img-wrap" title="${escapeHtml(t("sc_zoom_title"))}">
            <img class="spacecraft-img" src="${escapeHtml(scImg.url)}" alt="${escapeHtml(scCapMain)}" loading="eager" onerror="this.style.display='none'" />
            <span class="sc-img-tag">${escapeHtml(scTag)}</span>
            <button type="button" class="sc-zoom-btn" id="btn-sc-zoom">${t("sc_zoom_btn")}</button>
          </div>
          <figcaption class="spacecraft-caption">
            <div class="sc-cap-cn">${escapeHtml(scCapMain)}</div>
            <div class="sc-cap-meta">
              <span>${escapeHtml(scCapSub)}</span>
              ${creditHtml}
            </div>
          </figcaption>
        </figure>` : ""}
      </div>
    </div>

    <nav class="record-nav" aria-label="${t("tab_dossier")}"></nav>
    <div class="kpi-grid" data-section="overview">
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_tof")}</div>
          <span class="kpi-icon">${ico("clock")}</span>
        </div>
        <div class="kpi-val">${typeof met.tof_days === "number" ? met.tof_days.toFixed(2) : "—"} d</div>
        <div class="kpi-sub">${scoped ? `${isEn ? "Primary trajectory · all branches span" : "主轨迹时长 · 全部分支首末跨度"} ${fmtNum(allSpan, 2)} d` : t("kpi_tof_sub", { n: phases.length })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_dv")}</div>
          <span class="kpi-icon amber">${ico("flame")}</span>
        </div>
        <div class="kpi-val">${fmtNum(met.total_dv_ms)} m/s</div>
        <div class="kpi-sub">${scoped ? `${isEn ? "Primary: carrier" : "主轨迹：运载器"} ${fmtNum(met.carrier_dv_ms, 1)} + ${isEn ? "spacecraft" : "航天器"} ${fmtNum(met.spacecraft_dv_ms, 1)} m/s${extension ? ` · ${isEn ? "incl. extension" : "含拓展总计"} ${fmtNum(extension.total_dv_ms, 1)} m/s` : ""}` : totalGravLoss > 0 ? t("kpi_gloss_sub", { g: fmtNum(totalGravLoss, 1) }) : t("kpi_dv_sub", { v: fmtNum(met.spacecraft_dv_ms) })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_prop")}</div>
          <span class="kpi-icon rose">${ico("fuel")}</span>
        </div>
        <div class="kpi-val">${fmtNum(met.propellant_used_kg)} kg</div>
        <div class="kpi-sub">${scoped ? `${isEn ? "Primary burns only · other net mass loss" : "仅主器机动耗油 · 其余净减重"} ${fmtNum(met.net_nonpropulsive_mass_change_kg, 1)} kg${extension ? ` · ${isEn ? "propellant incl. extension" : "含拓展耗油"} ${fmtNum(extension.propellant_used_kg, 1)} kg` : ""}` : t("kpi_prop_frac", { pct: propFracPct })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${helioDeepMode ? t("kpi_outer_dist") : marsMode ? t("kpi_min_alt_mars") : mercMode ? t("kpi_min_alt_mercury") : venMode ? t("kpi_min_alt_venus") : t("kpi_min_alt_lunar")}</div>
          <span class="kpi-icon emerald">${ico("altitude")}</span>
        </div>
        <div class="kpi-val">${helioDeepMode ? `${fmtNum(finalDistAu, 2)} AU` : `${fmtNum(marsMode ? met.min_mars_alt_km : mercMode ? met.min_mercury_alt_km : venMode ? met.min_venus_alt_km : met.min_lunar_alt_km)} km`}</div>
        <div class="kpi-sub">${helioDeepMode ? escapeHtml(localizeDataText(met.science_orbit_label || (met.min_sun_au ? `min Sun ${fmtNum(met.min_sun_au, 3)} AU` : ""))) : innerMode ? escapeHtml(localizeDataText(met.science_orbit_label || (met.min_sun_au ? `min Sun ${fmtNum(met.min_sun_au, 3)} AU` : ""))) : marsMode ? escapeHtml(localizeDataText(marsOrbitSub)) : escapeHtml(lunarCoe)}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_final_mass")}</div>
          <span class="kpi-icon indigo">${ico("scale")}</span>
        </div>
        <div class="kpi-val">${fmtNum(finalMass, 1)} kg</div>
        <div class="kpi-sub">${marginKg >= 0 ? t("kpi_margin_sub", { v: fmtNum(marginKg, 1) }) : t("kpi_dry_ref_sub", { v: fmtNum(dryMass) })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_peak_vel")}</div>
          <span class="kpi-icon">${ico("speed")}</span>
        </div>
        <div class="kpi-val">${maxPrimaryV > 0 ? maxPrimaryV.toFixed(2) : "—"} km/s</div>
        <div class="kpi-sub">${t("kpi_burn_summary", { n: maneuvers.length, dur: Math.round(totalBurnDur).toLocaleString() })}</div>
      </div>
    </div>

    <div class="two-col" data-section="overview">
      <div class="card">
        <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("sat")}</span>${t("card_sc_params")}</span></div>
        <table class="kv-table">
          ${massRows.map(([k, v]) => `<tr><th>${escapeHtml(k)}</th><td>${escapeHtml(v)}</td></tr>`).join("")}
        </table>
        ${massBudgetHtml}
      </div>

      <div class="card">
        <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("cpu")}</span>${t("card_hpop")}</span></div>
        <table class="kv-table">
          <tr><th>${t("hpop_ephem")}</th><td>${escapeHtml(localizeDataText(m.hpop_model.ephemeris))}</td></tr>
          <tr><th>${t("hpop_earth_g")}</th><td>${escapeHtml(localizeDataText(m.hpop_model.earth_gravity))}</td></tr>
          <tr><th>${marsMode ? t("hpop_mars_g") : mercMode ? t("hpop_mercury_g") : venMode ? t("hpop_venus_g") : t("hpop_moon_g")}</th><td>${escapeHtml(localizeDataText(marsMode ? (m.hpop_model.mars_gravity || "GMM-3 8×8") : mercMode ? (m.hpop_model.mercury_gravity || "HgM005 J2") : venMode ? (m.hpop_model.venus_gravity || "MGNP180U J2") : (m.hpop_model.moon_gravity || "—")))}</td></tr>
          <tr><th>${t("hpop_third")}</th><td>${escapeHtml(localizeDataText(m.hpop_model.third_bodies))}</td></tr>
          <tr><th>${t("hpop_nongrav")}</th><td>${escapeHtml(localizeDataText(m.hpop_model.non_gravitational))}</td></tr>
          <tr><th>${t("hpop_integ")}</th><td>${escapeHtml(localizeDataText(m.hpop_model.integrator))}</td></tr>
          <tr><th>${t("kv_burn_totals")}</th><td>${Math.round(totalBurnDur).toLocaleString()} s / ${totalGravLoss.toFixed(1)} m/s</td></tr>
          <tr><th>${t("kv_traj_span")}</th><td>${escapeHtml(trajStartUtc)} → ${escapeHtml(trajEndUtc)} (${trajPts.toLocaleString()} pts)</td></tr>
        </table>
      </div>
    </div>

    ${renderQualityEvidence(m)}
    ${renderPrimaryAcceptance(m)}
    ${localValidationMode ? renderModelVariants(m) : ""}
    ${branchesCardHtml}

    <div class="card" data-section="overview">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("chart")}</span>${t("card_charts")}</span></div>
      <div class="charts-grid">
        <div class="chart-box">
          <div class="chart-title">${helioDeepMode ? t("chart_dist_outer") : marsMode ? t("chart_dist_mars") : mercMode ? t("chart_dist_mercury") : venMode ? t("chart_dist_venus") : t("chart_dist_lunar")}</div>
          <canvas id="chart-dist" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${helioDeepMode ? t("chart_vel_outer") : marsMode ? t("chart_vel_mars") : mercMode ? t("chart_vel_mercury") : venMode ? t("chart_vel_venus") : t("chart_vel_lunar")}</div>
          <canvas id="chart-vel" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${helioDeepMode ? t("chart_alt_outer") : marsMode ? t("chart_alt_mars") : mercMode ? t("chart_alt_mercury") : venMode ? t("chart_alt_venus") : t("chart_alt_lunar")}</div>
          <canvas id="chart-alt" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${t("chart_mass")}</div>
          <canvas id="chart-mass" class="chart-canvas"></canvas>
        </div>
        ${maneuvers.length > 0 ? `
        <div class="chart-box chart-wide">
          <div class="chart-title">${t("chart_dv_bar")}</div>
          <canvas id="chart-dv-bar" class="chart-canvas"></canvas>
        </div>` : ""}
      </div>
    </div>

    <div class="card" data-section="validation">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("check")}</span>${t("card_benchmarks")}</span></div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead><tr><th>${t("th_metric")}</th><th>${t("th_hist")}</th><th>${t("th_recon")}</th></tr></thead>
          <tbody>
            ${m.benchmarks
              .map((b) => `<tr><td><strong>${escapeHtml(localizeDataText(pick(b, "metric", "metric_en", b.metric)))}</strong></td><td class="mono">${escapeHtml(localizeDataText(b.historical))}</td><td class="mono" style="color:var(--emerald)">${escapeHtml(localizeDataText(b.reconstructed))}</td></tr>`)
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card" data-section="flight">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("flame")}</span>${t("card_maneuvers", { n: maneuvers.length })}</span></div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>#</th><th>${t("th_mv_name")}</th><th>${t("th_mv_engine")}</th><th>${t("th_mv_utc")}</th><th>${t("th_mv_dur")}</th><th>${t("th_mv_dv")}</th><th>${t("th_mv_gloss")}</th><th>${t("th_mv_prop")}</th><th>${t("th_action")}</th>
            </tr>
          </thead>
          <tbody>
            ${
              maneuvers.length > 0
                ? maneuvers
                    .map(
                      (b, i) => `
                <tr>
                  <td class="mono">${i + 1}</td>
                  <td><strong>${escapeHtml(localizeDataText(b.name))}</strong></td>
                  <td>${escapeHtml(localizeDataText(b.engine_name))}</td>
                  <td class="mono">${escapeHtml(b.ignition_utc)}</td>
                  <td class="mono">${escapeHtml(b.burn_duration_s)}</td>
                  <td class="mono" style="color:var(--amber)">${escapeHtml(b.dv_mag_ms)}</td>
                  <td class="mono">${escapeHtml(b.gravity_loss_ms)}</td>
                  <td class="mono">${escapeHtml(b.propellant_used_kg)}</td>
                  <td><button type="button" class="jump-3d-btn" data-jump-jd="${escapeHtml(b.jd)}">${t("btn_jump_3d")}</button></td>
                </tr>`
                    )
                    .join("")
                : `<tr><td colspan="9" style="text-align:center;color:var(--text-2);">${t("mv_empty")}</td></tr>`
            }
          </tbody>
        </table>
      </div>
    </div>

    <div class="card" data-section="flight">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("layers")}</span>${t("card_phases", { n: phases.length })}</span></div>
      ${phaseTimelineHtml}
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>${t("th_ph_name")}</th><th>${t("th_ph_start")}</th><th>${t("th_ph_end")}</th><th>${t("th_ph_dur")}</th><th>${t("th_ph_rearth")}</th><th>${helioDeepMode ? t("th_ph_rsun") : marsMode ? t("th_ph_rmars") : mercMode ? t("th_ph_rmercury") : venMode ? t("th_ph_rvenus") : t("th_ph_rmoon")}</th><th>${t("th_ph_mass")}</th><th>${t("th_action")}</th>
            </tr>
          </thead>
          <tbody>
            ${phases
              .map((p, idx) => {
                const fb = phaseStatsFallback.get(p.index !== undefined ? p.index : idx) || {};
                const minE = p.min_r_earth_km ?? fb.min_r_earth_km;
                const maxE = p.max_r_earth_km ?? fb.max_r_earth_km;
                const minM = helioDeepMode ? p.min_r_sun_au : marsMode ? (p.min_r_mars_km ?? p.min_r_moon_km ?? fb.min_r_moon_km) : mercMode ? (p.min_r_mercury_km ?? p.min_r_target_km ?? p.min_r_moon_km ?? fb.min_r_moon_km) : venMode ? (p.min_r_venus_km ?? p.min_r_target_km ?? p.min_r_moon_km ?? fb.min_r_moon_km) : (p.min_r_moon_km ?? fb.min_r_moon_km);
                const maxM = helioDeepMode ? p.max_r_sun_au : marsMode ? (p.max_r_mars_km ?? p.max_r_moon_km ?? fb.max_r_moon_km) : mercMode ? (p.max_r_mercury_km ?? p.max_r_target_km ?? p.max_r_moon_km ?? fb.max_r_moon_km) : venMode ? (p.max_r_venus_km ?? p.max_r_target_km ?? p.max_r_moon_km ?? fb.max_r_moon_km) : (p.max_r_moon_km ?? fb.max_r_moon_km);
                const m0 = p.mass_start_kg ?? fb.mass_start_kg;
                const m1 = p.mass_end_kg ?? fb.mass_end_kg;
                const dur = typeof p.duration_h === "number" ? p.duration_h.toFixed(2) : "—";
                return `
              <tr>
                <td><span class="phase-swatch" style="display:inline-block;margin-right:6px;background:${safeCssColor(p.color)}"></span><strong>${escapeHtml(pick(p, "name_cn", "name_en"))}</strong></td>
                <td class="mono">${escapeHtml((p.start_utc || "").slice(0, 19))}Z</td>
                <td class="mono">${escapeHtml((p.end_utc || "").slice(0, 19))}Z</td>
                <td class="mono">${dur}</td>
                <td class="mono">${fmtInt(minE)} ~ ${fmtInt(maxE)}</td>
                <td class="mono">${helioDeepMode ? `${fmtNum(minM, 2)} ~ ${fmtNum(maxM, 2)}` : `${fmtInt(minM)} ~ ${fmtInt(maxM)}`}</td>
                <td class="mono">${fmtNum(m0)} → ${fmtNum(m1)}</td>
                <td><button type="button" class="jump-3d-btn" data-jump-phase="${idx}">${t("btn_jump_3d")}</button></td>
              </tr>`;
              })
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card" data-section="references">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("book")}</span>${t("card_refs")}</span></div>
      <ul class="ref-list">
        ${m.references.map((r) => `<li>${ico("book")} <a href="${safeHref(r.url)}" target="_blank" rel="noopener noreferrer">${escapeHtml(localizeDataText(r.title))}</a></li>`).join("")}
      </ul>
    </div>
  `;

  bindDossierSections(el, onResize);
  document.getElementById("btn-back-3d").addEventListener("click", () => switchView("3d"));

  const scImgWrap = document.getElementById("dossier-sc-img-wrap");
  if (scImgWrap) {
    scImgWrap.addEventListener("click", () => openSpacecraftLightbox(scImg));
  }

  // Bind 3D jump buttons for branches, maneuvers, and phases
  el.querySelectorAll("[data-jump-branch]").forEach((btn) => {
    btn.addEventListener("click", () => {
      jumpToDossierEpoch(NaN, btn.dataset.jumpBranch);
    });
  });
  el.querySelectorAll("[data-jump-jd]").forEach((btn) => {
    btn.addEventListener("click", () => {
      jumpToDossierEpoch(Number(btn.dataset.jumpJd), "primary");
    });
  });
  el.querySelectorAll("[data-jump-phase]").forEach((btn) => {
    btn.addEventListener("click", () => {
      const idx = Number(btn.dataset.jumpPhase);
      const firstI = tr.phase_idx ? tr.phase_idx.indexOf(idx) : -1;
      const targetJd = firstI >= 0 && tr.jd ? tr.jd[firstI] : NaN;
      jumpToDossierEpoch(targetJd, "primary");
    });
  });

  const viewDossierEl = document.getElementById("view-dossier");
  if (viewDossierEl) viewDossierEl.scrollTop = 0;

  // Draw 2D engineering charts after DOM paints
  requestAnimationFrame(() => {
    if (state.activeView !== "dossier" || state.missionData !== m) return;
    const tDays = tr.jd.map((j) => j - tr.jd[0]);
    const vEci = ((marsMode || helioDeepMode || innerMode) && tr.v_helio ? tr.v_helio : tr.v_eme2000).map((v) => Math.hypot(v[0], v[1], v[2]));
    const vLci = (innerMode && tr.v_target ? tr.v_target : marsMode && tr.v_mci ? tr.v_mci : (tr.v_lci || tr.v_target || tr.v_eme2000)).map((v) => Math.hypot(v[0], v[1], v[2]));

    const cDist = document.getElementById("chart-dist");
    const cVel = document.getElementById("chart-vel");
    const cAlt = document.getElementById("chart-alt");
    const cMass = document.getElementById("chart-mass");
    const cDvBar = document.getElementById("chart-dv-bar");
    if (cDist) {
      if (helioDeepMode && tr.r_sun_km) {
        const rSunAu = tr.r_sun_km.map((v) => v / AU_KM);
        drawLineChart(cDist, tDays, [
          { label: "r_Sun", color: "#38bdf8", data: rSunAu, unit: "AU" },
        ], "AU");
      } else if (innerMode && (mercMode ? tr.r_mercury_km : tr.r_venus_km)) {
        const rTgtArr = mercMode ? tr.r_mercury_km : tr.r_venus_km;
        const rSunAu = (tr.r_sun_km || tr.r_earth_km).map((v) => v / AU_KM);
        drawLineChart(cDist, tDays, [
          { label: mercMode ? "r_Mercury" : "r_Venus", color: mercMode ? "#d6d3d1" : "#facc15", data: rTgtArr, unit: "km", axis: "left" },
          { label: "r_Sun", color: "#38bdf8", data: rSunAu, unit: "AU", axis: "right" },
        ], "km");
      } else if (marsMode && tr.r_mars_km) {
        const rSunAu = (tr.r_sun_km || tr.r_earth_km).map((v) => v / AU_KM);
        drawLineChart(cDist, tDays, [
          { label: "r_Mars", color: "#f97316", data: tr.r_mars_km, unit: "km", axis: "left" },
          { label: "r_Sun", color: "#38bdf8", data: rSunAu, unit: "AU", axis: "right" },
        ], "km");
      } else {
        drawLineChart(cDist, tDays, [
          { label: "r_Earth", color: "#38bdf8", data: tr.r_earth_km },
          { label: "r_Moon", color: "#f59e0b", data: tr.r_moon_km },
        ], "km");
      }
    }
    if (cVel) {
      if (helioDeepMode) {
        drawLineChart(cVel, tDays, [
          { label: "v_HELIO", color: "#34d399", data: vEci },
        ], "km/s");
      } else {
        drawLineChart(cVel, tDays, [
          { label: (marsMode || innerMode) ? "v_HELIO" : "v_ECI", color: "#34d399", data: vEci },
          { label: mercMode ? "v_MeCI" : venMode ? "v_VCI" : marsMode ? "v_MCI" : "v_LCI", color: "#a78bfa", data: vLci },
        ], "km/s");
      }
    }
    if (cAlt) {
      if (helioDeepMode && tr.r_jupiter_km) {
        const minGiantAu = tr.r_jupiter_km.map((rj, idx) =>
          Math.min(rj, tr.r_saturn_km[idx], tr.r_uranus_km[idx], tr.r_neptune_km[idx]) / AU_KM
        );
        drawLineChart(cAlt, tDays, [
          { label: "r_NearestGiant", color: "#f59e0b", data: minGiantAu },
        ], "AU");
      } else if (innerMode && (mercMode ? tr.r_mercury_km : tr.r_venus_km)) {
        const rTgtArr = mercMode ? tr.r_mercury_km : tr.r_venus_km;
        const rBody = mercMode ? R_MERCURY_KM : R_VENUS_KM;
        const hTgt = rTgtArr.map((r) => Math.max(0, r - rBody));
        drawLineChart(cAlt, tDays, [
          { label: mercMode ? "h_Mercury" : "h_Venus", color: mercMode ? "#d6d3d1" : "#facc15", data: hTgt },
        ], "km");
      } else if (marsMode && tr.r_mars_km) {
        const hMars = tr.r_mars_km.map((r) => Math.max(0, r - R_MARS_KM));
        drawLineChart(cAlt, tDays, [
          { label: "h_Mars", color: "#f97316", data: hMars },
        ], "km");
      } else {
        const hMoon = tr.r_moon_km.map((r) => Math.max(0, r - R_MOON_KM));
        drawLineChart(cAlt, tDays, [
          { label: "h_Moon", color: "#38bdf8", data: hMoon },
        ], "km");
      }
    }
    if (cMass) {
      drawLineChart(cMass, tDays, [
        { label: "Mass", color: "#fb7185", data: tr.mass_kg },
      ], "kg");
    }
    if (cDvBar && maneuvers.length > 0) {
      drawBurnBarChart(cDvBar, maneuvers);
    }
  });
}

let lastFocusedBeforeModal = null;

function openSpacecraftLightbox(scImg) {
  const modal = document.getElementById("sc-lightbox");
  const img = document.getElementById("sc-lightbox-img");
  const capCn = document.getElementById("sc-lightbox-cap-cn");
  const capEn = document.getElementById("sc-lightbox-cap-en");
  const creditEl = document.getElementById("sc-lightbox-credit");
  if (!modal || !img) return;
  lastFocusedBeforeModal = document.activeElement instanceof HTMLElement ? document.activeElement : null;
  const isEn = getLang() === "en";
  const mainCap = isEn ? (scImg.caption_en || scImg.caption_cn || "") : (scImg.caption_cn || scImg.caption_en || "");
  const subCap = isEn ? "" : (scImg.caption_en || "");
  const creditTxt = localizeDataText(scImg.credit || "");
  img.src = scImg.url;
  img.alt = mainCap;
  capCn.textContent = mainCap;
  capEn.textContent = subCap;
  if (scImg.source_url) {
    creditEl.innerHTML = `<a href="${safeHref(scImg.source_url)}" target="_blank" rel="noopener noreferrer">${escapeHtml(creditTxt)} ↗</a>`;
  } else {
    creditEl.textContent = creditTxt;
  }
  modal.classList.remove("hidden");
  modal.setAttribute("aria-hidden", "false");
  document.getElementById("sc-lightbox-close")?.focus();
}

function closeSpacecraftLightbox() {
  const modal = document.getElementById("sc-lightbox");
  if (!modal || modal.classList.contains("hidden")) return;
  modal.classList.add("hidden");
  modal.setAttribute("aria-hidden", "true");
  if (lastFocusedBeforeModal && typeof lastFocusedBeforeModal.focus === "function") {
    lastFocusedBeforeModal.focus();
    lastFocusedBeforeModal = null;
  }
}

function closeShortcutsModal() {
  if (!dom.shortcutsModal || dom.shortcutsModal.classList.contains("hidden")) return;
  dom.shortcutsModal.classList.add("hidden");
  dom.shortcutsModal.setAttribute("aria-hidden", "true");
  dom.btnShortcuts?.setAttribute("aria-expanded", "false");
  if (lastFocusedBeforeModal && typeof lastFocusedBeforeModal.focus === "function") {
    lastFocusedBeforeModal.focus();
    lastFocusedBeforeModal = null;
  }
}

function toggleShortcutsModal() {
  if (!dom.shortcutsModal) return;
  const opening = dom.shortcutsModal.classList.contains("hidden");
  if (opening) {
    lastFocusedBeforeModal = document.activeElement instanceof HTMLElement ? document.activeElement : null;
    dom.shortcutsModal.classList.remove("hidden");
    dom.shortcutsModal.setAttribute("aria-hidden", "false");
    dom.btnShortcuts?.setAttribute("aria-expanded", "true");
    document.getElementById("shortcuts-close")?.focus();
  } else {
    closeShortcutsModal();
  }
}

document.getElementById("sc-lightbox-close")?.addEventListener("click", closeSpacecraftLightbox);
document.getElementById("sc-lightbox-backdrop")?.addEventListener("click", closeSpacecraftLightbox);
document.getElementById("shortcuts-close")?.addEventListener("click", closeShortcutsModal);
document.getElementById("shortcuts-backdrop")?.addEventListener("click", closeShortcutsModal);
dom.btnShortcuts?.addEventListener("click", toggleShortcutsModal);

function setSceneLoading(visible, label = null) {
  if (!dom.sceneLoading) return;
  if (label && dom.sceneLoadingText) dom.sceneLoadingText.textContent = label;
  dom.sceneLoading.classList.toggle("hidden", !visible);
}

function showSceneError(missionId, err) {
  if (!dom.sceneError || !dom.sceneErrorText) return;
  dom.sceneErrorText.textContent = `${t("err_title")} (${missionId}): ${String(err && err.message ? err.message : err)}`;
  dom.sceneError.classList.remove("hidden");
  if (dom.btnSceneRetry) {
    dom.btnSceneRetry.onclick = () => selectMission(missionId);
  }
}

function hideSceneError() {
  dom.sceneError?.classList.add("hidden");
}

function syncUrlParams() {
  try {
    const url = new URL(window.location.href);
    if (state.activeMissionId) url.searchParams.set("mission", state.activeMissionId);
    if (state.missionData || initialFrame) url.searchParams.set("frame", initialFrame || state.frame);
    else url.searchParams.delete("frame");
    chronicle?.writeParams(url.searchParams);
    url.searchParams.set("view", state.activeView);
    url.searchParams.set("lang", getLang());
    history.replaceState(null, "", url.toString());
  } catch {
    // Ignore history API errors in restricted contexts
  }
}

const narrowScreen = window.matchMedia("(max-width: 768px)");
const instruments = document.getElementById("instruments");
const options = document.getElementById("view-options");
instruments.open = !narrowScreen.matches;
narrowScreen.addEventListener("change", () => { instruments.open = !narrowScreen.matches; });
options.addEventListener("toggle", () => {
  if (options.open) {
    setPhasePanelVisible(false);
    if (narrowScreen.matches) instruments.open = false;
  }
});
instruments.addEventListener("toggle", () => {
  if (instruments.open && narrowScreen.matches) options.open = false;
});
dom.hdrMissionBadge.addEventListener("click", () => setSidebarCollapsed(false));

function setSidebarCollapsed(collapsed) {
  state.sidebarCollapsed = collapsed;
  dom.workspace.classList.toggle("sidebar-collapsed", collapsed);
  dom.btnToggleSidebar.setAttribute("aria-expanded", String(!collapsed));
  dom.sidebar.inert = collapsed;
  document.getElementById("main-stage").inert = !collapsed;
  dom.sidebarBackdrop.classList.toggle("visible", !collapsed);
  if (!collapsed) document.getElementById("mission-search").focus();
  else if (dom.sidebar.contains(document.activeElement)) dom.btnToggleSidebar.focus();
}

dom.btnToggleSidebar?.addEventListener("click", () => {
  setSidebarCollapsed(!state.sidebarCollapsed);
});
dom.sidebarBackdrop?.addEventListener("click", () => {
  if (!state.sidebarCollapsed) setSidebarCollapsed(true);
});

window.addEventListener("keydown", (e) => {
  if (e.key === "Escape") {
    if (state.zenMode) setZenMode(false);
    options.open = false;
    closeSpacecraftLightbox();
    closeShortcutsModal();
    if (!state.sidebarCollapsed) setSidebarCollapsed(true);
    return;
  }
  const tag = (e.target && e.target.tagName) || "";
  if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey || e.altKey) {
    return;
  }
  const scModal = document.getElementById("sc-lightbox");
  const kbModal = document.getElementById("shortcuts-modal");
  if ((scModal && scModal.classList.contains("open")) || (kbModal && kbModal.classList.contains("open"))) {
    return;
  }
  const key = e.key;
  if (key === " " && e.target.closest("button,summary")) return;
  if (!state.sidebarCollapsed && key.toLowerCase() !== "b") return;
  if (state.activeView === "chronicle" && ["ArrowLeft", "ArrowRight", "[", "]"].includes(key)) {
    e.preventDefault();
    chronicle?.advance(key === "ArrowRight" || key === "]" ? 1 : -1);
    return;
  }
  if (key === "?" || key.toLowerCase() === "h") {
    e.preventDefault();
    toggleShortcutsModal();
  } else if (key.toLowerCase() === "c" && state.activeView === "3d") {
    e.preventDefault();
    setZenMode(!state.zenMode);
  } else if (key.toLowerCase() === "g" && state.activeView === "3d") {
    e.preventDefault();
    document.getElementById("btn-grid")?.click();
  } else if (key === " " && state.activeView === "3d") {
    e.preventDefault();
    setPlaying(!state.playing);
  } else if (state.activeView === "3d" && (key === "ArrowLeft" || key === "ArrowRight")) {
    e.preventDefault();
    const step = e.shiftKey ? 0.002 : 0.015;
    state.progress = Math.max(0, Math.min(1, state.progress + (key === "ArrowRight" ? step : -step)));
    updateAtProgress();
  } else if (key.toLowerCase() === "v") {
    switchView(state.activeView === "3d" ? "dossier" : "3d");
  } else if (key.toLowerCase() === "b") {
    setSidebarCollapsed(!state.sidebarCollapsed);
  } else if (key.toLowerCase() === "p" && state.activeView === "3d") {
    setPhasePanelVisible(!state.showPhasePanel);
  } else if (key.toLowerCase() === "s" && state.activeView === "3d") {
    document.getElementById("btn-scale")?.click();
  } else if (key.toLowerCase() === "f" && state.activeView === "3d") {
    const visibleBtns = [...document.querySelectorAll("#frame-switcher .seg-btn")].filter((b) => b.style.display !== "none");
    if (visibleBtns.length > 1) {
      const idx = visibleBtns.findIndex((b) => b.dataset.frame === state.frame);
      visibleBtns[(idx + 1) % visibleBtns.length].click();
    }
  } else if (key === "[" || key === "]") {
    if (chronicle?.filtered && state.activeView !== "home") {
      chronicle.advance(key === "]" ? 1 : -1, state.activeView);
      return;
    }
    const list = getFilteredCatalog();
    if (list.length > 1) {
      const idx = list.findIndex((m) => m.mission_id === state.activeMissionId);
      const nextIdx = (idx + (key === "]" ? 1 : -1) + list.length) % list.length;
      openMission(list[nextIdx].mission_id);
    }
  } else if (state.activeView === "3d" && ["1", "2", "3", "4"].includes(key)) {
    const mercMode = isMercuryMission(state.missionData);
    const venMode = isVenusMission(state.missionData);
    const marsMode = isMarsMission(state.missionData);
    const solarHelioMode = isSolarHelioMission(state.missionData);
    const smallBodyMode = isSmallBodyMission(state.missionData);
    const outerMode = isOuterMission(state.missionData);
    const sbHasMars = !!(state.missionData?.trajectory?.r_mars_helio);
    const sbHasJup = !!(state.missionData?.trajectory?.r_jupiter_helio);
    const target3 = outerMode ? "jupiter" : solarHelioMode ? "earth" : smallBodyMode ? (sbHasMars ? "mars" : sbHasJup ? "jupiter" : "earth") : mercMode ? "mercury" : venMode ? "venus" : marsMode ? "mars" : "moon";
    const target2 = state.frame === "HELIO" ? "sun" : "earth";
    const map = { "1": "overview", "2": target2, "3": target3, "4": "sc" };
    focusCamera(map[key]);
  }
});

// ==================== MISSION LOADING & VIEW SWITCH ====================
function renderDossierLoading(catItem) {
  const el = document.getElementById("dossier-content");
  const viewDossierEl = document.getElementById("view-dossier");
  if (viewDossierEl) viewDossierEl.scrollTop = 0;
  if (!el) return;
  const isEn = getLang() === "en";
  const titlePrimary = catItem ? (isEn ? catItem.name_en : catItem.name_cn) : t("loading_mission");
  const titleSecondary = catItem ? (isEn ? "" : catItem.name_en) : "";
  const orbitSub = catItem ? pick(catItem, "orbit_type_cn", "orbit_type_en") : "";
  const sub = catItem ? `${localizeDataText(catItem.agency)} · ${catItem.year}${orbitSub ? " · " + orbitSub : ""}` : t("loading_sub");
  el.innerHTML = `
    <div class="dossier-hero dossier-loading-card">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${escapeHtml(titlePrimary)}${titleSecondary ? `<span class="hero-en">${escapeHtml(titleSecondary)}</span>` : ""}</h1>
          <div class="hero-meta-row"><span>${escapeHtml(sub)}</span></div>
        </div>
        <span class="badge badge-cyan">${t("loading_badge")}</span>
      </div>
    </div>
  `;
}

function renderDossierError(missionId, err) {
  const el = document.getElementById("dossier-content");
  if (!el) return;
  const safeId = escapeHtml(missionId);
  const safeMsg = escapeHtml(err && err.message ? err.message : err);
  el.innerHTML = `
    <div class="dossier-hero">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${t("err_title")}<span class="hero-en">${safeId}</span></h1>
        </div>
        <button id="btn-retry-mission" class="link-btn">${t("err_retry")}</button>
      </div>
      <p class="hero-desc">${t("err_desc")} <code>./data/missions/${safeId}.json</code>: ${safeMsg}</p>
    </div>
  `;
  document.getElementById("btn-retry-mission")?.addEventListener("click", () => selectMission(missionId));
}

function sync3DSceneFromMissionData() {
  if (!state.missionData) return;
  try {
    renderBranchSwitcher();
    renderPhaseLegend();
    renderTimelineMarkers();
    rebuildOrbitScene();
    focusCamera("overview", true);
  } catch (err) {
    showSceneError(state.activeMissionId, err);
    console.error("Failed to rebuild 3D orbit scene:", err);
  }
}

async function selectMission(missionId) {
  if (!missionId) return;
  const token = ++state.missionLoadToken;

  if (state.activeFetchController) {
    state.activeFetchController.abort();
    state.activeFetchController = null;
  }

  closeSpacecraftLightbox();
  hideSceneError();
  state.activeMissionId = missionId;
  state.missionData = null;
  setSceneLoading(false);
  state.activeBranchId = "primary";
  state.hiddenPhases.clear();
  state.progress = 0.0;
  lastTelemPhaseKey = "";
  lastTelemLabelKey = "";
  updateMissionSelectionUI(missionId);
  syncUrlParams();

  const catItem = state.catalog.find((m) => m.mission_id === missionId);
  if (catItem) {
    dom.hdrMissionBadge.textContent = `${pick(catItem, "name_cn", "name_en")} · ${catItem.year}`;
  }

  let data = state.missionCache.get(missionId);
  if (data) {
    // Refresh LRU order
    state.missionCache.delete(missionId);
    state.missionCache.set(missionId, data);
  } else {
    if (state.activeView === "dossier") {
      renderDossierLoading(catItem);
    } else {
      setSceneLoading(true, `${t("loading_3d_label")} ${catItem ? pick(catItem, "name_cn", "name_en") : missionId}`);
    }
    const controller = new AbortController();
    state.activeFetchController = controller;
    try {
      const resp = await fetch(`./data/missions/${missionId}.json`, { signal: controller.signal });
      if (!resp.ok) {
        throw new Error(`HTTP ${resp.status}`);
      }
      data = await resp.json();
    } catch (err) {
      if (err && err.name === "AbortError") return;
      if (token === state.missionLoadToken) {
        setSceneLoading(false);
        console.error(`Failed to load mission ${missionId}:`, err);
        if (state.activeView === "dossier") {
          renderDossierError(missionId, err);
        } else {
          showSceneError(missionId, err);
        }
      }
      return;
    } finally {
      if (state.activeFetchController === controller) {
        state.activeFetchController = null;
      }
    }

    if (token !== state.missionLoadToken || state.activeMissionId !== missionId) {
      return;
    }
    setSceneLoading(false);
    state.missionCache.set(missionId, data);
    if (state.missionCache.size > 16) {
      const oldestKey = state.missionCache.keys().next().value;
      if (oldestKey !== undefined) state.missionCache.delete(oldestKey);
    }
  }

  if (token !== state.missionLoadToken || state.activeMissionId !== missionId) {
    return;
  }

  state.missionData = data;
  const innerMode = isInnerMission(data);
  const mercMode = isMercuryMission(data);
  const venMode = isVenusMission(data);
  const marsMode = isMarsMission(data);
  const solarHelioMode = isSolarHelioMission(data);
  const smallBodyMode = isSmallBodyMission(data);
  const outerMode = isOuterMission(data);
  const mercFrames = new Set(["HELIO", "MECI", "EME2000"]);
  const venFrames = new Set(["HELIO", "VCI", "EME2000"]);
  const marsFrames = new Set(["HELIO", "MCI", "EME2000"]);
  const solarHelioFrames = new Set(["HELIO", "SE_SYNODIC", "EME2000"]);
  const outerFrames = new Set(["HELIO", "EME2000"]);
  const lunarFrames = new Set(["EME2000", "LCI", "SYNODIC", "SE_SYNODIC"]);
  const allowedFrames = solarHelioMode
    ? solarHelioFrames
    : outerMode || smallBodyMode
    ? outerFrames
    : mercMode
    ? mercFrames
    : venMode
    ? venFrames
    : marsMode
    ? marsFrames
    : lunarFrames;
  document.querySelectorAll("#frame-switcher .seg-btn").forEach((btn) => {
    const f = btn.dataset.frame;
    btn.style.display = allowedFrames.has(f) ? "" : "none";
  });
  document.querySelectorAll("[data-cam]").forEach((btn) => {
    const c = btn.dataset.cam;
    if (c === "sun") btn.style.display = (marsMode || outerMode || innerMode || solarHelioMode || smallBodyMode) ? "" : "none";
    if (c === "mercury") btn.style.display = innerMode ? "" : "none";
    if (c === "venus") btn.style.display = innerMode ? "" : "none";
    if (c === "mars") btn.style.display = (marsMode || (smallBodyMode && !!state.missionData?.trajectory?.r_mars_helio)) ? "" : "none";
    if (c === "moon") btn.style.display = (marsMode || outerMode || innerMode || solarHelioMode || smallBodyMode) ? "none" : "";
    if (c === "jupiter" || c === "saturn" || c === "uranus" || c === "neptune") {
      btn.style.display = outerMode ? "" : "none";
    }
  });
  if (initialFrame && allowedFrames.has(initialFrame)) {
    state.frame = initialFrame;
  } else {
    if ((marsMode || outerMode || innerMode || solarHelioMode || smallBodyMode) && (!allowedFrames.has(state.frame) || state.frame === "EME2000")) state.frame = "HELIO";
    if (!marsMode && !outerMode && !innerMode && !solarHelioMode && !smallBodyMode && !lunarFrames.has(state.frame)) state.frame = "EME2000";
  }
  document.querySelectorAll("#frame-switcher .seg-btn").forEach((b) => {
    const active = b.dataset.frame === state.frame;
    b.classList.toggle("active", active);
    b.setAttribute("aria-pressed", String(active));
  });
  initialFrame = null;
  syncUrlParams();
  updateMissionHeaderUI(data);
  dom.pbStart.textContent = data.trajectory.utc[0].slice(0, 10);
  dom.pbEnd.textContent = data.trajectory.utc[data.trajectory.utc.length - 1].slice(0, 10);

  if (state.activeView === "dossier") {
    try {
      renderDossier();
    } catch (err) {
      console.error(`Failed to render dossier for ${missionId}:`, err);
      renderDossierError(missionId, err);
    }
    state.dirty3D = true;
  } else if (state.activeView === "3d") {
    state.dirty3D = false;
    sync3DSceneFromMissionData();
    startRenderLoop();
  } else {
    state.dirty3D = true;
  }
}

let chronicle;
let initialFrame;
const views = ["home", "chronicle", "3d", "dossier"];

function openMission(id) {
  const view = state.activeView === "home" ? "chronicle" : state.activeView;
  switchView(view, id);
}

function switchView(view, id = state.activeMissionId) {
  if (!views.includes(view) || !id) return;
  if (!state.sidebarCollapsed) setSidebarCollapsed(true);
  if (state.zenMode) setZenMode(false);
  stopRenderLoop();
  const changed = state.activeMissionId !== id;
  if (changed || state.activeFetchController) {
    state.activeFetchController?.abort();
    state.activeFetchController = null;
    state.missionLoadToken++;
    setSceneLoading(false);
    state.missionData = null;
    state.activeMissionId = id;
    updateMissionSelectionUI(id);
    if (changed) initialFrame = null;
  }
  chronicle.alignSelection(id);
  state.activeView = view;
  document.getElementById("app").dataset.page = view;
  for (const name of views) {
    const active = name === view;
    const tab = document.getElementById("tab-" + name);
    tab.classList.toggle("active", active);
    if (active) tab.setAttribute("aria-current", "page");
    else tab.removeAttribute("aria-current");
    const panel = document.getElementById("view-" + name);
    panel.classList.toggle("active", active);
    panel.setAttribute("aria-hidden", String(!active));
  }
  syncUrlParams();
  chronicle.render(id, view === "chronicle");
  if (view === "home" || view === "chronicle") {
    return;
  }
  if (view === "3d") {
    hideSceneError();
    if (!ensureRenderer()) return;
    onResize();
  }
  if (!state.missionData) {
    selectMission(id);
  } else if (view === "dossier") {
    renderDossier();
  } else {
    if (state.dirty3D) {
      state.dirty3D = false;
      sync3DSceneFromMissionData();
    } else {
      renderTimelineMarkers();
      updateAtProgress();
    }
    startRenderLoop();
  }
}

// ==================== UI EVENT BINDINGS ====================
const missionListEl = document.getElementById("mission-list");
missionListEl.addEventListener("click", (e) => {
  const card = e.target.closest(".mission-card");
  if (card && card.dataset.id) {
    openMission(card.dataset.id);
  }
});
missionListEl.addEventListener("keydown", (e) => {
  if (e.key !== "Enter" && e.key !== " ") return;
  const card = e.target.closest(".mission-card");
  if (card && card.dataset.id) {
    e.preventDefault();
    openMission(card.dataset.id);
  }
});
document.querySelectorAll("[data-go], .tab-btn").forEach((button) => {
  button.addEventListener("click", () => switchView(button.dataset.go || button.dataset.view));
});
document.getElementById("btn-open-dossier").addEventListener("click", () => switchView("dossier"));

document.querySelectorAll(".pill").forEach((btn) => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".pill").forEach((b) => {
      b.classList.remove("active");
      b.setAttribute("aria-pressed", "false");
    });
    btn.classList.add("active");
    btn.setAttribute("aria-pressed", "true");
    state.filter = btn.dataset.filter;
    renderMissionList();
  });
});

document.getElementById("mission-search").addEventListener("input", (e) => {
  state.search = e.target.value;
  renderMissionList();
});

document.querySelectorAll("#frame-switcher .seg-btn").forEach((btn) => {
  btn.addEventListener("click", () => {
    document.querySelectorAll("#frame-switcher .seg-btn").forEach((b) => {
      b.classList.remove("active");
      b.setAttribute("aria-pressed", "false");
    });
    btn.classList.add("active");
    btn.setAttribute("aria-pressed", "true");
    state.frame = btn.dataset.frame;
    syncUrlParams();
    rebuildOrbitScene();
    focusCamera("overview");
  });
});

document.querySelectorAll("[data-cam]").forEach((btn) => {
  btn.addEventListener("click", () => focusCamera(btn.dataset.cam));
});

function updateFrameSummary() {
  const label = document.querySelector("#frame-switcher .active")?.textContent;
  if (label) options.querySelector("summary").textContent = label + " · " + t(state.visualScale ? "scale_visual" : "scale_true");
}

document.getElementById("btn-scale").addEventListener("click", (e) => {
  state.visualScale = !state.visualScale;
  e.target.classList.toggle("toggle-on", !state.visualScale);
  e.target.setAttribute("aria-pressed", String(!state.visualScale));
  e.target.textContent = state.visualScale ? t("scale_visual") : t("scale_true");
  updateFrameSummary();
  updateBodyScales();
});

document.getElementById("btn-burns").addEventListener("click", (e) => {
  state.showBurns = !state.showBurns;
  e.target.classList.toggle("toggle-on", state.showBurns);
  e.target.setAttribute("aria-pressed", String(state.showBurns));
  burnMeshes.forEach((m) => (m.visible = state.showBurns));
});

document.getElementById("btn-atmo").addEventListener("click", (e) => {
  state.showAtmosphere = !state.showAtmosphere;
  e.target.classList.toggle("toggle-on", state.showAtmosphere);
  e.target.setAttribute("aria-pressed", String(state.showAtmosphere));
  earthAtmoGroup.visible = state.showAtmosphere;
  marsAtmoGroup.visible = state.showAtmosphere;
  venusAtmoGroup.visible = state.showAtmosphere;
  giantAtmoMeshes.forEach((m) => (m.visible = state.showAtmosphere));
});

document.getElementById("btn-grid")?.addEventListener("click", (e) => {
  state.showGrid = !state.showGrid;
  e.target.classList.toggle("toggle-on", state.showGrid);
  e.target.setAttribute("aria-pressed", String(state.showGrid));
  gridHelper.visible = state.showGrid;
});

function setZenMode(enabled) {
  state.zenMode = enabled;
  document.getElementById("app")?.classList.toggle("zen-mode", enabled);
  const zenBtn = document.getElementById("btn-zen");
  zenBtn?.classList.toggle("active", enabled);
  zenBtn?.setAttribute("aria-pressed", String(enabled));
  document.getElementById("btn-zen-exit")?.classList.toggle("hidden", !enabled);
  setTimeout(onResize, 60);
}

document.getElementById("btn-zen")?.addEventListener("click", () => {
  if (state.activeView !== "3d") switchView("3d");
  setZenMode(!state.zenMode);
});
document.getElementById("btn-zen-exit")?.addEventListener("click", () => setZenMode(false));

function jumpToRelativeBurn(dir) {
  const activeBranch = getActiveBranchData();
  if (!activeBranch || !activeBranch.maneuvers || activeBranch.maneuvers.length === 0) return;
  const traj = activeBranch.trajectory;
  const { totalDays } = getBranchTimeInfo(traj);
  const jd0 = traj.jd[0];
  const curJd = jd0 + state.progress * totalDays;
  const eps = totalDays * 0.0025;
  const sorted = [...activeBranch.maneuvers].sort((a, b) => a.jd - b.jd);
  let target = null;
  if (dir > 0) {
    target = sorted.find((b) => b.jd > curJd + eps) || sorted[0];
  } else {
    for (let i = sorted.length - 1; i >= 0; i--) {
      if (sorted[i].jd < curJd - eps) {
        target = sorted[i];
        break;
      }
    }
    if (!target) target = sorted[sorted.length - 1];
  }
  if (!target) return;
  state.progress = Math.max(0, Math.min(1, (target.jd - jd0) / totalDays));
  updateAtProgress();
}

document.getElementById("btn-prev-burn")?.addEventListener("click", () => jumpToRelativeBurn(-1));
document.getElementById("btn-next-burn")?.addEventListener("click", () => jumpToRelativeBurn(1));

function setPhasePanelVisible(visible) {
  state.showPhasePanel = visible;
  if (visible) options.open = false;
  const panel = document.getElementById("hud-phase-panel");
  const btn = document.getElementById("btn-phase-panel");
  panel.classList.toggle("is-hidden", !visible);
  panel.setAttribute("aria-hidden", String(!visible));
  btn.classList.toggle("toggle-on", visible);
  btn.setAttribute("aria-pressed", String(visible));
}

document.getElementById("btn-phase-panel").addEventListener("click", () => {
  setPhasePanelVisible(!state.showPhasePanel);
});

document.getElementById("btn-hide-phase-panel").addEventListener("click", () => {
  setPhasePanelVisible(false);
});

document.getElementById("btn-all-phases").addEventListener("click", () => {
  state.hiddenPhases.clear();
  phaseLineMap.forEach((line) => (line.visible = true));
  renderPhaseLegend();
});

const playBtn = document.getElementById("btn-play");
function setPlaying(playing) {
  state.playing = playing;
  playBtn.textContent = state.playing ? "❚❚" : "▶";
  playBtn.setAttribute("aria-pressed", String(state.playing));
}
setPlaying(state.playing);
playBtn.addEventListener("click", () => {
  setPlaying(!state.playing);
});

document.getElementById("time-scrubber").addEventListener("input", (e) => {
  state.progress = Number(e.target.value) / 10000;
  updateAtProgress();
});

document.getElementById("speed-select").addEventListener("change", (e) => {
  state.speed = Number(e.target.value);
  updateAtProgress();
});

// ==================== ANIMATION LOOP ====================
let resizeChartTimer = null;
function onResize() {
  if (renderer && state.activeView === "3d") {
    const w = container.clientWidth;
    const h = container.clientHeight;
    const oldAspect = camera.aspect;
    camera.aspect = Math.max(0.1, w / Math.max(1, h));
    if (oldAspect !== camera.aspect && autoFrame && state.missionData && !state.dirty3D) {
      focusCamera("overview", true);
    }
    camera.updateProjectionMatrix();
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(w, h);
  }
  if (state.activeView === "dossier") {
    clearTimeout(resizeChartTimer);
    resizeChartTimer = setTimeout(() => {
      if (state.activeView !== "dossier") return;
      ["chart-dist", "chart-vel", "chart-alt", "chart-mass"].forEach((id) => {
        const c = document.getElementById(id);
        const st = c && chartStateMap.get(c);
        if (st && c.clientWidth) drawLineChart(c, st.xVals, st.seriesList, st.yUnit, -1);
      });
      const cBar = document.getElementById("chart-dv-bar");
      const mvs = cBar && barChartStateMap.get(cBar);
      if (mvs && cBar.clientWidth) drawBurnBarChart(cBar, mvs);
    }, 120);
  }
}
window.addEventListener("resize", onResize);
new ResizeObserver(() => {
  if (state.activeView === "3d" && state.missionData) renderTimelineMarkers();
}).observe(document.getElementById("timeline-markers"));
window.matchMedia("(max-width: 700px)").addEventListener("change", () => {
  if (state.activeView === "chronicle") chronicle.render(state.activeMissionId, true);
});

let lastTime = performance.now();
let animFrameId = null;

function startRenderLoop() {
  if (animFrameId !== null || state.activeView !== "3d") return;
  lastTime = performance.now();
  animFrameId = requestAnimationFrame(animate);
}

function stopRenderLoop() {
  if (animFrameId !== null) {
    cancelAnimationFrame(animFrameId);
    animFrameId = null;
  }
}

function animate(now) {
  if (state.activeView !== "3d") {
    animFrameId = null;
    return;
  }
  animFrameId = requestAnimationFrame(animate);
  const dt = Math.min(0.05, (now - lastTime) / 1000);
  lastTime = now;

  if (document.hidden) return;

  // Smooth ease-out cubic spherical-arc camera transition (avoids clipping through planets)
  if (cameraTransition) {
    const u = Math.min(1, (now - cameraTransition.startTime) / cameraTransition.duration);
    const ease = 1 - Math.pow(1 - u, 3);
    controls.target.lerpVectors(cameraTransition.fromTarget, cameraTransition.toTarget, ease);
    camera.position.lerpVectors(cameraTransition.fromPos, cameraTransition.toPos, ease);
    if (cameraTransition.arcLift > 0.01) {
      camera.position.y += Math.sin(ease * Math.PI) * cameraTransition.arcLift;
    }
    if (u >= 1) cameraTransition = null;
  }

  // Active engine plume flicker (primary + companion crafts)
  const flickerScale = 0.88 + Math.sin(now * 0.045) * 0.18 + Math.cos(now * 0.11) * 0.08;
  if (activePlume && activePlume.visible) {
    activePlume.scale.y = flickerScale;
  }
  for (const c of companionCrafts) {
    if (c.group.visible && c.plume && c.plume.visible) {
      c.plume.scale.y = flickerScale;
    }
  }

  if (state.playing && state.missionData) {
    const activeBranch = getActiveBranchData();
    const traj = activeBranch && activeBranch.trajectory;
    if (traj && traj.jd && traj.jd.length >= 2) {
      const { totalDays } = getBranchTimeInfo(traj);
      // 1x = 1 day of physical mission time per wall-clock second
      state.progress += (dt * state.speed) / totalDays;
      if (state.progress >= 1.0) state.progress %= 1.0;
      updateAtProgress(true);
    }
  }

  controls.update();
  skyGroup.position.copy(camera.position);
  const tSec = now * 0.001;
  sunCoreMat.uniforms.uTime.value = tSec;
  burnHaloMat.opacity = 0.78 + 0.16 * Math.sin(tSec * 3.2);
  updateStarfield(tSec, Math.min(window.devicePixelRatio || 1, 2));
  updateBodyScales();
  updateViewDependentScales();
  renderer.render(scene, camera);
}

function updateMissionHeaderUI(data) {
  if (!data) return;
  const isEn = getLang() === "en";
  dom.hdrMissionBadge.textContent = `${isEn ? data.name_en : data.name_cn} · ${data.year}`;
  dom.hudMissionName.textContent = isEn
    ? `${data.name_en} (${data.name_cn})`
    : `${data.name_cn} (${data.name_en})`;
  dom.hudMissionSub.textContent = pick(data, "orbit_type_cn", "orbit_type_en");
}

function refreshLanguageUI() {
  applyStaticI18n();
  syncUrlParams();
  lastTelemPhaseKey = "";
  lastTelemLabelKey = "";
  const scaleBtn = document.getElementById("btn-scale");
  if (scaleBtn) scaleBtn.textContent = state.visualScale ? t("scale_visual") : t("scale_true");
  renderMissionList();
  chronicle?.render(state.activeMissionId, state.activeView === "chronicle");
  updateFrameSummary();
  if (state.missionData) {
    updateMissionHeaderUI(state.missionData);
    if (state.activeView === "3d" && renderer) {
      renderBranchSwitcher();
      renderPhaseLegend();
      renderTimelineMarkers();
      updateAtProgress();
    } else {
      state.dirty3D = true;
    }
    if (state.activeView === "dossier") {
      renderDossier();
    }
  }
}

document.querySelectorAll("#lang-switcher .lang-btn").forEach((btn) => {
  btn.addEventListener("click", () => {
    const next = btn.dataset.lang;
    if (next && next !== getLang()) {
      setLang(next);
      refreshLanguageUI();
    }
  });
});

// ==================== BOOTSTRAP ====================
async function init() {
  applyStaticI18n();
  setSidebarCollapsed(true);
  setPhasePanelVisible(false);
  const scaleBtn = document.getElementById("btn-scale");
  if (scaleBtn) scaleBtn.textContent = state.visualScale ? t("scale_visual") : t("scale_true");
  onResize();
  const [resp, pictures, quality, variants, acceptance] = await Promise.all([
    fetch("./data/catalog.json"),
    fetch("./registry/spacecraft_images.json").then(r => r.json()).catch(() => ({})),
    fetch("./data/quality_catalog.json").then(r => r.ok ? r.json() : null).catch(() => null),
    localValidationMode ? fetch("./data/model_variants/index.json").then(r => r.ok ? r.json() : null).catch(() => null).then(index => {
      const fallback = ["MARS_ODYSSEY", "MAVEN"];
      const ids = index?.schema_version === 1 && Array.isArray(index.mission_ids) ? index.mission_ids : fallback;
      return Promise.all([...new Set(ids.filter(id => typeof id === "string" && /^[A-Za-z0-9_]+$/.test(id)))].map(async id => {
        const q = await fetch("./data/model_variants/" + id + ".json").then(r => r.ok ? r.json() : null).catch(() => null);
        return [id, q?.schema_version === 1 && q.mission_id === id && Array.isArray(q.variants) ? q.variants : []];
      }));
    }) : Promise.resolve([]),
    fetch("./data/primary_acceptance.json").then(r => r.ok ? r.json() : null).catch(() => null),
  ]);
  if (!resp.ok) throw new Error("HTTP " + resp.status);
  validationEvidence = quality?.schema_version === 1 ? quality.missions || {} : {};
  modelVariants = Object.fromEntries(variants);
  primaryAcceptance = acceptance?.schema_version === 1 ? acceptance.missions || {} : {};
  state.catalog = (await resp.json()).missions;
  if (!state.catalog?.length) throw new Error("Empty catalog");
  renderMissionList();
  const params = new URLSearchParams(window.location.search);
  chronicle = createChronicle(state.catalog, pictures, switchView, params);
  const requested = params.get("mission")?.toUpperCase();
  const preferred = state.catalog.find(m => m.mission_id.toUpperCase() === requested)
    || chronicle.initialMission;
  const view = params.get("view");
  state.activeMissionId = preferred.mission_id;
  updateMissionSelectionUI(state.activeMissionId);
  initialFrame = params.get("frame")?.toUpperCase();
  if (!requested && !initialFrame && preferred.mission_id === "APOLLO_11") {
    initialFrame = "SYNODIC";
  }
  const defaultView = params.has("target") ? "chronicle" : requested || params.has("frame") ? "3d" : "home";
  switchView(views.includes(view) ? view : defaultView);
}

init().catch((err) => {
  console.error("Failed to initialize ASTRAEA (星槎纪年) 3D WebUI:", err);
  const alert = document.getElementById("startup-error");
  alert.hidden = false;
  alert.textContent = t("init_err_badge") + " · " + err.message;
});
