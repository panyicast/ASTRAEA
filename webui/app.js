import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { createSpacecraftAssembly } from "./spacecraft.js?v=5";
import {
  astroMat3ToThreeElements,
  computeFrameRotation,
  earthRotationAngleRad,
  marsBodyToEmeMatrix,
  mat3MulMat3,
  mat3MulVec,
  moonBodyToEmeMatrix,
  sampleSolarEphem,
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
} from "./i18n.js?v=9";

const R_EARTH_KM = 6378.137;
const R_MOON_KM = 1737.4;
const R_MARS_KM = 3396.19;
const AU_KM = 149597870.7;
const KM_PER_UNIT = 10000.0; // 1 scene unit = 10,000 km (Earth/Moon/Mars-centered)
const KM_PER_UNIT_HELIO = 10000000.0; // 1 scene unit = 10,000,000 km in Heliocentric ICRF (Mars)
const KM_PER_UNIT_OUTER_HELIO = 100000000.0; // 1 scene unit = 100,000,000 km (~0.668 AU) for Outer Planets

function isMarsMission(m) {
  return !!(m && (m.domain === "mars" || m.category === "mars"));
}

function isOuterMission(m) {
  return !!(m && (m.domain === "outer" || m.category === "outer"));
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
  activeView: "3d", // "3d" | "dossier"
  frame: "EME2000", // "EME2000" | "LCI" | "SYNODIC" | "SE_SYNODIC"
  visualScale: false, // Default 1:1 true physical scale so orbits never intersect planets
  showBurns: true,
  showAtmosphere: true,
  showPhasePanel: true,
  playing: true,
  speed: 1.0, // physical mission days per wall-clock second (1x = 1 d/s)
  progress: 0.0, // [0, 1] normalized physical mission elapsed time
  hiddenPhases: new Set(),
  trackSpacecraft: false,
  activeCamMode: "overview",
  sidebarCollapsed: false,
  dirty3D: false,
  missionLoadToken: 0,
  activeFetchController: null,
  missionCache: new Map(),
};

// Cached DOM references for 60fps hot paths (eliminates per-frame getElementById/querySelectorAll)
const dom = {
  workspace: document.querySelector(".workspace"),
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

// ==================== THREE.JS SCENE SETUP ====================
const container = document.getElementById("canvas-container");
const scene = new THREE.Scene();

const camera = new THREE.PerspectiveCamera(45, 1, 0.01, 8000);
camera.position.set(34, 24, 48);

const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, powerPreference: "high-performance" });
renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.15;
container.appendChild(renderer.domElement);

const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.dampingFactor = 0.06;
controls.minDistance = 0.04;
controls.maxDistance = 600;
controls.addEventListener("start", () => {
  cameraTransition = null;
});

// Physically-based Solar Lighting (true DE440s Sun vector updated per epoch)
const ambientLight = new THREE.AmbientLight(0x24344d, 0.22);
scene.add(ambientLight);

const hemiLight = new THREE.HemisphereLight(0x3a5275, 0x111a2b, 0.10);
scene.add(hemiLight);

const sunLight = new THREE.DirectionalLight(0xfff8ee, 3.1);
sunLight.position.set(1500, 0, 0);
scene.add(sunLight);

// ==================== REAL J2000 STARFIELD & SUN VISUAL ====================
const texLoader = new THREE.TextureLoader();

function loadTex(url) {
  const t = texLoader.load(url);
  t.colorSpace = THREE.SRGBColorSpace;
  return t;
}

function createSunGlowTexture() {
  const c = document.createElement("canvas");
  c.width = 256;
  c.height = 256;
  const ctx = c.getContext("2d");
  const g = ctx.createRadialGradient(128, 128, 0, 128, 128, 128);
  g.addColorStop(0.0, "rgba(255, 255, 250, 1.0)");
  g.addColorStop(0.08, "rgba(255, 246, 218, 0.96)");
  g.addColorStop(0.22, "rgba(255, 224, 165, 0.50)");
  g.addColorStop(0.48, "rgba(255, 195, 120, 0.14)");
  g.addColorStop(1.0, "rgba(255, 180, 100, 0.0)");
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, 256, 256);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const skyGroup = new THREE.Group();
scene.add(skyGroup);

// NASA SVS Deep Star Map (Celestial J2000 equirectangular, 0h at center, RA increasing left)
const starTex = loadTex("./assets/textures/starfield_j2000.jpg");
starTex.wrapS = THREE.RepeatWrapping;
starTex.wrapT = THREE.ClampToEdgeWrapping;
starTex.repeat.set(-1, 1);
starTex.offset.set(1, 0);
starTex.anisotropy = Math.min(8, renderer.capabilities.getMaxAnisotropy());

const skyMesh = new THREE.Mesh(
  new THREE.SphereGeometry(3000, 64, 48),
  new THREE.MeshBasicMaterial({
    map: starTex,
    side: THREE.BackSide,
    depthWrite: false,
    depthTest: false,
    fog: false,
    toneMapped: false,
    color: new THREE.Color(0xd8e2f2),
  })
);
skyMesh.renderOrder = -1000;
skyMesh.frustumCulled = false;
skyGroup.add(skyMesh);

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

// Reference Grid (subtle ecliptic / orbital plane helper)
const gridHelper = new THREE.PolarGridHelper(50, 12, 5, 96, 0x1e3a5f, 0x13233b);
gridHelper.material.transparent = true;
gridHelper.material.opacity = 0.32;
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

// Heliocentric Central Sun Visual (shown only in HELIO frame)
const sunBodyGroup = new THREE.Group();
const sunCoreMesh = new THREE.Mesh(
  new THREE.SphereGeometry(0.85, 32, 24),
  new THREE.MeshBasicMaterial({ color: 0xfff5d6, toneMapped: false })
);
const sunCoronaSprite = new THREE.Sprite(
  new THREE.SpriteMaterial({
    map: createSunGlowTexture(),
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    transparent: true,
    toneMapped: false,
  })
);
sunCoronaSprite.scale.setScalar(5.8);
sunBodyGroup.add(sunCoreMesh, sunCoronaSprite);
sunBodyGroup.visible = false;
scene.add(sunBodyGroup);

// Outer Solar System Giant Planets (shown in HELIO frame for outer-planet missions)
function createBandedPlanetTex(stops) {
  const c = document.createElement("canvas");
  c.width = 256;
  c.height = 128;
  const ctx = c.getContext("2d");
  const g = ctx.createLinearGradient(0, 0, 0, c.height);
  for (const [pos, col] of stops) g.addColorStop(pos, col);
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, c.width, c.height);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const jupiterGroup = new THREE.Group();
jupiterGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 36, 24),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([
      [0.0, "#7c6552"], [0.18, "#d4b48c"], [0.32, "#a96d46"], [0.45, "#e6d2b5"],
      [0.56, "#c27849"], [0.70, "#dfc5a4"], [0.85, "#9c7054"], [1.0, "#6c584a"],
    ]),
    roughness: 0.78, metalness: 0.02,
  })
));
jupiterGroup.visible = false;
scene.add(jupiterGroup);

const saturnGroup = new THREE.Group();
saturnGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 36, 24),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([
      [0.0, "#a89872"], [0.22, "#e5d5a7"], [0.48, "#d4be8a"], [0.72, "#eadab0"], [1.0, "#9b8d69"],
    ]),
    roughness: 0.80, metalness: 0.02,
  })
));
const saturnRing = new THREE.Mesh(
  new THREE.RingGeometry(1.32, 2.35, 64),
  new THREE.MeshBasicMaterial({ color: 0xd9c79e, side: THREE.DoubleSide, transparent: true, opacity: 0.62 })
);
saturnRing.rotation.x = Math.PI / 2 - 0.466; // 26.7 deg axial tilt
saturnGroup.add(saturnRing);
saturnGroup.visible = false;
scene.add(saturnGroup);

const uranusGroup = new THREE.Group();
uranusGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 32, 20),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([[0.0, "#6dc5d1"], [0.5, "#9de3eb"], [1.0, "#5eb6c4"]]),
    roughness: 0.72, metalness: 0.04,
  })
));
const uranusRing = new THREE.Mesh(
  new THREE.RingGeometry(1.45, 1.72, 48),
  new THREE.MeshBasicMaterial({ color: 0x99e2ec, side: THREE.DoubleSide, transparent: true, opacity: 0.30 })
);
uranusRing.rotation.y = Math.PI / 2;
uranusGroup.add(uranusRing);
uranusGroup.visible = false;
scene.add(uranusGroup);

const neptuneGroup = new THREE.Group();
neptuneGroup.add(new THREE.Mesh(
  new THREE.SphereGeometry(1, 32, 20),
  new THREE.MeshStandardMaterial({
    map: createBandedPlanetTex([[0.0, "#2347a8"], [0.45, "#3b6be0"], [0.75, "#2b55c7"], [1.0, "#1c388c"]]),
    roughness: 0.72, metalness: 0.04,
  })
));
neptuneGroup.visible = false;
scene.add(neptuneGroup);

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
  new THREE.RingGeometry(0.95, 1.03, 40),
  new THREE.MeshBasicMaterial({ color: 0x38bdf8, side: THREE.DoubleSide, transparent: true, opacity: 0.5 })
);
scGroup.add(scRing);
scene.add(scGroup);

const companionGroup = new THREE.Group();
scene.add(companionGroup);
let companionCrafts = [];

function disposeObjectTree(root) {
  while (root.children.length > 0) {
    const child = root.children.pop();
    child.traverse((node) => {
      if (node.geometry) node.geometry.dispose();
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

function clearGroup(group) {
  while (group.children.length > 0) {
    const child = group.children.pop();
    if (child.geometry) child.geometry.dispose();
    if (child.material) {
      if (Array.isArray(child.material)) child.material.forEach((m) => m.dispose());
      else child.material.dispose();
    }
  }
}

function updateBodyScales() {
  const marsMode = isMarsMission(state.missionData);
  const outerMode = isOuterMission(state.missionData);
  const trueRE = R_EARTH_KM / KM_PER_UNIT; // 0.6378137
  const trueRM = R_MOON_KM / KM_PER_UNIT;  // 0.17374
  const trueRMars = R_MARS_KM / KM_PER_UNIT; // 0.339619

  jupiterGroup.visible = false;
  saturnGroup.visible = false;
  uranusGroup.visible = false;
  neptuneGroup.visible = false;

  if (state.frame === "HELIO") {
    sunBodyGroup.visible = true;
    sunSprite.visible = false;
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
    } else {
      marsGroup.visible = true;
      earthGroup.scale.setScalar(0.55);
      marsGroup.scale.setScalar(0.45);
    }
    return;
  }

  sunBodyGroup.visible = false;
  sunSprite.visible = true;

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
  moonGroup.visible = !marsMode;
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
  if (frame === "MCI") return (traj.r_mci || traj.r_eme2000)[idx];
  if (frame === "LCI") return traj.r_lci[idx];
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
    const rma = (traj.r_mars_helio || [[1.524 * AU_KM, 0, 0]])[idx] || [1.524 * AU_KM, 0, 0];
    const rj = traj.r_jupiter_helio ? traj.r_jupiter_helio[idx] : null;
    const rs = traj.r_saturn_helio ? traj.r_saturn_helio[idx] : null;
    const ru = traj.r_uranus_helio ? traj.r_uranus_helio[idx] : null;
    const rn = traj.r_neptune_helio ? traj.r_neptune_helio[idx] : null;
    return { earth: re, moon: re, mars: rma, jupiter: rj, saturn: rs, uranus: ru, neptune: rn };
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
    const pts = segPoints.get(idx);
    if (!pts || pts.length < 2) return;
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
      const bGeom = new THREE.BufferGeometry().setFromPoints(bPts);
      const bMat = new THREE.LineBasicMaterial({
        color: new THREE.Color(b.color || "#94a3b8"),
        transparent: true,
        opacity: 0.58,
      });
      auxGroup.add(new THREE.Line(bGeom, bMat));
    });
  }

  // In EME2000 (lunar), draw Moon's real DE440 orbital path during mission
  if (state.frame === "EME2000" && !isMarsMission(m) && !isOuterMission(m)) {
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

  // In SYNODIC, mark Earth-Moon L1 & L2 positions in pulsating-normalized frame
  if (state.frame === "SYNODIC") {
    const lPoints = [
      { pos: [D_EM_MEAN_KM * 0.849, 0, 0], color: 0x38bdf8 },
      { pos: [D_EM_MEAN_KM * 1.168, 0, 0], color: 0x34d399 },
    ];
    for (const lp of lPoints) {
      const mesh = new THREE.Mesh(
        new THREE.OctahedronGeometry(0.28, 0),
        new THREE.MeshBasicMaterial({ color: lp.color, wireframe: true })
      );
      mesh.position.copy(astroToThree(lp.pos));
      auxGroup.add(mesh);
    }
  }

  // In SE_SYNODIC, mark Sun-Earth L1 (-1.5M km) & L2 (+1.5M km) approximate positions
  if (state.frame === "SE_SYNODIC") {
    const sePoints = [
      { pos: [-1500000, 0, 0], color: 0x22d3ee },
      { pos: [1500000, 0, 0], color: 0x34d399 },
    ];
    for (const lp of sePoints) {
      const mesh = new THREE.Mesh(
        new THREE.OctahedronGeometry(1.4, 0),
        new THREE.MeshBasicMaterial({ color: lp.color, wireframe: true })
      );
      mesh.position.copy(astroToThree(lp.pos));
      auxGroup.add(mesh);
    }
  }

  // Maneuver Burn Markers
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
      new THREE.SphereGeometry(1, 16, 16),
      new THREE.MeshBasicMaterial({ color: 0xf97316 })
    );
    marker.position.copy(pos);
    marker.userData = { burn: b, sampleIdx: bestIdx };
    marker.visible = state.showBurns;
    burnGroup.add(marker);
    burnMeshes.push(marker);
  });

  updateBodyScales();
  updateAtProgress();
  updateViewDependentScales();
}

function updateViewDependentScales() {
  const fovRad = THREE.MathUtils.degToRad(camera.fov);
  const viewH = Math.max(300, renderer.domElement.clientHeight || window.innerHeight);
  const pxToWorld = (2 * Math.tan(fovRad / 2)) / viewH;

  // Spacecraft auto-scale: lock to fixed close-up floor when tracking so zooming in enlarges the model
  const camDist = camera.position.distanceTo(scGroup.position);
  const minScScale = state.trackSpacecraft ? 0.08 : 0.035;
  const scScale = Math.max(minScScale, Math.min(1.4, camDist * 0.022));
  scGroup.scale.setScalar(scScale);
  scRing.lookAt(camera.position);
  scRing.material.opacity = Math.max(0, Math.min(0.55, (camDist - 0.7) / 2.2));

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
  const vl = traj.v_lci[i0];
  const vh = (traj.v_helio || traj.v_eme2000)[i0];
  const vm = (traj.v_mci || traj.v_lci)[i0];

  if (state.frame === "HELIO") {
    astroToThreeInto(vh, _dirVec);
  } else if (state.frame === "MCI") {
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

function updateAtProgress() {
  const m = state.missionData;
  if (!m) return;
  const activeBranch = getActiveBranchData();
  const traj = activeBranch.trajectory;
  const { i0, i1, t } = progressToSample(traj, state.progress);

  const lerp3 = (a, b) => [
    a[0] + (b[0] - a[0]) * t,
    a[1] + (b[1] - a[1]) * t,
    a[2] + (b[2] - a[2]) * t,
  ];

  const em0 = getEarthMoonPos(traj, i0, state.frame);
  const em1 = getEarthMoonPos(traj, i1, state.frame);
  astroToThreeInto(lerp3(em0.earth, em1.earth), earthGroup.position);
  astroToThreeInto(lerp3(em0.moon, em1.moon), moonGroup.position);
  astroToThreeInto(lerp3(em0.mars, em1.mars), marsGroup.position);
  if (em0.jupiter && em1.jupiter) astroToThreeInto(lerp3(em0.jupiter, em1.jupiter), jupiterGroup.position);
  if (em0.saturn && em1.saturn) astroToThreeInto(lerp3(em0.saturn, em1.saturn), saturnGroup.position);
  if (em0.uranus && em1.uranus) astroToThreeInto(lerp3(em0.uranus, em1.uranus), uranusGroup.position);
  if (em0.neptune && em1.neptune) astroToThreeInto(lerp3(em0.neptune, em1.neptune), neptuneGroup.position);

  // Real instantaneous epoch, Sun lighting, Starfield alignment & Earth/Moon/Mars orientations
  const jd = traj.jd[i0] + (traj.jd[i1] - traj.jd[i0]) * t;
  const rMoonEme = lerp3(traj.r_moon_eme2000[i0], traj.r_moon_eme2000[i1]);
  const { sunDirEme, moonHEme, seZEme } = sampleSolarEphem(m, jd);
  const rFrame = computeFrameRotation(state.frame, rMoonEme, sunDirEme, moonHEme, seZEme);
  let sunDirFrame = mat3MulVec(rFrame, sunDirEme);
  if (state.frame === "MCI" && traj.r_mars_helio) {
    const rmh = lerp3(traj.r_mars_helio[i0], traj.r_mars_helio[i1]);
    const rmhN = Math.hypot(rmh[0], rmh[1], rmh[2]);
    if (rmhN > 1e3) sunDirFrame = [-rmh[0] / rmhN, -rmh[1] / rmhN, -rmh[2] / rmhN];
  }

  astroToThreeInto(sunDirFrame, _sunDirThree).normalize();
  sunLight.position.copy(_sunDirThree).multiplyScalar(1500);
  sunSprite.position.copy(_sunDirThree).multiplyScalar(2500);
  atmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
  atmoRimMat.uniforms.uSunDir.value.copy(_sunDirThree);
  marsAtmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
  marsAtmoGroup.visible = state.showAtmosphere;

  _rotMat4.set(...astroMat3ToThreeElements(rFrame));
  skyMesh.quaternion.setFromRotationMatrix(_rotMat4);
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

  const activeState = {
    group: scGroup,
    modelSlot: scModelSlot,
    plume: activePlume,
    parts: activeParts,
  };
  const { worldPos: scPos, pIdx, ph, ve, vl, vh, vm } = applyCraftKinematics(
    activeState, m, activeBranch.branch_id, traj, activeBranch.phases || m.phases, i0, i1, t, jd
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

  updateViewDependentScales();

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
  const marsMode = isMarsMission(m);
  const outerMode = isOuterMission(m);
  const isMarsTelem = !!(marsMode && traj.r_mars_km);
  const isOuterTelem = !!(outerMode && traj.r_jupiter_km);
  const rEarth = traj.r_earth_km[i0] + (traj.r_earth_km[i1] - traj.r_earth_km[i0]) * t;
  const rMoon = traj.r_moon_km[i0] + (traj.r_moon_km[i1] - traj.r_moon_km[i0]) * t;
  const mass = traj.mass_kg[i0] + (traj.mass_kg[i1] - traj.mass_kg[i0]) * t;
  const vEci = Math.hypot(ve[0], ve[1], ve[2]);
  const vLci = Math.hypot(vl[0], vl[1], vl[2]);
  const metDays = jd - traj.jd[0];
  const metDigits = state.speed < 0.1 ? 3 : 2;
  const lang = getLang();

  dom.tUtc.textContent = formatInterpolatedUtc(traj.utc[i0], jd - traj.jd[i0]);

  const phaseKey = `${state.activeMissionId}:${state.activeBranchId}:${pIdx}:${lang}`;
  if (phaseKey !== lastTelemPhaseKey) {
    lastTelemPhaseKey = phaseKey;
    dom.tPhase.innerHTML = `<span class="phase-swatch" style="background:${ph.color}"></span>${pick(ph, "name_cn", "name_en")}`;
  }

  const telemKind = isOuterTelem ? "outer" : isMarsTelem ? "mars" : "lunar";
  const labelKey = `${telemKind}:${lang}`;
  if (labelKey !== lastTelemLabelKey) {
    lastTelemLabelKey = labelKey;
    dom.lblRearth.textContent = t(`telem_rearth_${telemKind}`);
    dom.lblRmoon.textContent = t(`telem_rmoon_${telemKind}`);
    dom.lblVel.textContent = t(`telem_vel_${telemKind}`);
  }

  if (isOuterTelem) {
    const rSun = traj.r_sun_km ? traj.r_sun_km[i0] + (traj.r_sun_km[i1] - traj.r_sun_km[i0]) * t : AU_KM;
    const vHelio = Math.hypot(vh[0], vh[1], vh[2]);
    const rJ = traj.r_jupiter_km[i0] + (traj.r_jupiter_km[i1] - traj.r_jupiter_km[i0]) * t;
    const rS = traj.r_saturn_km[i0] + (traj.r_saturn_km[i1] - traj.r_saturn_km[i0]) * t;
    const rU = traj.r_uranus_km[i0] + (traj.r_uranus_km[i1] - traj.r_uranus_km[i0]) * t;
    const rN = traj.r_neptune_km[i0] + (traj.r_neptune_km[i1] - traj.r_neptune_km[i0]) * t;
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
  } else if (isMarsTelem) {
    const rMars = traj.r_mars_km[i0] + (traj.r_mars_km[i1] - traj.r_mars_km[i0]) * t;
    const rSun = traj.r_sun_km ? traj.r_sun_km[i0] + (traj.r_sun_km[i1] - traj.r_sun_km[i0]) * t : AU_KM;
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

  // Highlight active phase in legend only when phase index changes
  if (pIdx !== lastActivePhaseIdx) {
    lastActivePhaseIdx = pIdx;
    for (let i = 0; i < phaseItemNodes.length; i++) {
      const node = phaseItemNodes[i];
      node.el.classList.toggle("active-phase", node.idx === pIdx);
    }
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
  let lastLabeledPct = -100;
  host.innerHTML = events
    .map((ev) => {
      const pct = Math.max(0.5, Math.min(99.5, ev.progress * 100));
      const compact = pct - lastLabeledPct < 7.2;
      if (!compact) lastLabeledPct = pct;
      const cls = `tl-marker ${ev.kind === "phase" ? "tl-phase" : "tl-burn"}${compact ? " tl-compact" : ""}`;
      return `<div class="${cls}" style="left:${pct.toFixed(2)}%" data-progress="${ev.progress.toFixed(6)}" title="${ev.title.replace(/"/g, "&quot;")}">
        <span class="tl-label">${ev.label}</span>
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

function focusCamera(mode, instant = false) {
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
      } else {
        dstPos.set(0, 32, 46);
      }
    } else if (state.frame === "MCI") {
      dstTarget.set(0, 0, 0);
      dstPos.set(6.5, 5.2, 9.5);
    } else if (state.frame === "LCI") {
      dstTarget.set(0, 0, 0);
      dstPos.set(2.4, 1.8, 3.2);
    } else if (state.frame === "SYNODIC") {
      dstTarget.set(19, 0, 0);
      dstPos.set(19, 36, 44);
    } else if (state.frame === "SE_SYNODIC") {
      dstTarget.set(0, 0, 0);
      dstPos.set(0, 140, 220);
    } else {
      dstTarget.set(0, 0, 0);
      dstPos.set(32, 26, 48);
    }
  }

  if (instant || mode === "sc") {
    cameraTransition = null;
    controls.target.copy(dstTarget);
    camera.position.copy(dstPos);
    controls.update();
    updateBodyScales();
  } else {
    cameraTransition = {
      startTime: performance.now(),
      duration: 420,
      fromTarget: controls.target.clone(),
      toTarget: dstTarget,
      fromPos: camera.position.clone(),
      toPos: dstPos,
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
  const rect = renderer.domElement.getBoundingClientRect();
  mouseNDC.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
  mouseNDC.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
  raycaster.setFromCamera(mouseNDC, camera);
  const hits = raycaster.intersectObjects(burnMeshes, false);
  return hits.length > 0 ? { hit: hits[0], rect } : null;
}

renderer.domElement.addEventListener("pointerdown", (ev) => {
  pointerDownXY = { x: ev.clientX, y: ev.clientY };
});

renderer.domElement.addEventListener("pointerup", (ev) => {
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

renderer.domElement.addEventListener("pointermove", (ev) => {
  const res = raycastBurnMarker(ev);
  if (res) {
    const { hit, rect } = res;
    const b = hit.object.userData.burn;
    renderer.domElement.style.cursor = "pointer";
    tooltip.innerHTML = `
      <div style="font-weight:700;color:#fbbf24;margin-bottom:3px;">🔥 ${localizeDataText(b.name)}</div>
      <div class="mono" style="font-size:11px;color:#cbd5e1;">${b.ignition_utc}</div>
      <div style="margin-top:4px;">${t("tt_engine")}${localizeDataText(b.engine_name)}</div>
      <div class="mono">Δv: ${b.dv_mag_ms} m/s · ${t("tt_duration")}: ${b.burn_duration_s} s · ${t("tt_prop")}: ${b.propellant_used_kg} kg</div>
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
    renderer.domElement.style.cursor = "";
    tooltip.classList.add("hidden");
  }
});

renderer.domElement.addEventListener("pointerleave", () => {
  renderer.domElement.style.cursor = "";
  tooltip.classList.add("hidden");
});

// ==================== SIDEBAR & PHASE LEGEND ====================
function getFilteredCatalog() {
  const q = state.search.trim().toLowerCase();
  return state.catalog.filter((m) => {
    if (state.filter !== "all" && m.category !== state.filter) return false;
    if (!q) return true;
    return (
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
      document.querySelectorAll(".pill").forEach((b) => b.classList.toggle("active", b.dataset.filter === "all"));
      renderMissionList();
    });
    return;
  }

  listEl.innerHTML = filtered
    .map(
      (m) => `
    <div class="mission-card ${m.mission_id === state.activeMissionId ? "active" : ""}" data-id="${m.mission_id}">
      <div class="mc-top">
        <span class="mc-name">${isEn ? m.name_en : m.name_cn}</span>
        <span class="mc-year">${m.year}</span>
      </div>
      <div class="mc-sub">${isEn ? m.name_cn : m.name_en} · ${m.agency}</div>
      <div class="mc-foot">
        <span>${m.tof_days.toFixed(1)} d · ${m.phase_count} ${t("unit_phases")}</span>
        <span>Δv ${Math.round(m.total_dv_ms)} m/s</span>
      </div>
    </div>
  `
    )
    .join("");
}

function updateMissionSelectionUI(missionId) {
  const listEl = document.getElementById("mission-list");
  if (!listEl) return;
  listEl.querySelectorAll(".mission-card").forEach((card) => {
    card.classList.toggle("active", card.dataset.id === missionId);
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
    .map(
      (b) =>
        `<button class="seg-btn ${b.branch_id === state.activeBranchId ? "active" : ""}" data-branch="${b.branch_id}">${getBranchDisplayName(m, b)}</button>`
    )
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
      <input type="checkbox" ${state.hiddenPhases.has(idx) ? "" : "checked"} data-toggle-idx="${idx}" />
      <span class="phase-swatch" style="background:${ph.color}"></span>
      <span class="phase-label" title="${ph.name_cn} (${ph.name_en})">${pick(ph, "name_cn", "name_en")}</span>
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
  switchView("3d");
  const activeBranch = getActiveBranchData();
  const traj = activeBranch && activeBranch.trajectory;
  if (traj && Number.isFinite(jd)) {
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

  const massRows = [
    [t("kv_init_mass"), `${fmtNum(sc.initial_mass_kg)} kg`],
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
  if (typeof sc.main_thrust_n === "number" && typeof sc.initial_mass_kg === "number" && sc.initial_mass_kg > 0) {
    const a0 = sc.main_thrust_n / sc.initial_mass_kg;
    const ve = typeof sc.isp_s === "number" ? sc.isp_s * 9.80665 : null;
    massRows.push([
      t("kv_init_accel"),
      `${a0.toFixed(3)} m/s² (${(a0 / 9.80665).toFixed(4)} g)${ve ? ` / ${Math.round(ve).toLocaleString()} m/s` : ""}`,
    ]);
  }
  if (typeof sc.area_m2 === "number" && typeof sc.initial_mass_kg === "number" && sc.initial_mass_kg > 0) {
    const amr = sc.area_m2 / sc.initial_mass_kg;
    massRows.push([t("kv_area_amr"), `${sc.area_m2.toFixed(1)} m² / ${amr.toFixed(5)} m²/kg`]);
  }
  massRows.push([t("kv_cr_cd"), `${sc.cr ?? "—"} / ${sc.cd ?? "—"}${t("kv_cr_cd_note")}`]);

  // Derived mission-level engineering stats from true HPOP outputs
  const maneuvers = Array.isArray(m.maneuvers) ? m.maneuvers : [];
  const totalBurnDur = maneuvers.reduce((acc, b) => acc + (Number(b.burn_duration_s) || 0), 0);
  const totalGravLoss = maneuvers.reduce((acc, b) => acc + (Number(b.gravity_loss_ms) || 0), 0);
  const tr = m.trajectory || {};
  const primaryVArr = ((isMarsMission(m) || isOuterMission(m)) && tr.v_helio ? tr.v_helio : tr.v_eme2000) || [];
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
              return `<div class="stacked-seg clickable" data-jump-phase="${idx}" style="width:${pct.toFixed(2)}%;background:${p.color}" title="${name} · ${durTxt}"></div>`;
            })
            .join("")}
        </div>
      </div>`
    : "";

  const branchesList = Array.isArray(m.branches) && m.branches.length > 1 ? m.branches : [];
  const branchesCardHtml = branchesList.length
    ? `
    <div class="card">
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
                <span class="branch-dot" style="background:${b.color || "#38bdf8"}"></span>
                <div style="min-width:0;">
                  <div class="branch-name">${getBranchDisplayName(m, b)} <span class="badge ${b.is_primary ? "badge-cyan" : "badge-emerald"}" style="padding:1px 6px;font-size:10px;margin-left:4px;">${b.is_primary ? t("branch_primary_tag") : t("branch_sub_tag")}</span></div>
                  <div class="branch-meta">${typeof bTof === "number" ? bTof.toFixed(2) + " d" : "—"} · ${bPhases} ${t("unit_phases")} · ${bBurns} burns</div>
                </div>
              </div>
              <button type="button" class="jump-3d-btn" data-jump-branch="${b.branch_id}">${t("branch_view_3d")}</button>
            </div>`;
          })
          .join("")}
      </div>
    </div>`
    : "";

  const scImgExt = m.mission_id === "09_Queqiao2" ? "png" : "jpg";
  const scImg = m.spacecraft_image || {
    url: `./assets/spacecraft/${m.mission_id}.${scImgExt}`,
    tag_cn: t("sc_img_tag_default"),
    caption_cn: `${m.name_cn} (${m.name_en})`,
    caption_en: m.name_en,
    credit: m.agency,
    source_url: "",
  };

  const isEn = getLang() === "en";
  const marsMode = isMarsMission(m);
  const outerMode = isOuterMission(m);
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
    ? `<a class="sc-cap-credit" href="${scImg.source_url}" target="_blank" rel="noopener">${scCreditText} ↗</a>`
    : `<span class="sc-cap-credit">${scCreditText}</span>`;

  el.innerHTML = `
    <div class="dossier-hero">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${heroPrimary}${heroSecondary ? `<span class="hero-en">${heroSecondary}</span>` : ""}</h1>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <span class="badge ${m.converged ? "badge-emerald" : "badge-amber"}">${m.converged ? t("dossier_pass") : t("dossier_check")}</span>
          <button id="btn-back-3d" class="link-btn">${t("dossier_back_3d")}</button>
        </div>
      </div>
      <div class="hero-body">
        <div class="hero-info">
          <div class="hero-meta-row">
            <span class="meta-chip">${ico("agency")}${t("meta_agency")}<strong>${localizeDataText(m.country)} · ${localizeDataText(m.agency)}</strong></span>
            <span class="meta-chip">${ico("sat")}COSPAR <strong class="mono">${m.cospar_id}</strong></span>
            <span class="meta-chip">${ico("rocket")}${t("meta_lv")}<strong>${localizeDataText(m.launch_vehicle)}</strong></span>
            <span class="meta-chip">${ico("pin")}${t("meta_site")}<strong>${localizeDataText(m.launch_site)}</strong></span>
            <span class="meta-chip">${ico("calendar")}${t("meta_launch")}<strong class="mono">${m.launch_utc}</strong></span>
            <span class="meta-chip">${ico("orbit")}${t("meta_orbit_type")}<strong>${pick(m, "orbit_type_cn", "orbit_type_en")}</strong></span>
          </div>
          <p class="hero-desc">${localizeDescription(m)}</p>
        </div>
        <figure class="spacecraft-figure-card">
          <div class="spacecraft-img-wrap" id="dossier-sc-img-wrap" title="${t("sc_zoom_title")}">
            <img class="spacecraft-img" src="${scImg.url}" alt="${scCapMain}" loading="eager" />
            <span class="sc-img-tag">${scTag}</span>
            <button type="button" class="sc-zoom-btn" id="btn-sc-zoom">${t("sc_zoom_btn")}</button>
          </div>
          <figcaption class="spacecraft-caption">
            <div class="sc-cap-cn">${scCapMain}</div>
            <div class="sc-cap-meta">
              <span>${scCapSub}</span>
              ${creditHtml}
            </div>
          </figcaption>
        </figure>
      </div>
    </div>

    <div class="kpi-grid">
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_tof")}</div>
          <span class="kpi-icon">${ico("clock")}</span>
        </div>
        <div class="kpi-val">${typeof met.tof_days === "number" ? met.tof_days.toFixed(2) : "—"} d</div>
        <div class="kpi-sub">${t("kpi_tof_sub", { n: phases.length })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_dv")}</div>
          <span class="kpi-icon amber">${ico("flame")}</span>
        </div>
        <div class="kpi-val">${fmtNum(met.total_dv_ms)} m/s</div>
        <div class="kpi-sub">${totalGravLoss > 0 ? t("kpi_gloss_sub", { g: fmtNum(totalGravLoss, 1) }) : t("kpi_dv_sub", { v: fmtNum(met.spacecraft_dv_ms) })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${t("kpi_prop")}</div>
          <span class="kpi-icon rose">${ico("fuel")}</span>
        </div>
        <div class="kpi-val">${fmtNum(met.propellant_used_kg)} kg</div>
        <div class="kpi-sub">${t("kpi_prop_frac", { pct: propFracPct })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-head">
          <div class="kpi-label">${outerMode ? t("kpi_outer_dist") : marsMode ? t("kpi_min_alt_mars") : t("kpi_min_alt_lunar")}</div>
          <span class="kpi-icon emerald">${ico("altitude")}</span>
        </div>
        <div class="kpi-val">${outerMode ? `${fmtNum(met.final_dist_au, 2)} AU` : `${fmtNum(marsMode ? met.min_mars_alt_km : met.min_lunar_alt_km)} km`}</div>
        <div class="kpi-sub">${outerMode ? (met.science_orbit_label || "") : marsMode ? marsOrbitSub : lunarCoe}</div>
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

    <div class="two-col">
      <div class="card">
        <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("sat")}</span>${t("card_sc_params")}</span></div>
        <table class="kv-table">
          ${massRows.map(([k, v]) => `<tr><th>${k}</th><td>${v}</td></tr>`).join("")}
        </table>
        ${massBudgetHtml}
      </div>

      <div class="card">
        <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("cpu")}</span>${t("card_hpop")}</span></div>
        <table class="kv-table">
          <tr><th>${t("hpop_ephem")}</th><td>${localizeDataText(m.hpop_model.ephemeris)}</td></tr>
          <tr><th>${t("hpop_earth_g")}</th><td>${localizeDataText(m.hpop_model.earth_gravity)}</td></tr>
          <tr><th>${marsMode ? t("hpop_mars_g") : t("hpop_moon_g")}</th><td>${localizeDataText(marsMode ? (m.hpop_model.mars_gravity || "GMM-3 8×8") : m.hpop_model.moon_gravity)}</td></tr>
          <tr><th>${t("hpop_third")}</th><td>${localizeDataText(m.hpop_model.third_bodies)}</td></tr>
          <tr><th>${t("hpop_nongrav")}</th><td>${localizeDataText(m.hpop_model.non_gravitational)}</td></tr>
          <tr><th>${t("hpop_integ")}</th><td>${localizeDataText(m.hpop_model.integrator)}</td></tr>
          <tr><th>${t("kv_burn_totals")}</th><td>${Math.round(totalBurnDur).toLocaleString()} s / ${totalGravLoss.toFixed(1)} m/s</td></tr>
          <tr><th>${t("kv_traj_span")}</th><td>${trajStartUtc} → ${trajEndUtc} (${trajPts.toLocaleString()} pts)</td></tr>
        </table>
      </div>
    </div>

    ${branchesCardHtml}

    <div class="card">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("chart")}</span>${t("card_charts")}</span></div>
      <div class="charts-grid">
        <div class="chart-box">
          <div class="chart-title">${outerMode ? t("chart_dist_outer") : marsMode ? t("chart_dist_mars") : t("chart_dist_lunar")}</div>
          <canvas id="chart-dist" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${outerMode ? t("chart_vel_outer") : marsMode ? t("chart_vel_mars") : t("chart_vel_lunar")}</div>
          <canvas id="chart-vel" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${marsMode ? t("chart_alt_mars") : t("chart_alt_lunar")}</div>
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

    <div class="card">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("check")}</span>${t("card_benchmarks")}</span></div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead><tr><th>${t("th_metric")}</th><th>${t("th_hist")}</th><th>${t("th_recon")}</th></tr></thead>
          <tbody>
            ${m.benchmarks
              .map((b) => `<tr><td><strong>${localizeDataText(pick(b, "metric", "metric_en", b.metric))}</strong></td><td class="mono">${localizeDataText(b.historical)}</td><td class="mono" style="color:var(--emerald)">${localizeDataText(b.reconstructed)}</td></tr>`)
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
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
                  <td><strong>${localizeDataText(b.name)}</strong></td>
                  <td>${localizeDataText(b.engine_name)}</td>
                  <td class="mono">${b.ignition_utc}</td>
                  <td class="mono">${b.burn_duration_s}</td>
                  <td class="mono" style="color:var(--amber)">${b.dv_mag_ms}</td>
                  <td class="mono">${b.gravity_loss_ms}</td>
                  <td class="mono">${b.propellant_used_kg}</td>
                  <td><button type="button" class="jump-3d-btn" data-jump-jd="${b.jd}">${t("btn_jump_3d")}</button></td>
                </tr>`
                    )
                    .join("")
                : `<tr><td colspan="9" style="text-align:center;color:var(--text-2);">${t("mv_empty")}</td></tr>`
            }
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("layers")}</span>${t("card_phases", { n: phases.length })}</span></div>
      ${phaseTimelineHtml}
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>${t("th_ph_name")}</th><th>${t("th_ph_start")}</th><th>${t("th_ph_end")}</th><th>${t("th_ph_dur")}</th><th>${t("th_ph_rearth")}</th><th>${outerMode ? t("th_ph_rsun") : marsMode ? t("th_ph_rmars") : t("th_ph_rmoon")}</th><th>${t("th_ph_mass")}</th><th>${t("th_action")}</th>
            </tr>
          </thead>
          <tbody>
            ${phases
              .map((p, idx) => {
                const fb = phaseStatsFallback.get(p.index !== undefined ? p.index : idx) || {};
                const minE = p.min_r_earth_km ?? fb.min_r_earth_km;
                const maxE = p.max_r_earth_km ?? fb.max_r_earth_km;
                const minM = outerMode ? p.min_r_sun_au : marsMode ? (p.min_r_mars_km ?? p.min_r_moon_km ?? fb.min_r_moon_km) : (p.min_r_moon_km ?? fb.min_r_moon_km);
                const maxM = outerMode ? p.max_r_sun_au : marsMode ? (p.max_r_mars_km ?? p.max_r_moon_km ?? fb.max_r_moon_km) : (p.max_r_moon_km ?? fb.max_r_moon_km);
                const m0 = p.mass_start_kg ?? fb.mass_start_kg;
                const m1 = p.mass_end_kg ?? fb.mass_end_kg;
                const dur = typeof p.duration_h === "number" ? p.duration_h.toFixed(2) : "—";
                return `
              <tr>
                <td><span class="phase-swatch" style="display:inline-block;margin-right:6px;background:${p.color}"></span><strong>${pick(p, "name_cn", "name_en")}</strong></td>
                <td class="mono">${(p.start_utc || "").slice(0, 19)}Z</td>
                <td class="mono">${(p.end_utc || "").slice(0, 19)}Z</td>
                <td class="mono">${dur}</td>
                <td class="mono">${fmtInt(minE)} ~ ${fmtInt(maxE)}</td>
                <td class="mono">${fmtInt(minM)} ~ ${fmtInt(maxM)}</td>
                <td class="mono">${fmtNum(m0)} → ${fmtNum(m1)}</td>
                <td><button type="button" class="jump-3d-btn" data-jump-phase="${idx}">${t("btn_jump_3d")}</button></td>
              </tr>`;
              })
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title"><span class="card-title-left"><span class="card-ico">${ico("book")}</span>${t("card_refs")}</span></div>
      <ul class="ref-list">
        ${m.references.map((r) => `<li>${ico("book")} <a href="${r.url}" target="_blank" rel="noopener">${localizeDataText(r.title)}</a></li>`).join("")}
      </ul>
    </div>
  `;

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
    const tDays = tr.jd.map((j) => j - tr.jd[0]);
    const vEci = ((marsMode || outerMode) && tr.v_helio ? tr.v_helio : tr.v_eme2000).map((v) => Math.hypot(v[0], v[1], v[2]));
    const vLci = (marsMode && tr.v_mci ? tr.v_mci : tr.v_lci).map((v) => Math.hypot(v[0], v[1], v[2]));

    const cDist = document.getElementById("chart-dist");
    const cVel = document.getElementById("chart-vel");
    const cAlt = document.getElementById("chart-alt");
    const cMass = document.getElementById("chart-mass");
    const cDvBar = document.getElementById("chart-dv-bar");
    if (cDist) {
      if (outerMode && tr.r_sun_km) {
        const rSunAu = tr.r_sun_km.map((v) => v / AU_KM);
        drawLineChart(cDist, tDays, [
          { label: "r_Sun", color: "#38bdf8", data: rSunAu, unit: "AU" },
        ], "AU");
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
      if (outerMode) {
        drawLineChart(cVel, tDays, [
          { label: "v_HELIO", color: "#34d399", data: vEci },
        ], "km/s");
      } else {
        drawLineChart(cVel, tDays, [
          { label: marsMode ? "v_HELIO" : "v_ECI", color: "#34d399", data: vEci },
          { label: marsMode ? "v_MCI" : "v_LCI", color: "#a78bfa", data: vLci },
        ], "km/s");
      }
    }
    if (cAlt) {
      if (outerMode && tr.r_jupiter_km) {
        const minGiantAu = tr.r_jupiter_km.map((rj, idx) =>
          Math.min(rj, tr.r_saturn_km[idx], tr.r_uranus_km[idx], tr.r_neptune_km[idx]) / AU_KM
        );
        drawLineChart(cAlt, tDays, [
          { label: "r_NearestGiant", color: "#f59e0b", data: minGiantAu },
        ], "AU");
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

function openSpacecraftLightbox(scImg) {
  const modal = document.getElementById("sc-lightbox");
  const img = document.getElementById("sc-lightbox-img");
  const capCn = document.getElementById("sc-lightbox-cap-cn");
  const capEn = document.getElementById("sc-lightbox-cap-en");
  const creditEl = document.getElementById("sc-lightbox-credit");
  if (!modal || !img) return;
  const isEn = getLang() === "en";
  const mainCap = isEn ? (scImg.caption_en || scImg.caption_cn || "") : (scImg.caption_cn || scImg.caption_en || "");
  const subCap = isEn ? "" : (scImg.caption_en || "");
  const creditTxt = localizeDataText(scImg.credit || "");
  img.src = scImg.url;
  img.alt = mainCap;
  capCn.textContent = mainCap;
  capEn.textContent = subCap;
  if (scImg.source_url) {
    creditEl.innerHTML = `<a href="${scImg.source_url}" target="_blank" rel="noopener">${creditTxt} ↗</a>`;
  } else {
    creditEl.textContent = creditTxt;
  }
  modal.classList.remove("hidden");
}

function closeSpacecraftLightbox() {
  const modal = document.getElementById("sc-lightbox");
  if (modal) modal.classList.add("hidden");
}

function closeShortcutsModal() {
  dom.shortcutsModal?.classList.add("hidden");
}

function toggleShortcutsModal() {
  if (!dom.shortcutsModal) return;
  dom.shortcutsModal.classList.toggle("hidden");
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
    url.searchParams.set("view", state.activeView);
    url.searchParams.set("lang", getLang());
    history.replaceState(null, "", url.toString());
  } catch {
    // Ignore history API errors in restricted contexts
  }
}

function setSidebarCollapsed(collapsed, persist = true) {
  state.sidebarCollapsed = collapsed;
  dom.workspace?.classList.toggle("sidebar-collapsed", collapsed);
  dom.btnToggleSidebar?.classList.toggle("active", !collapsed);
  if (persist) {
    try {
      localStorage.setItem("astraea_sidebar_collapsed", collapsed ? "1" : "0");
    } catch {
      // Ignore storage errors
    }
  }
  onResize();
  setTimeout(onResize, 240);
}

dom.btnToggleSidebar?.addEventListener("click", () => {
  setSidebarCollapsed(!state.sidebarCollapsed);
});

window.addEventListener("keydown", (e) => {
  if (e.key === "Escape") {
    closeSpacecraftLightbox();
    closeShortcutsModal();
    return;
  }
  const tag = (e.target && e.target.tagName) || "";
  if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey || e.altKey) {
    return;
  }
  const key = e.key;
  if (key === "?" || key.toLowerCase() === "h") {
    e.preventDefault();
    toggleShortcutsModal();
  } else if (key === " ") {
    e.preventDefault();
    state.playing = !state.playing;
    playBtn.textContent = state.playing ? "❚❚" : "▶";
  } else if (key === "ArrowLeft" || key === "ArrowRight") {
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
    const list = getFilteredCatalog();
    if (list.length > 1) {
      const idx = list.findIndex((m) => m.mission_id === state.activeMissionId);
      const nextIdx = (idx + (key === "]" ? 1 : -1) + list.length) % list.length;
      selectMission(list[nextIdx].mission_id);
    }
  } else if (state.activeView === "3d" && ["1", "2", "3", "4"].includes(key)) {
    const marsMode = isMarsMission(state.missionData);
    const map = { "1": "overview", "2": "earth", "3": marsMode ? "mars" : "moon", "4": "sc" };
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
          <h1 class="hero-title">${titlePrimary}${titleSecondary ? `<span class="hero-en">${titleSecondary}</span>` : ""}</h1>
          <div class="hero-meta-row"><span>${sub}</span></div>
        </div>
        <span class="badge badge-cyan">${t("loading_badge")}</span>
      </div>
    </div>
  `;
}

function renderDossierError(missionId, err) {
  const el = document.getElementById("dossier-content");
  if (!el) return;
  el.innerHTML = `
    <div class="dossier-hero">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${t("err_title")}<span class="hero-en">${missionId}</span></h1>
        </div>
        <button id="btn-retry-mission" class="link-btn">${t("err_retry")}</button>
      </div>
      <p class="hero-desc">${t("err_desc")} <code>./data/missions/${missionId}.json</code>: ${String(err && err.message ? err.message : err)}</p>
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
    console.error("Failed to rebuild 3D orbit scene:", err);
  }
}

async function selectMission(missionId, opts = {}) {
  if (!missionId) return;
  const token = ++state.missionLoadToken;

  if (state.activeFetchController) {
    state.activeFetchController.abort();
    state.activeFetchController = null;
  }

  closeSpacecraftLightbox();
  hideSceneError();
  state.activeMissionId = missionId;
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
  const marsMode = isMarsMission(data);
  const outerMode = isOuterMission(data);
  const marsFrames = new Set(["HELIO", "MCI", "EME2000"]);
  const outerFrames = new Set(["HELIO", "EME2000"]);
  const lunarFrames = new Set(["EME2000", "LCI", "SYNODIC", "SE_SYNODIC"]);
  const allowedFrames = outerMode ? outerFrames : marsMode ? marsFrames : lunarFrames;
  document.querySelectorAll("#frame-switcher .seg-btn").forEach((btn) => {
    const f = btn.dataset.frame;
    btn.style.display = allowedFrames.has(f) ? "" : "none";
  });
  document.querySelectorAll("[data-cam]").forEach((btn) => {
    const c = btn.dataset.cam;
    if (c === "sun") btn.style.display = (marsMode || outerMode) ? "" : "none";
    if (c === "mars") btn.style.display = marsMode ? "" : "none";
    if (c === "moon") btn.style.display = (marsMode || outerMode) ? "none" : "";
    if (c === "jupiter" || c === "saturn" || c === "uranus" || c === "neptune") {
      btn.style.display = outerMode ? "" : "none";
    }
  });
  if (opts.preferredFrame && allowedFrames.has(opts.preferredFrame)) {
    state.frame = opts.preferredFrame;
  } else {
    if ((marsMode || outerMode) && (!allowedFrames.has(state.frame) || state.frame === "EME2000")) state.frame = "HELIO";
    if (!marsMode && !outerMode && !lunarFrames.has(state.frame)) state.frame = "EME2000";
  }
  document.querySelectorAll("#frame-switcher .seg-btn").forEach((b) => {
    b.classList.toggle("active", b.dataset.frame === state.frame);
  });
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
  } else {
    state.dirty3D = false;
    sync3DSceneFromMissionData();
  }
}

function switchView(view) {
  state.activeView = view;
  document.getElementById("tab-3d").classList.toggle("active", view === "3d");
  document.getElementById("tab-dossier").classList.toggle("active", view === "dossier");
  document.getElementById("view-3d").classList.toggle("active", view === "3d");
  document.getElementById("view-dossier").classList.toggle("active", view === "dossier");
  syncUrlParams();
  if (view === "dossier") {
    if (state.missionData && state.missionData.mission_id === state.activeMissionId) {
      renderDossier();
    } else if (state.activeMissionId) {
      const catItem = state.catalog.find((m) => m.mission_id === state.activeMissionId);
      renderDossierLoading(catItem);
    }
  } else {
    onResize();
    if (state.dirty3D && state.missionData) {
      state.dirty3D = false;
      sync3DSceneFromMissionData();
    }
  }
}

// ==================== UI EVENT BINDINGS ====================
document.getElementById("mission-list").addEventListener("click", (e) => {
  const card = e.target.closest(".mission-card");
  if (card && card.dataset.id) {
    selectMission(card.dataset.id);
  }
});
document.getElementById("tab-3d").addEventListener("click", () => switchView("3d"));
document.getElementById("tab-dossier").addEventListener("click", () => switchView("dossier"));
document.getElementById("btn-open-dossier").addEventListener("click", () => switchView("dossier"));

document.querySelectorAll(".pill").forEach((btn) => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".pill").forEach((b) => b.classList.remove("active"));
    btn.classList.add("active");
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
    document.querySelectorAll("#frame-switcher .seg-btn").forEach((b) => b.classList.remove("active"));
    btn.classList.add("active");
    state.frame = btn.dataset.frame;
    rebuildOrbitScene();
    focusCamera("overview");
  });
});

document.querySelectorAll("[data-cam]").forEach((btn) => {
  btn.addEventListener("click", () => focusCamera(btn.dataset.cam));
});

document.getElementById("btn-scale").addEventListener("click", (e) => {
  state.visualScale = !state.visualScale;
  e.target.classList.toggle("toggle-on", !state.visualScale);
  e.target.textContent = state.visualScale ? t("scale_visual") : t("scale_true");
  updateBodyScales();
});

document.getElementById("btn-burns").addEventListener("click", (e) => {
  state.showBurns = !state.showBurns;
  e.target.classList.toggle("toggle-on", state.showBurns);
  burnMeshes.forEach((m) => (m.visible = state.showBurns));
});

document.getElementById("btn-atmo").addEventListener("click", (e) => {
  state.showAtmosphere = !state.showAtmosphere;
  e.target.classList.toggle("toggle-on", state.showAtmosphere);
  earthAtmoGroup.visible = state.showAtmosphere;
  marsAtmoGroup.visible = state.showAtmosphere;
});

function setPhasePanelVisible(visible) {
  state.showPhasePanel = visible;
  document.getElementById("hud-phase-panel").classList.toggle("is-hidden", !visible);
  document.getElementById("btn-phase-panel").classList.toggle("toggle-on", visible);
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
playBtn.textContent = "❚❚";
playBtn.addEventListener("click", () => {
  state.playing = !state.playing;
  playBtn.textContent = state.playing ? "❚❚" : "▶";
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
  const w = container.clientWidth || window.innerWidth - (state.sidebarCollapsed ? 0 : 296);
  const h = container.clientHeight || window.innerHeight - 56;
  camera.aspect = Math.max(0.1, w / Math.max(1, h));
  camera.updateProjectionMatrix();
  renderer.setSize(w, h);
  if (state.activeView === "dossier") {
    clearTimeout(resizeChartTimer);
    resizeChartTimer = setTimeout(() => {
      ["chart-dist", "chart-vel", "chart-alt", "chart-mass"].forEach((id) => {
        const c = document.getElementById(id);
        const st = c && chartStateMap.get(c);
        if (st) drawLineChart(c, st.xVals, st.seriesList, st.yUnit, -1);
      });
      const cBar = document.getElementById("chart-dv-bar");
      const mvs = cBar && barChartStateMap.get(cBar);
      if (mvs) drawBurnBarChart(cBar, mvs);
    }, 120);
  }
}
window.addEventListener("resize", onResize);

let lastTime = performance.now();
function animate(now) {
  requestAnimationFrame(animate);
  const dt = Math.min(0.05, (now - lastTime) / 1000);
  lastTime = now;

  if (document.hidden) return;

  // Smooth ease-out cubic camera transition
  if (cameraTransition) {
    const u = Math.min(1, (now - cameraTransition.startTime) / cameraTransition.duration);
    const ease = 1 - Math.pow(1 - u, 3);
    controls.target.lerpVectors(cameraTransition.fromTarget, cameraTransition.toTarget, ease);
    camera.position.lerpVectors(cameraTransition.fromPos, cameraTransition.toPos, ease);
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

  if (state.playing && state.missionData && state.activeView === "3d") {
    const activeBranch = getActiveBranchData();
    const traj = activeBranch && activeBranch.trajectory;
    if (traj && traj.jd && traj.jd.length >= 2) {
      const { totalDays } = getBranchTimeInfo(traj);
      // 1x = 1 day of physical mission time per wall-clock second
      state.progress += (dt * state.speed) / totalDays;
      if (state.progress >= 1.0) state.progress %= 1.0;
      updateAtProgress();
    }
  }

  controls.update();
  skyGroup.position.copy(camera.position);
  if (state.activeView === "3d") {
    updateBodyScales();
    updateViewDependentScales();
    renderer.render(scene, camera);
  }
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
  if (state.missionData) {
    updateMissionHeaderUI(state.missionData);
    renderBranchSwitcher();
    renderPhaseLegend();
    renderTimelineMarkers();
    updateAtProgress();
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
  try {
    if (localStorage.getItem("astraea_sidebar_collapsed") === "1") {
      setSidebarCollapsed(true, false);
    } else {
      dom.btnToggleSidebar?.classList.add("active");
    }
  } catch {
    dom.btnToggleSidebar?.classList.add("active");
  }
  const scaleBtn = document.getElementById("btn-scale");
  if (scaleBtn) scaleBtn.textContent = state.visualScale ? t("scale_visual") : t("scale_true");
  onResize();
  const resp = await fetch("./data/catalog.json");
  const payload = await resp.json();
  state.catalog = payload.missions || [];
  renderMissionList();

  const params = new URLSearchParams(window.location.search);
  const qMission = params.get("mission");
  const qView = params.get("view");
  const qFrame = (params.get("frame") || "").toUpperCase();

  if (qView === "dossier") {
    state.activeView = "dossier";
    document.getElementById("tab-3d").classList.remove("active");
    document.getElementById("tab-dossier").classList.add("active");
    document.getElementById("view-3d").classList.remove("active");
    document.getElementById("view-dossier").classList.add("active");
  }

  if (state.catalog.length > 0) {
    const preferred =
      (qMission && state.catalog.find((m) => m.mission_id.toLowerCase() === qMission.toLowerCase())) ||
      state.catalog.find((m) => m.mission_id === "APOLLO_11") ||
      state.catalog[0];
    await selectMission(preferred.mission_id, { preferredFrame: qFrame || null });
  }
  animate(performance.now());
}

init().catch((err) => {
  console.error("Failed to initialize ASTRAEA (星轨志) 3D WebUI:", err);
  document.getElementById("hdr-mission-badge").textContent = t("init_err_badge");
});
