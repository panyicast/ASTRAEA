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
  pick,
  setLang,
  t,
} from "./i18n.js?v=1";

const R_EARTH_KM = 6378.137;
const R_MOON_KM = 1737.4;
const R_MARS_KM = 3396.19;
const AU_KM = 149597870.7;
const KM_PER_UNIT = 10000.0; // 1 scene unit = 10,000 km (Earth/Moon/Mars-centered)
const KM_PER_UNIT_HELIO = 10000000.0; // 1 scene unit = 10,000,000 km in Heliocentric ICRF

function isMarsMission(m) {
  return !!(m && (m.domain === "mars" || m.category === "mars"));
}

function getKmPerUnit() {
  return state.frame === "HELIO" ? KM_PER_UNIT_HELIO : KM_PER_UNIT;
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
  dirty3D: false,
  missionLoadToken: 0,
  activeFetchController: null,
  missionCache: new Map(),
};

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
  const trueRE = R_EARTH_KM / KM_PER_UNIT; // 0.6378137
  const trueRM = R_MOON_KM / KM_PER_UNIT;  // 0.17374
  const trueRMars = R_MARS_KM / KM_PER_UNIT; // 0.339619

  if (state.frame === "HELIO") {
    sunBodyGroup.visible = true;
    sunSprite.visible = false;
    earthGroup.visible = true;
    moonGroup.visible = false;
    marsGroup.visible = true;
    earthGroup.scale.setScalar(0.55);
    marsGroup.scale.setScalar(0.45);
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
    return { earth: re, moon: re, mars: rma };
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
  if (state.frame === "EME2000" && !isMarsMission(m)) {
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

  // In HELIO, draw Earth & Mars real DE440s heliocentric orbit rings
  if (state.frame === "HELIO") {
    const earthRingPts = (m.helio_orbits?.earth || traj.r_earth_helio || []).map((v) => astroToThree(v));
    const marsRingPts = (m.helio_orbits?.mars || traj.r_mars_helio || []).map((v) => astroToThree(v));
    if (earthRingPts.length >= 2) {
      const eLine = new THREE.Line(
        new THREE.BufferGeometry().setFromPoints(earthRingPts),
        new THREE.LineDashedMaterial({ color: 0x38bdf8, dashSize: 0.8, gapSize: 0.5, transparent: true, opacity: 0.45 })
      );
      eLine.computeLineDistances();
      moonOrbitGroup.add(eLine);
    }
    if (marsRingPts.length >= 2) {
      const maLine = new THREE.Line(
        new THREE.BufferGeometry().setFromPoints(marsRingPts),
        new THREE.LineDashedMaterial({ color: 0xf97316, dashSize: 0.9, gapSize: 0.5, transparent: true, opacity: 0.52 })
      );
      maLine.computeLineDistances();
      moonOrbitGroup.add(maLine);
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
  const worldPos = astroToThree(posKm);
  craftState.group.position.copy(worldPos);

  const pIdx = traj.phase_idx[i0];
  const ph = (phases || mission.phases)[pIdx] || { name_cn: "—", color: "#94a3b8", phase: "" };
  const ve = traj.v_eme2000[i0];
  const vl = traj.v_lci[i0];
  const vh = (traj.v_helio || traj.v_eme2000)[i0];
  const vm = (traj.v_mci || traj.v_lci)[i0];

  if (state.frame === "HELIO") {
    _dirVec.copy(astroToThree(vh));
  } else if (state.frame === "MCI") {
    _dirVec.copy(astroToThree(vm));
  } else if (state.frame === "LCI") {
    _dirVec.copy(astroToThree(vl));
  } else if (state.frame === "SYNODIC" || state.frame === "SE_SYNODIC") {
    const j0 = Math.max(0, i0 - 1);
    const j1 = Math.min(n - 1, i0 + 1);
    _dirVec.copy(astroToThree(getPointPos(traj, j1, state.frame))).sub(astroToThree(getPointPos(traj, j0, state.frame)));
  } else {
    _dirVec.copy(astroToThree(ve));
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
  earthGroup.position.copy(astroToThree(lerp3(em0.earth, em1.earth)));
  moonGroup.position.copy(astroToThree(lerp3(em0.moon, em1.moon)));
  marsGroup.position.copy(astroToThree(lerp3(em0.mars, em1.mars)));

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

  _sunDirThree.copy(astroToThree(sunDirFrame)).normalize();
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

  // Update Live Telemetry HUD
  const marsMode = isMarsMission(m);
  const rEarth = traj.r_earth_km[i0] + (traj.r_earth_km[i1] - traj.r_earth_km[i0]) * t;
  const rMoon = traj.r_moon_km[i0] + (traj.r_moon_km[i1] - traj.r_moon_km[i0]) * t;
  const mass = traj.mass_kg[i0] + (traj.mass_kg[i1] - traj.mass_kg[i0]) * t;
  const vEci = Math.hypot(ve[0], ve[1], ve[2]);
  const vLci = Math.hypot(vl[0], vl[1], vl[2]);
  const metDays = jd - traj.jd[0];
  const metDigits = state.speed < 0.1 ? 3 : 2;

  document.getElementById("t-utc").textContent = formatInterpolatedUtc(traj.utc[i0], jd - traj.jd[i0]);
  document.getElementById("t-phase").innerHTML = `<span class="phase-swatch" style="background:${ph.color}"></span>${pick(ph, "name_cn", "name_en")}`;
  if (marsMode && traj.r_mars_km) {
    const rMars = traj.r_mars_km[i0] + (traj.r_mars_km[i1] - traj.r_mars_km[i0]) * t;
    const rSun = traj.r_sun_km ? traj.r_sun_km[i0] + (traj.r_sun_km[i1] - traj.r_sun_km[i0]) * t : AU_KM;
    const vHelio = Math.hypot(vh[0], vh[1], vh[2]);
    const vMci = Math.hypot(vm[0], vm[1], vm[2]);
    document.getElementById("lbl-rearth").textContent = t("telem_rearth_mars");
    document.getElementById("lbl-rmoon").textContent = t("telem_rmoon_mars");
    document.getElementById("lbl-vel").textContent = t("telem_vel_mars");
    const reTxt = rEarth >= 1e6 ? `${(rEarth / 1e6).toFixed(2)}M km` : `${Math.round(rEarth).toLocaleString()} km`;
    document.getElementById("t-rearth").textContent = `${(rSun / AU_KM).toFixed(3)} AU / ${reTxt}`;
    document.getElementById("t-rmoon").textContent = `${Math.round(rMars).toLocaleString()} / ${Math.round(rMars - R_MARS_KM).toLocaleString()} km`;
    document.getElementById("t-vel").textContent = `${vHelio.toFixed(3)} / ${vMci.toFixed(3)} km/s`;
  } else {
    document.getElementById("lbl-rearth").textContent = t("telem_rearth_lunar");
    document.getElementById("lbl-rmoon").textContent = t("telem_rmoon_lunar");
    document.getElementById("lbl-vel").textContent = t("telem_vel_lunar");
    document.getElementById("t-rearth").textContent = `${Math.round(rEarth).toLocaleString()} / ${Math.round(rEarth - R_EARTH_KM).toLocaleString()} km`;
    document.getElementById("t-rmoon").textContent = `${Math.round(rMoon).toLocaleString()} / ${Math.round(rMoon - R_MOON_KM).toLocaleString()} km`;
    document.getElementById("t-vel").textContent = `${vEci.toFixed(3)} / ${vLci.toFixed(3)} km/s`;
  }
  document.getElementById("t-mass").textContent = `${mass.toLocaleString(undefined, { maximumFractionDigits: 1 })} kg`;
  document.getElementById("pb-met").textContent = `MET +${metDays.toFixed(metDigits)} d (${(state.progress * 100).toFixed(1)}%)`;

  const scrubber = document.getElementById("time-scrubber");
  scrubber.value = String(Math.round(state.progress * 10000));

  // Highlight active phase in legend & nearby timeline marker
  document.querySelectorAll(".phase-item").forEach((el) => {
    el.classList.toggle("active-phase", Number(el.dataset.phaseIdx) === pIdx);
  });
  document.querySelectorAll(".tl-marker").forEach((el) => {
    const mp = Number(el.dataset.progress);
    el.classList.toggle("tl-active", Math.abs(mp - state.progress) < 0.015);
  });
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
    const shortName = (b.name || "Burn").split(/[\s(（]/)[0].slice(0, 10);
    events.push({
      progress: jdToProgress(traj, b.jd),
      label: shortName,
      title: `🔥 ${b.name}\n${(b.ignition_utc || "").replace("T", " ").slice(0, 19)}Z\nΔv: ${b.dv_mag_ms} m/s · ${t("tt_duration")}: ${b.burn_duration_s} s · ${t("tt_prop")}: ${b.propellant_used_kg} kg`,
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

  host.querySelectorAll(".tl-marker").forEach((el) => {
    el.addEventListener("click", () => {
      state.progress = Number(el.dataset.progress);
      updateAtProgress();
    });
  });
}

function focusCamera(mode) {
  state.trackSpacecraft = mode === "sc";
  hasLastTrackedPos = false;
  if (mode === "sun") {
    controls.target.set(0, 0, 0);
    camera.position.set(0, 26, 36);
  } else if (mode === "earth") {
    controls.target.copy(earthGroup.position);
    const off = state.frame === "HELIO" ? new THREE.Vector3(3.5, 2.5, 4.5) : new THREE.Vector3(2.2, 1.5, 2.8);
    camera.position.copy(earthGroup.position).add(off);
  } else if (mode === "moon") {
    controls.target.copy(moonGroup.position);
    const offset = state.frame === "LCI" ? new THREE.Vector3(1.1, 0.8, 1.5) : new THREE.Vector3(1.6, 1.1, 2.0);
    camera.position.copy(moonGroup.position).add(offset);
  } else if (mode === "mars") {
    controls.target.copy(marsGroup.position);
    const off = state.frame === "MCI" ? new THREE.Vector3(1.8, 1.3, 2.4) : new THREE.Vector3(3.5, 2.5, 4.5);
    camera.position.copy(marsGroup.position).add(off);
  } else if (mode === "sc") {
    controls.target.copy(scGroup.position);
    camera.position.copy(scGroup.position).add(new THREE.Vector3(0.24, 0.16, 0.30));
    _lastTrackedPos.copy(scGroup.position);
    hasLastTrackedPos = true;
  } else {
    // Overview
    if (state.frame === "HELIO") {
      controls.target.set(0, 0, 0);
      camera.position.set(0, 32, 46);
    } else if (state.frame === "MCI") {
      controls.target.set(0, 0, 0);
      camera.position.set(6.5, 5.2, 9.5);
    } else if (state.frame === "LCI") {
      controls.target.set(0, 0, 0);
      camera.position.set(2.4, 1.8, 3.2);
    } else if (state.frame === "SYNODIC") {
      controls.target.set(19, 0, 0);
      camera.position.set(19, 36, 44);
    } else if (state.frame === "SE_SYNODIC") {
      controls.target.set(0, 0, 0);
      camera.position.set(0, 140, 220);
    } else {
      controls.target.set(0, 0, 0);
      camera.position.set(32, 26, 48);
    }
  }
  controls.update();
  updateBodyScales();
}

// Raycaster for Burn Marker Hover Tooltip
const raycaster = new THREE.Raycaster();
const mouseNDC = new THREE.Vector2();
const tooltip = document.getElementById("scene-tooltip");

renderer.domElement.addEventListener("pointermove", (ev) => {
  if (!state.showBurns || burnMeshes.length === 0) {
    tooltip.classList.add("hidden");
    return;
  }
  const rect = renderer.domElement.getBoundingClientRect();
  mouseNDC.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
  mouseNDC.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
  raycaster.setFromCamera(mouseNDC, camera);
  const hits = raycaster.intersectObjects(burnMeshes, false);
  if (hits.length > 0) {
    const b = hits[0].object.userData.burn;
    tooltip.innerHTML = `
      <div style="font-weight:700;color:#fbbf24;margin-bottom:3px;">🔥 ${b.name}</div>
      <div class="mono" style="font-size:11px;color:#cbd5e1;">${b.ignition_utc}</div>
      <div style="margin-top:4px;">${t("tt_engine")}${b.engine_name}</div>
      <div class="mono">Δv: ${b.dv_mag_ms} m/s · ${t("tt_duration")}: ${b.burn_duration_s} s · ${t("tt_prop")}: ${b.propellant_used_kg} kg</div>
    `;
    tooltip.style.left = `${ev.clientX - rect.left + 14}px`;
    tooltip.style.top = `${ev.clientY - rect.top + 14}px`;
    tooltip.classList.remove("hidden");
  } else {
    tooltip.classList.add("hidden");
  }
});

// ==================== SIDEBAR & PHASE LEGEND ====================
function renderMissionList() {
  const listEl = document.getElementById("mission-list");
  const q = state.search.trim().toLowerCase();
  const filtered = state.catalog.filter((m) => {
    if (state.filter !== "all" && m.category !== state.filter) return false;
    if (!q) return true;
    return (
      m.name_cn.toLowerCase().includes(q) ||
      m.name_en.toLowerCase().includes(q) ||
      String(m.year).includes(q) ||
      (m.orbit_type_cn || "").toLowerCase().includes(q) ||
      (m.orbit_type_en || "").toLowerCase().includes(q)
    );
  });

  const isEn = getLang() === "en";
  document.getElementById("mission-count").textContent = String(filtered.length);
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

  el.querySelectorAll(".phase-item").forEach((row) => {
    row.addEventListener("click", () => {
      const idx = Number(row.dataset.phaseIdx);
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
function drawLineChart(canvas, xVals, seriesList, yUnit) {
  const ctx = canvas.getContext("2d");
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = canvas.clientWidth || 320;
  const h = canvas.clientHeight || 170;
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  ctx.scale(dpr, dpr);

  ctx.clearRect(0, 0, w, h);
  const padL = 52, padR = 14, padT = 14, padB = 26;
  const pw = w - padL - padR;
  const ph = h - padT - padB;

  let yMin = Infinity, yMax = -Infinity;
  seriesList.forEach((s) => {
    for (const v of s.data) {
      if (v < yMin) yMin = v;
      if (v > yMax) yMax = v;
    }
  });
  if (yMax <= yMin) { yMax = yMin + 1; }
  const yPad = (yMax - yMin) * 0.08;
  yMin = Math.max(0, yMin - yPad);
  yMax += yPad;

  const xMin = xVals[0], xMax = xVals[xVals.length - 1] || 1;
  const xSpan = Math.max(xMax - xMin, 1e-6);

  // Grid lines & Y labels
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
    const val = yMin + (yMax - yMin) * frac;
    const txt = val >= 10000 ? (val / 1000).toFixed(0) + "k" : val >= 100 ? val.toFixed(0) : val.toFixed(1);
    ctx.fillText(txt, 4, y + 3);
  }

  // X labels
  ctx.fillText(`0 d`, padL, h - 7);
  ctx.fillText(`${(xSpan * 0.5).toFixed(1)} d`, padL + pw * 0.45, h - 7);
  ctx.fillText(`${xSpan.toFixed(1)} d`, w - padR - 36, h - 7);

  // Plot series
  seriesList.forEach((s) => {
    ctx.strokeStyle = s.color;
    ctx.lineWidth = 1.8;
    ctx.beginPath();
    s.data.forEach((v, idx) => {
      const x = padL + ((xVals[idx] - xMin) / xSpan) * pw;
      const y = padT + ph * (1 - (v - yMin) / (yMax - yMin));
      if (idx === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    });
    ctx.stroke();
  });

  // Legend top-right
  let lx = padL + 6;
  seriesList.forEach((s) => {
    ctx.fillStyle = s.color;
    ctx.fillRect(lx, 3, 9, 3);
    ctx.fillStyle = "#cbd5e1";
    ctx.fillText(`${s.label} (${yUnit})`, lx + 13, 8);
    lx += 110;
  });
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
    [t("kv_main_prop"), sc.engine_name || "—"],
    [t("kv_thrust_isp"), `${fmtNum(sc.main_thrust_n)} N / ${sc.isp_s ?? "—"} s`],
    [t("kv_cr_cd"), `${sc.cr ?? "—"} / ${sc.cd ?? "—"}${t("kv_cr_cd_note")}`]
  );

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
  const heroPrimary = isEn ? m.name_en : m.name_cn;
  const heroSecondary = isEn ? m.name_cn : m.name_en;
  const scTag = isEn ? (scImg.tag_en || t("sc_img_tag_default")) : (scImg.tag_cn || t("sc_img_tag_default"));
  const scCapMain = isEn ? (scImg.caption_en || scImg.caption_cn) : (scImg.caption_cn || scImg.caption_en);
  const scCapSub = isEn ? (scImg.caption_cn || "") : (scImg.caption_en || "");

  const creditHtml = scImg.source_url
    ? `<a class="sc-cap-credit" href="${scImg.source_url}" target="_blank" rel="noopener">${scImg.credit} ↗</a>`
    : `<span class="sc-cap-credit">${scImg.credit}</span>`;

  el.innerHTML = `
    <div class="dossier-hero">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${heroPrimary}<span class="hero-en">${heroSecondary}</span></h1>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <span class="badge ${m.converged ? "badge-emerald" : "badge-amber"}">${m.converged ? t("dossier_pass") : t("dossier_check")}</span>
          <button id="btn-back-3d" class="link-btn">${t("dossier_back_3d")}</button>
        </div>
      </div>
      <div class="hero-body">
        <div class="hero-info">
          <div class="hero-meta-row">
            <span>🏛 ${t("meta_agency")}<strong>${m.country} · ${m.agency}</strong></span>
            <span>🛰 COSPAR：<strong class="mono">${m.cospar_id}</strong></span>
            <span>🚀 ${t("meta_lv")}<strong>${m.launch_vehicle}</strong></span>
            <span>📍 ${t("meta_site")}<strong>${m.launch_site}</strong></span>
            <span>⏱ ${t("meta_launch")}<strong class="mono">${m.launch_utc}</strong></span>
          </div>
          <p class="hero-desc">${pick(m, "description_cn", "description_en")}</p>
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
        <div class="kpi-label">${t("kpi_tof")}</div>
        <div class="kpi-val">${typeof met.tof_days === "number" ? met.tof_days.toFixed(2) : "—"} d</div>
        <div class="kpi-sub">${t("kpi_tof_sub", { n: phases.length })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">${t("kpi_dv")}</div>
        <div class="kpi-val">${fmtNum(met.total_dv_ms)} m/s</div>
        <div class="kpi-sub">${t("kpi_dv_sub", { v: fmtNum(met.spacecraft_dv_ms) })}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">${t("kpi_prop")}</div>
        <div class="kpi-val">${fmtNum(met.propellant_used_kg)} kg</div>
        <div class="kpi-sub">${t("kpi_prop_sub")}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">${marsMode ? t("kpi_min_alt_mars") : t("kpi_min_alt_lunar")}</div>
        <div class="kpi-val">${fmtNum(marsMode ? met.min_mars_alt_km : met.min_lunar_alt_km)} km</div>
        <div class="kpi-sub">${marsMode ? (met.science_orbit_label || t("kpi_mars_sci_fallback")) : lunarCoe}</div>
      </div>
    </div>

    <div class="two-col">
      <div class="card">
        <div class="card-title">${t("card_sc_params")}</div>
        <table class="kv-table">
          ${massRows.map(([k, v]) => `<tr><th>${k}</th><td>${v}</td></tr>`).join("")}
        </table>
      </div>

      <div class="card">
        <div class="card-title">${t("card_hpop")}</div>
        <table class="kv-table">
          <tr><th>${t("hpop_ephem")}</th><td>${m.hpop_model.ephemeris}</td></tr>
          <tr><th>${t("hpop_earth_g")}</th><td>${m.hpop_model.earth_gravity}</td></tr>
          <tr><th>${marsMode ? t("hpop_mars_g") : t("hpop_moon_g")}</th><td>${marsMode ? (m.hpop_model.mars_gravity || "GMM-3 8×8") : m.hpop_model.moon_gravity}</td></tr>
          <tr><th>${t("hpop_third")}</th><td>${m.hpop_model.third_bodies}</td></tr>
          <tr><th>${t("hpop_nongrav")}</th><td>${m.hpop_model.non_gravitational}</td></tr>
          <tr><th>${t("hpop_integ")}</th><td>${m.hpop_model.integrator}</td></tr>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">${t("card_charts")}</div>
      <div class="charts-grid">
        <div class="chart-box">
          <div class="chart-title">${marsMode ? t("chart_dist_mars") : t("chart_dist_lunar")}</div>
          <canvas id="chart-dist" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${marsMode ? t("chart_vel_mars") : t("chart_vel_lunar")}</div>
          <canvas id="chart-vel" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">${t("chart_mass")}</div>
          <canvas id="chart-mass" class="chart-canvas"></canvas>
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-title">${t("card_benchmarks")}</div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead><tr><th>${t("th_metric")}</th><th>${t("th_hist")}</th><th>${t("th_recon")}</th></tr></thead>
          <tbody>
            ${m.benchmarks
              .map((b) => `<tr><td><strong>${pick(b, "metric", "metric_en", b.metric)}</strong></td><td class="mono">${b.historical}</td><td class="mono" style="color:var(--emerald)">${b.reconstructed}</td></tr>`)
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">${t("card_maneuvers", { n: m.maneuvers.length })}</div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>#</th><th>${t("th_mv_name")}</th><th>${t("th_mv_engine")}</th><th>${t("th_mv_utc")}</th><th>${t("th_mv_dur")}</th><th>${t("th_mv_dv")}</th><th>${t("th_mv_gloss")}</th><th>${t("th_mv_prop")}</th>
            </tr>
          </thead>
          <tbody>
            ${
              m.maneuvers.length > 0
                ? m.maneuvers
                    .map(
                      (b, i) => `
                <tr>
                  <td class="mono">${i + 1}</td>
                  <td><strong>${b.name}</strong></td>
                  <td>${b.engine_name}</td>
                  <td class="mono">${b.ignition_utc}</td>
                  <td class="mono">${b.burn_duration_s}</td>
                  <td class="mono" style="color:var(--amber)">${b.dv_mag_ms}</td>
                  <td class="mono">${b.gravity_loss_ms}</td>
                  <td class="mono">${b.propellant_used_kg}</td>
                </tr>`
                    )
                    .join("")
                : `<tr><td colspan="8" style="text-align:center;color:var(--text-2);">${t("mv_empty")}</td></tr>`
            }
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">${t("card_phases", { n: phases.length })}</div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>${t("th_ph_name")}</th><th>${t("th_ph_start")}</th><th>${t("th_ph_end")}</th><th>${t("th_ph_dur")}</th><th>${t("th_ph_rearth")}</th><th>${marsMode ? t("th_ph_rmars") : t("th_ph_rmoon")}</th><th>${t("th_ph_mass")}</th>
            </tr>
          </thead>
          <tbody>
            ${phases
              .map((p, idx) => {
                const fb = phaseStatsFallback.get(p.index !== undefined ? p.index : idx) || {};
                const minE = p.min_r_earth_km ?? fb.min_r_earth_km;
                const maxE = p.max_r_earth_km ?? fb.max_r_earth_km;
                const minM = marsMode ? (p.min_r_mars_km ?? p.min_r_moon_km ?? fb.min_r_moon_km) : (p.min_r_moon_km ?? fb.min_r_moon_km);
                const maxM = marsMode ? (p.max_r_mars_km ?? p.max_r_moon_km ?? fb.max_r_moon_km) : (p.max_r_moon_km ?? fb.max_r_moon_km);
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
              </tr>`;
              })
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">${t("card_refs")}</div>
      <ul class="ref-list">
        ${m.references.map((r) => `<li>📄 <a href="${r.url}" target="_blank" rel="noopener">${r.title}</a></li>`).join("")}
      </ul>
    </div>
  `;

  document.getElementById("btn-back-3d").addEventListener("click", () => switchView("3d"));

  const scImgWrap = document.getElementById("dossier-sc-img-wrap");
  if (scImgWrap) {
    scImgWrap.addEventListener("click", () => openSpacecraftLightbox(scImg));
  }

  const viewDossierEl = document.getElementById("view-dossier");
  if (viewDossierEl) viewDossierEl.scrollTop = 0;

  // Draw 2D engineering charts after DOM paints
  requestAnimationFrame(() => {
    const tr = m.trajectory;
    const tDays = tr.jd.map((j) => j - tr.jd[0]);
    const marsMode = isMarsMission(m);
    const vEci = (marsMode && tr.v_helio ? tr.v_helio : tr.v_eme2000).map((v) => Math.hypot(v[0], v[1], v[2]));
    const vLci = (marsMode && tr.v_mci ? tr.v_mci : tr.v_lci).map((v) => Math.hypot(v[0], v[1], v[2]));

    const cDist = document.getElementById("chart-dist");
    const cVel = document.getElementById("chart-vel");
    const cMass = document.getElementById("chart-mass");
    if (cDist) {
      if (marsMode && tr.r_mars_km) {
        drawLineChart(cDist, tDays, [
          { label: "r_Mars", color: "#f97316", data: tr.r_mars_km },
          { label: "r_Sun", color: "#38bdf8", data: tr.r_sun_km || tr.r_earth_km },
        ], "km");
      } else {
        drawLineChart(cDist, tDays, [
          { label: "r_Earth", color: "#38bdf8", data: tr.r_earth_km },
          { label: "r_Moon", color: "#f59e0b", data: tr.r_moon_km },
        ], "km");
      }
    }
    if (cVel) {
      drawLineChart(cVel, tDays, [
        { label: marsMode ? "v_HELIO" : "v_ECI", color: "#34d399", data: vEci },
        { label: marsMode ? "v_MCI" : "v_LCI", color: "#a78bfa", data: vLci },
      ], "km/s");
    }
    if (cMass) {
      drawLineChart(cMass, tDays, [
        { label: "Mass", color: "#fb7185", data: tr.mass_kg },
      ], "kg");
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
  img.src = scImg.url;
  img.alt = scImg.caption_cn || "";
  capCn.textContent = scImg.caption_cn || "";
  capEn.textContent = scImg.caption_en || "";
  if (scImg.source_url) {
    creditEl.innerHTML = `<a href="${scImg.source_url}" target="_blank" rel="noopener">${scImg.credit} ↗</a>`;
  } else {
    creditEl.textContent = scImg.credit || "";
  }
  modal.classList.remove("hidden");
}

function closeSpacecraftLightbox() {
  const modal = document.getElementById("sc-lightbox");
  if (modal) modal.classList.add("hidden");
}

document.getElementById("sc-lightbox-close")?.addEventListener("click", closeSpacecraftLightbox);
document.getElementById("sc-lightbox-backdrop")?.addEventListener("click", closeSpacecraftLightbox);
window.addEventListener("keydown", (e) => {
  if (e.key === "Escape") closeSpacecraftLightbox();
});

// ==================== MISSION LOADING & VIEW SWITCH ====================
function renderDossierLoading(catItem) {
  const el = document.getElementById("dossier-content");
  const viewDossierEl = document.getElementById("view-dossier");
  if (viewDossierEl) viewDossierEl.scrollTop = 0;
  if (!el) return;
  const isEn = getLang() === "en";
  const titlePrimary = catItem ? (isEn ? catItem.name_en : catItem.name_cn) : t("loading_mission");
  const titleSecondary = catItem ? (isEn ? catItem.name_cn : catItem.name_en) : "";
  const orbitSub = catItem ? pick(catItem, "orbit_type_cn", "orbit_type_en") : "";
  const sub = catItem ? `${catItem.agency} · ${catItem.year}${orbitSub ? " · " + orbitSub : ""}` : t("loading_sub");
  el.innerHTML = `
    <div class="dossier-hero dossier-loading-card">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${titlePrimary}<span class="hero-en">${titleSecondary}</span></h1>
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
    focusCamera("overview");
  } catch (err) {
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
  state.activeMissionId = missionId;
  state.activeBranchId = "primary";
  state.hiddenPhases.clear();
  state.progress = 0.0;
  updateMissionSelectionUI(missionId);

  const catItem = state.catalog.find((m) => m.mission_id === missionId);
  if (catItem) {
    document.getElementById("hdr-mission-badge").textContent = `${pick(catItem, "name_cn", "name_en")} · ${catItem.year}`;
  }

  let data = state.missionCache.get(missionId);
  if (data) {
    // Refresh LRU order
    state.missionCache.delete(missionId);
    state.missionCache.set(missionId, data);
  } else {
    if (state.activeView === "dossier") {
      renderDossierLoading(catItem);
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
        console.error(`Failed to load mission ${missionId}:`, err);
        if (state.activeView === "dossier") {
          renderDossierError(missionId, err);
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
    state.missionCache.set(missionId, data);
    if (state.missionCache.size > 12) {
      const oldestKey = state.missionCache.keys().next().value;
      if (oldestKey !== undefined) state.missionCache.delete(oldestKey);
    }
  }

  if (token !== state.missionLoadToken || state.activeMissionId !== missionId) {
    return;
  }

  state.missionData = data;
  const marsMode = isMarsMission(data);
  const marsFrames = new Set(["HELIO", "MCI", "EME2000"]);
  const lunarFrames = new Set(["EME2000", "LCI", "SYNODIC", "SE_SYNODIC"]);
  document.querySelectorAll("#frame-switcher .seg-btn").forEach((btn) => {
    const f = btn.dataset.frame;
    btn.style.display = (marsMode ? marsFrames.has(f) : lunarFrames.has(f)) ? "" : "none";
  });
  document.querySelectorAll("[data-cam]").forEach((btn) => {
    const c = btn.dataset.cam;
    if (c === "sun" || c === "mars") btn.style.display = marsMode ? "" : "none";
    if (c === "moon") btn.style.display = marsMode ? "none" : "";
  });
  if (marsMode && !marsFrames.has(state.frame)) state.frame = "HELIO";
  if (marsMode && state.frame === "EME2000") state.frame = "HELIO";
  if (!marsMode && !lunarFrames.has(state.frame)) state.frame = "EME2000";
  document.querySelectorAll("#frame-switcher .seg-btn").forEach((b) => {
    b.classList.toggle("active", b.dataset.frame === state.frame);
  });
  updateMissionHeaderUI(data);
  document.getElementById("pb-start").textContent = data.trajectory.utc[0].slice(0, 10);
  document.getElementById("pb-end").textContent = data.trajectory.utc[data.trajectory.utc.length - 1].slice(0, 10);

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
function onResize() {
  const w = container.clientWidth || window.innerWidth - 288;
  const h = container.clientHeight || window.innerHeight - 56;
  camera.aspect = w / h;
  camera.updateProjectionMatrix();
  renderer.setSize(w, h);
}
window.addEventListener("resize", onResize);

let lastTime = performance.now();
function animate(now) {
  requestAnimationFrame(animate);
  const dt = Math.min(0.05, (now - lastTime) / 1000);
  lastTime = now;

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
  document.getElementById("hdr-mission-badge").textContent = `${isEn ? data.name_en : data.name_cn} · ${data.year}`;
  document.getElementById("hud-mission-name").textContent = isEn
    ? `${data.name_en} (${data.name_cn})`
    : `${data.name_cn} (${data.name_en})`;
  document.getElementById("hud-mission-sub").textContent = pick(data, "orbit_type_cn", "orbit_type_en");
}

function refreshLanguageUI() {
  applyStaticI18n();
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
  const scaleBtn = document.getElementById("btn-scale");
  if (scaleBtn) scaleBtn.textContent = state.visualScale ? t("scale_visual") : t("scale_true");
  onResize();
  const resp = await fetch("./data/catalog.json");
  const payload = await resp.json();
  state.catalog = payload.missions || [];
  renderMissionList();
  if (state.catalog.length > 0) {
    // Default to Apollo 11 or Chang'e-1
    const preferred = state.catalog.find((m) => m.mission_id === "APOLLO_11") || state.catalog[0];
    await selectMission(preferred.mission_id);
  }
  animate(performance.now());
}

init().catch((err) => {
  console.error("Failed to initialize ASTRAEA (星轨志) 3D WebUI:", err);
  document.getElementById("hdr-mission-badge").textContent = t("init_err_badge");
});
