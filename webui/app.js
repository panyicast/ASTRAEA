import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { createSpacecraftAssembly } from "./spacecraft.js";
import {
  astroMat3ToThreeElements,
  computeFrameRotation,
  earthRotationAngleRad,
  mat3MulMat3,
  mat3MulVec,
  moonBodyToEmeMatrix,
  sampleSolarEphem,
} from "./astro.js";

const R_EARTH_KM = 6378.137;
const R_MOON_KM = 1737.4;
const KM_PER_UNIT = 10000.0; // 1 scene unit = 10,000 km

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
  speed: 1.0,
  progress: 0.0, // [0, 1] along trajectory samples
  hiddenPhases: new Set(),
  trackSpacecraft: false,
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
controls.minDistance = 0.08;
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

// Spacecraft 3D Assembly (Mission-specific high-detail PBR model + Attitude + Plume)
const scGroup = new THREE.Group();
const scModelSlot = new THREE.Group();
scGroup.add(scModelSlot);
let activePlume = null;
const _upVec = new THREE.Vector3(0, 1, 0);
const _dirVec = new THREE.Vector3();
const _sunDirThree = new THREE.Vector3(1, 0, 0);
const _rotMat4 = new THREE.Matrix4();
const _moonMat4 = new THREE.Matrix4();

const scRing = new THREE.Mesh(
  new THREE.RingGeometry(0.95, 1.03, 40),
  new THREE.MeshBasicMaterial({ color: 0x38bdf8, side: THREE.DoubleSide, transparent: true, opacity: 0.5 })
);
scGroup.add(scRing);
scene.add(scGroup);

function disposeObjectTree(root) {
  while (root.children.length > 0) {
    const child = root.children.pop();
    child.traverse((node) => {
      if (node.geometry) node.geometry.dispose();
      if (node.material) {
        if (Array.isArray(node.material)) node.material.forEach((m) => m.dispose());
        else node.material.dispose();
      }
    });
  }
}

function rebuildSpacecraftForMission(mission) {
  disposeObjectTree(scModelSlot);
  activePlume = null;
  if (!mission) return;
  const { model, plume } = createSpacecraftAssembly(mission);
  scModelSlot.add(model);
  activePlume = plume || null;
}

// Dynamic Groups for Orbit Segments, Moon Path, Burn Markers & L-Points
const orbitGroup = new THREE.Group();
const moonOrbitGroup = new THREE.Group();
const burnGroup = new THREE.Group();
const auxGroup = new THREE.Group();
scene.add(orbitGroup, moonOrbitGroup, burnGroup, auxGroup);

// Coordinate mapping: Astro (X, Y, Z) -> Three.js (X, Z, -Y) so +Z is Up
function astroToThree(v) {
  return new THREE.Vector3(v[0] / KM_PER_UNIT, v[2] / KM_PER_UNIT, -v[1] / KM_PER_UNIT);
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
  const trueRE = R_EARTH_KM / KM_PER_UNIT; // 0.6378137
  const trueRM = R_MOON_KM / KM_PER_UNIT;  // 0.17374
  if (state.visualScale && state.frame !== "LCI") {
    // Distance-aware overview boost: smoothly returns to exact 1:1 radius when zoomed in
    // so enlarged planets never clip or swallow low-altitude orbits.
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

function getPointPos(traj, idx, frame) {
  if (frame === "LCI") return traj.r_lci[idx];
  if (frame === "SYNODIC") return traj.r_synodic[idx];
  if (frame === "SE_SYNODIC") return (traj.r_se_synodic || traj.r_eme2000)[idx];
  return traj.r_eme2000[idx];
}

function getEarthMoonPos(traj, idx, frame) {
  const rm = traj.r_moon_eme2000[idx];
  const dEM = Math.hypot(rm[0], rm[1], rm[2]);
  if (frame === "LCI") {
    return { earth: [-rm[0], -rm[1], -rm[2]], moon: [0, 0, 0] };
  }
  if (frame === "SYNODIC") {
    return { earth: [0, 0, 0], moon: [dEM, 0, 0] };
  }
  if (frame === "SE_SYNODIC") {
    const rmse = (traj.r_moon_se_synodic || traj.r_moon_eme2000)[idx];
    return { earth: [0, 0, 0], moon: rmse };
  }
  return { earth: [0, 0, 0], moon: rm };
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
  rebuildSpacecraftForMission(m);

  const activeBranch = getActiveBranchData();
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
        opacity: 0.35,
      });
      auxGroup.add(new THREE.Line(bGeom, bMat));
    });
  }

  // In EME2000, draw Moon's real DE440 orbital path during mission
  if (state.frame === "EME2000") {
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

  // In SYNODIC, mark Earth-Moon L1 & L2 approximate positions
  if (state.frame === "SYNODIC") {
    const rm0 = traj.r_moon_eme2000[Math.floor(n / 2)];
    const dEM = Math.hypot(rm0[0], rm0[1], rm0[2]);
    const lPoints = [
      { pos: [dEM * 0.849, 0, 0], color: 0x38bdf8 },
      { pos: [dEM * 1.168, 0, 0], color: 0x34d399 },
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

  // Spacecraft auto-scale + smooth reticle fade on close-up inspection
  const camDist = camera.position.distanceTo(scGroup.position);
  const scScale = Math.max(0.018, Math.min(1.4, camDist * 0.022));
  scGroup.scale.setScalar(scScale);
  scRing.lookAt(camera.position);
  scRing.material.opacity = Math.max(0, Math.min(0.55, (camDist - 0.7) / 2.2));

  // Burn markers: constant ~4.5px screen-space radius so they stay crisp & never swallow the Moon
  for (const bm of burnMeshes) {
    const bd = camera.position.distanceTo(bm.position);
    const rWorld = Math.max(0.0022, Math.min(0.28, bd * pxToWorld * 4.5));
    bm.scale.setScalar(rWorld);
  }
}

function updateAtProgress() {
  const m = state.missionData;
  if (!m) return;
  const activeBranch = getActiveBranchData();
  const traj = activeBranch.trajectory;
  const n = traj.jd.length;
  const fIdx = Math.max(0, Math.min(n - 1, state.progress * (n - 1)));
  const i0 = Math.floor(fIdx);
  const i1 = Math.min(n - 1, i0 + 1);
  const t = fIdx - i0;

  const lerp3 = (a, b) => [
    a[0] + (b[0] - a[0]) * t,
    a[1] + (b[1] - a[1]) * t,
    a[2] + (b[2] - a[2]) * t,
  ];

  const scPosKm = lerp3(getPointPos(traj, i0, state.frame), getPointPos(traj, i1, state.frame));
  const scPos = astroToThree(scPosKm);
  scGroup.position.copy(scPos);

  const em0 = getEarthMoonPos(traj, i0, state.frame);
  const em1 = getEarthMoonPos(traj, i1, state.frame);
  earthGroup.position.copy(astroToThree(lerp3(em0.earth, em1.earth)));
  moonGroup.position.copy(astroToThree(lerp3(em0.moon, em1.moon)));

  // Real instantaneous epoch, Sun lighting, Starfield alignment & Earth/Moon orientations
  const jd = traj.jd[i0] + (traj.jd[i1] - traj.jd[i0]) * t;
  const rMoonEme = lerp3(traj.r_moon_eme2000[i0], traj.r_moon_eme2000[i1]);
  const { sunDirEme, moonHEme, seZEme } = sampleSolarEphem(m, jd);
  const rFrame = computeFrameRotation(state.frame, rMoonEme, sunDirEme, moonHEme, seZEme);
  const sunDirFrame = mat3MulVec(rFrame, sunDirEme);

  _sunDirThree.copy(astroToThree(sunDirFrame)).normalize();
  sunLight.position.copy(_sunDirThree).multiplyScalar(1500);
  sunSprite.position.copy(_sunDirThree).multiplyScalar(2500);
  atmoMat.uniforms.uSunDir.value.copy(_sunDirThree);
  atmoRimMat.uniforms.uSunDir.value.copy(_sunDirThree);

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

  updateViewDependentScales();

  if (state.trackSpacecraft) {
    controls.target.lerp(scPos, 0.12);
  }

  // Update Live Telemetry HUD
  const pIdx = traj.phase_idx[i0];
  const ph = (activeBranch.phases || m.phases)[pIdx] || { name_cn: "—", color: "#94a3b8", phase: "" };
  const rEarth = traj.r_earth_km[i0] + (traj.r_earth_km[i1] - traj.r_earth_km[i0]) * t;
  const rMoon = traj.r_moon_km[i0] + (traj.r_moon_km[i1] - traj.r_moon_km[i0]) * t;
  const mass = traj.mass_kg[i0] + (traj.mass_kg[i1] - traj.mass_kg[i0]) * t;
  const ve = traj.v_eme2000[i0];
  const vl = traj.v_lci[i0];

  // Orient spacecraft longitudinal (+Y) axis along velocity vector (retrograde on braking burns)
  if (state.frame === "LCI") {
    _dirVec.copy(astroToThree(vl));
  } else if (state.frame === "SYNODIC" || state.frame === "SE_SYNODIC") {
    const j0 = Math.max(0, i0 - 1);
    const j1 = Math.min(n - 1, i0 + 1);
    _dirVec.copy(astroToThree(getPointPos(traj, j1, state.frame))).sub(astroToThree(getPointPos(traj, j0, state.frame)));
  } else {
    _dirVec.copy(astroToThree(ve));
  }
  const phKey = (ph.phase || ph.name_cn || "").toLowerCase();
  const isRetroBurn = /loi|descent|brake|制动|捕获|降落/.test(phKey);
  const isBurn = /tli|loi|tei|hoi|pc2|tcm|rescue|descent|burn|机动|制动|加速|捕获|变轨/.test(phKey);
  if (_dirVec.lengthSq() > 1e-12) {
    _dirVec.normalize();
    if (isRetroBurn) _dirVec.negate();
    scModelSlot.quaternion.setFromUnitVectors(_upVec, _dirVec);
  }
  if (activePlume) activePlume.visible = isBurn;
  const vEci = Math.hypot(ve[0], ve[1], ve[2]);
  const vLci = Math.hypot(vl[0], vl[1], vl[2]);
  const metDays = traj.jd[i0] - traj.jd[0];

  document.getElementById("t-utc").textContent = traj.utc[i0].replace("T", " ").slice(0, 19) + "Z";
  document.getElementById("t-phase").innerHTML = `<span class="phase-swatch" style="background:${ph.color}"></span>${ph.name_cn}`;
  document.getElementById("t-rearth").textContent = `${Math.round(rEarth).toLocaleString()} / ${Math.round(rEarth - R_EARTH_KM).toLocaleString()} km`;
  document.getElementById("t-rmoon").textContent = `${Math.round(rMoon).toLocaleString()} / ${Math.round(rMoon - R_MOON_KM).toLocaleString()} km`;
  document.getElementById("t-vel").textContent = `${vEci.toFixed(3)} / ${vLci.toFixed(3)} km/s`;
  document.getElementById("t-mass").textContent = `${mass.toLocaleString(undefined, { maximumFractionDigits: 1 })} kg`;
  document.getElementById("pb-met").textContent = `MET +${metDays.toFixed(2)} d (${(state.progress * 100).toFixed(1)}%)`;

  const scrubber = document.getElementById("time-scrubber");
  scrubber.value = String(Math.round(state.progress * 1000));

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
  const traj = m.trajectory;
  const n = traj.jd.length;
  if (n < 2) {
    host.innerHTML = "";
    return;
  }

  const events = [];
  // 1. All finite-burn maneuvers
  (m.maneuvers || []).forEach((b) => {
    let bestIdx = 0;
    let bestDiff = Infinity;
    for (let i = 0; i < n; i++) {
      const diff = Math.abs(traj.jd[i] - b.jd);
      if (diff < bestDiff) {
        bestDiff = diff;
        bestIdx = i;
      }
    }
    const shortName = (b.name || "Burn").split(/[\s(（]/)[0].slice(0, 10);
    events.push({
      progress: bestIdx / (n - 1),
      label: shortName,
      title: `🔥 ${b.name}\n${(b.ignition_utc || "").replace("T", " ").slice(0, 19)}Z\nΔv: ${b.dv_mag_ms} m/s · 时长: ${b.burn_duration_s} s · 耗油: ${b.propellant_used_kg} kg`,
      kind: "burn",
    });
  });

  // 2. Major phase transitions not already covered by a close burn marker
  const pArr = traj.phase_idx;
  for (let i = 1; i < n; i++) {
    if (pArr[i] !== pArr[i - 1]) {
      const prog = i / (n - 1);
      const nearBurn = events.some((ev) => Math.abs(ev.progress - prog) < 0.018);
      if (!nearBurn) {
        const ph = m.phases[pArr[i]];
        if (ph) {
          const shortPh = (ph.name_cn || ph.phase || "").slice(0, 6);
          events.push({
            progress: prog,
            label: shortPh,
            title: `▸ 阶段切换：${ph.name_cn}\n${traj.utc[i].replace("T", " ").slice(0, 19)}Z`,
            kind: "phase",
          });
        }
      }
    }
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
  if (mode === "earth") {
    controls.target.copy(earthGroup.position);
    camera.position.copy(earthGroup.position).add(new THREE.Vector3(2.2, 1.5, 2.8));
  } else if (mode === "moon") {
    controls.target.copy(moonGroup.position);
    const offset = state.frame === "LCI" ? new THREE.Vector3(1.1, 0.8, 1.5) : new THREE.Vector3(1.6, 1.1, 2.0);
    camera.position.copy(moonGroup.position).add(offset);
  } else if (mode === "sc") {
    controls.target.copy(scGroup.position);
    camera.position.copy(scGroup.position).add(new THREE.Vector3(1.2, 0.9, 1.5));
  } else {
    // Overview
    if (state.frame === "LCI") {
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
      <div style="margin-top:4px;">发动机：${b.engine_name}</div>
      <div class="mono">Δv: ${b.dv_mag_ms} m/s · 时长: ${b.burn_duration_s} s · 耗油: ${b.propellant_used_kg} kg</div>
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
      m.orbit_type_cn.toLowerCase().includes(q)
    );
  });

  document.getElementById("mission-count").textContent = String(filtered.length);
  listEl.innerHTML = filtered
    .map(
      (m) => `
    <div class="mission-card ${m.mission_id === state.activeMissionId ? "active" : ""}" data-id="${m.mission_id}">
      <div class="mc-top">
        <span class="mc-name">${m.name_cn}</span>
        <span class="mc-year">${m.year}</span>
      </div>
      <div class="mc-sub">${m.name_en} · ${m.agency}</div>
      <div class="mc-foot">
        <span>${m.tof_days.toFixed(1)} d · ${m.phase_count} 段</span>
        <span>Δv ${Math.round(m.total_dv_ms)} m/s</span>
      </div>
    </div>
  `
    )
    .join("");

  listEl.querySelectorAll(".mission-card").forEach((card) => {
    card.addEventListener("click", () => selectMission(card.dataset.id));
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
        `<button class="seg-btn ${b.branch_id === state.activeBranchId ? "active" : ""}" data-branch="${b.branch_id}">${b.name_cn}</button>`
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
      <span class="phase-label" title="${ph.name_cn} (${ph.name_en})">${ph.name_cn}</span>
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
      const pArr = m.trajectory.phase_idx;
      const firstI = pArr.indexOf(idx);
      if (firstI >= 0) {
        state.progress = firstI / Math.max(1, pArr.length - 1);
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

function renderDossier() {
  const m = state.missionData;
  if (!m) return;
  const el = document.getElementById("dossier-content");
  const sc = m.spacecraft;
  const met = m.metrics;

  const lunarCoe = met.final_lunar_coe && met.final_lunar_coe.hp_km !== undefined
    ? `${met.final_lunar_coe.hp_km} × ${met.final_lunar_coe.ha_km} km (i=${met.final_lunar_coe.inc_deg}°, T=${met.final_lunar_coe.period_h}h)`
    : met.final_hp_moon_km !== undefined
    ? `${met.final_hp_moon_km.toFixed(1)} × ${met.final_ha_moon_km.toFixed(1)} km (i=${met.final_inc_moon_deg.toFixed(2)}°)`
    : `最小距月面 ${met.min_lunar_alt_km.toLocaleString()} km`;

  const massRows = [
    ["初始 / 发射入轨质量", `${sc.initial_mass_kg.toLocaleString()} kg`],
    ["结构干重 / 再入舱质量", `${sc.dry_mass_kg.toLocaleString()} kg`],
  ];
  if (sc.csm_lm_loi_mass_kg) massRows.push(["LOI 前组合体质量 (CSM+LM)", `${sc.csm_lm_loi_mass_kg.toLocaleString()} kg`]);
  if (sc.csm_tei_mass_kg) massRows.push(["TEI / PC+2 前质量", `${sc.csm_tei_mass_kg.toLocaleString()} kg`]);
  massRows.push(
    ["主推进系统", sc.engine_name],
    ["主发动机推力 / 比冲", `${sc.main_thrust_n.toLocaleString()} N / ${sc.isp_s} s`],
    ["光压反射系数 Cr / 阻力系数 Cd", `${sc.cr} / ${sc.cd}（工程典型值）`]
  );

  el.innerHTML = `
    <div class="dossier-hero">
      <div class="hero-top">
        <div>
          <h1 class="hero-title">${m.name_cn}<span class="hero-en">${m.name_en}</span></h1>
          <div class="hero-meta-row">
            <span>🏛 机构：<strong>${m.country} · ${m.agency}</strong></span>
            <span>🛰 COSPAR：<strong class="mono">${m.cospar_id}</strong></span>
            <span>🚀 运载火箭：<strong>${m.launch_vehicle}</strong></span>
            <span>📍 发射场：<strong>${m.launch_site}</strong></span>
            <span>⏱ 发射历元：<strong class="mono">${m.launch_utc}</strong></span>
          </div>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <span class="badge ${m.converged ? "badge-emerald" : "badge-amber"}">${m.converged ? "HPOP 收敛 PASS" : "HPOP CHECK"}</span>
          <button id="btn-back-3d" class="link-btn">← 返回 3D 轨道视图</button>
        </div>
      </div>
      <p class="hero-desc">${m.description_cn}</p>
    </div>

    <div class="kpi-grid">
      <div class="kpi-card">
        <div class="kpi-label">重构总飞行时长 (TOF)</div>
        <div class="kpi-val">${met.tof_days.toFixed(2)} d</div>
        <div class="kpi-sub">${m.phases.length} 个连续任务分段</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">总速度增量 (Total Δv)</div>
        <div class="kpi-val">${met.total_dv_ms.toLocaleString()} m/s</div>
        <div class="kpi-sub">航天器 Δv ${met.spacecraft_dv_ms.toLocaleString()} m/s</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">推进剂总消耗</div>
        <div class="kpi-val">${met.propellant_used_kg.toLocaleString()} kg</div>
        <div class="kpi-sub">7D 变质量有限推力积分</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">最小近月面高度</div>
        <div class="kpi-val">${met.min_lunar_alt_km.toLocaleString()} km</div>
        <div class="kpi-sub">${lunarCoe}</div>
      </div>
    </div>

    <div class="two-col">
      <div class="card">
        <div class="card-title">航天器工程参数与质量剖面</div>
        <table class="kv-table">
          ${massRows.map(([k, v]) => `<tr><th>${k}</th><td>${v}</td></tr>`).join("")}
        </table>
      </div>

      <div class="card">
        <div class="card-title">统一 HPOP 高精度动力学配置</div>
        <table class="kv-table">
          <tr><th>精密星历源</th><td>${m.hpop_model.ephemeris}</td></tr>
          <tr><th>地球非球形引力</th><td>${m.hpop_model.earth_gravity}</td></tr>
          <tr><th>月球非球形引力</th><td>${m.hpop_model.moon_gravity}</td></tr>
          <tr><th>多体三体摄动</th><td>${m.hpop_model.third_bodies}</td></tr>
          <tr><th>非保守力与相对论</th><td>${m.hpop_model.non_gravitational}</td></tr>
          <tr><th>数值积分与机动</th><td>${m.hpop_model.integrator}</td></tr>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">轨道飞行剖面曲线（真实 HPOP 仿真时序）</div>
      <div class="charts-grid">
        <div class="chart-box">
          <div class="chart-title">地心距 / 月心距剖面</div>
          <canvas id="chart-dist" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">地心惯性速度 / 月心惯性速度</div>
          <canvas id="chart-vel" class="chart-canvas"></canvas>
        </div>
        <div class="chart-box">
          <div class="chart-title">航天器变质量消耗曲线</div>
          <canvas id="chart-mass" class="chart-canvas"></canvas>
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-title">历史真实飞行数据 vs HPOP 重构对照</div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead><tr><th>关键工程指标</th><th>历史飞行参考值</th><th>HPOP 重构结果</th></tr></thead>
          <tbody>
            ${m.benchmarks
              .map((b) => `<tr><td><strong>${b.metric}</strong></td><td class="mono">${b.historical}</td><td class="mono" style="color:var(--emerald)">${b.reconstructed}</td></tr>`)
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">有限推力轨道机动序列明细 (${m.maneuvers.length} 次)</div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>#</th><th>机动名称</th><th>发动机</th><th>点火 UTC</th><th>时长 (s)</th><th>Δv (m/s)</th><th>重力损失 (m/s)</th><th>消耗推进剂 (kg)</th>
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
                : `<tr><td colspan="8" style="text-align:center;color:var(--text-2);">无独立机动记录（纯滑行/自由返回或运载直接入轨）</td></tr>`
            }
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">任务轨道分段工程统计 (${m.phases.length} 段)</div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>分段</th><th>起始 UTC</th><th>结束 UTC</th><th>时长 (h)</th><th>地心距范围 (km)</th><th>月心距范围 (km)</th><th>质量变化 (kg)</th>
            </tr>
          </thead>
          <tbody>
            ${m.phases
              .map(
                (p) => `
              <tr>
                <td><span class="phase-swatch" style="display:inline-block;margin-right:6px;background:${p.color}"></span><strong>${p.name_cn}</strong></td>
                <td class="mono">${p.start_utc.slice(0, 19)}Z</td>
                <td class="mono">${p.end_utc.slice(0, 19)}Z</td>
                <td class="mono">${p.duration_h.toFixed(2)}</td>
                <td class="mono">${Math.round(p.min_r_earth_km).toLocaleString()} ~ ${Math.round(p.max_r_earth_km).toLocaleString()}</td>
                <td class="mono">${Math.round(p.min_r_moon_km).toLocaleString()} ~ ${Math.round(p.max_r_moon_km).toLocaleString()}</td>
                <td class="mono">${p.mass_start_kg.toLocaleString()} → ${p.mass_end_kg.toLocaleString()}</td>
              </tr>`
              )
              .join("")}
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-title">权威文献与工程数据源</div>
      <ul class="ref-list">
        ${m.references.map((r) => `<li>📄 <a href="${r.url}" target="_blank" rel="noopener">${r.title}</a></li>`).join("")}
      </ul>
    </div>
  `;

  document.getElementById("btn-back-3d").addEventListener("click", () => switchView("3d"));

  // Draw 2D engineering charts after DOM paints
  requestAnimationFrame(() => {
    const tr = m.trajectory;
    const tDays = tr.jd.map((j) => j - tr.jd[0]);
    const vEci = tr.v_eme2000.map((v) => Math.hypot(v[0], v[1], v[2]));
    const vLci = tr.v_lci.map((v) => Math.hypot(v[0], v[1], v[2]));

    const cDist = document.getElementById("chart-dist");
    const cVel = document.getElementById("chart-vel");
    const cMass = document.getElementById("chart-mass");
    if (cDist) {
      drawLineChart(cDist, tDays, [
        { label: "r_Earth", color: "#38bdf8", data: tr.r_earth_km },
        { label: "r_Moon", color: "#f59e0b", data: tr.r_moon_km },
      ], "km");
    }
    if (cVel) {
      drawLineChart(cVel, tDays, [
        { label: "v_ECI", color: "#34d399", data: vEci },
        { label: "v_LCI", color: "#a78bfa", data: vLci },
      ], "km/s");
    }
    if (cMass) {
      drawLineChart(cMass, tDays, [
        { label: "Mass", color: "#fb7185", data: tr.mass_kg },
      ], "kg");
    }
  });
}

// ==================== MISSION LOADING & VIEW SWITCH ====================
async function selectMission(missionId) {
  state.activeMissionId = missionId;
  state.activeBranchId = "primary";
  state.hiddenPhases.clear();
  state.progress = 0.0;
  renderMissionList();

  const resp = await fetch(`./data/missions/${missionId}.json`);
  const data = await resp.json();
  state.missionData = data;

  document.getElementById("hdr-mission-badge").textContent = `${data.name_cn} · ${data.year}`;
  document.getElementById("hud-mission-name").textContent = `${data.name_cn} (${data.name_en})`;
  document.getElementById("hud-mission-sub").textContent = data.orbit_type_cn;
  document.getElementById("pb-start").textContent = data.trajectory.utc[0].slice(0, 10);
  document.getElementById("pb-end").textContent = data.trajectory.utc[data.trajectory.utc.length - 1].slice(0, 10);

  renderBranchSwitcher();
  renderPhaseLegend();
  renderTimelineMarkers();
  rebuildOrbitScene();
  focusCamera("overview");
  if (state.activeView === "dossier") renderDossier();
}

function switchView(view) {
  state.activeView = view;
  document.getElementById("tab-3d").classList.toggle("active", view === "3d");
  document.getElementById("tab-dossier").classList.toggle("active", view === "dossier");
  document.getElementById("view-3d").classList.toggle("active", view === "3d");
  document.getElementById("view-dossier").classList.toggle("active", view === "dossier");
  if (view === "dossier") {
    renderDossier();
  } else {
    onResize();
  }
}

// ==================== UI EVENT BINDINGS ====================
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
  e.target.textContent = state.visualScale ? "全景放大" : "1:1 真实尺度";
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
  state.progress = Number(e.target.value) / 1000;
  updateAtProgress();
});

document.getElementById("speed-select").addEventListener("change", (e) => {
  state.speed = Number(e.target.value);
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

  // Active engine plume flicker
  if (activePlume && activePlume.visible) {
    activePlume.scale.y = 0.88 + Math.sin(now * 0.045) * 0.18 + Math.cos(now * 0.11) * 0.08;
  }

  if (state.playing && state.missionData && state.activeView === "3d") {
    state.progress += dt * 0.045 * state.speed;
    if (state.progress > 1.0) state.progress = 0.0;
    updateAtProgress();
  }

  controls.update();
  skyGroup.position.copy(camera.position);
  if (state.activeView === "3d") {
    updateBodyScales();
    updateViewDependentScales();
    renderer.render(scene, camera);
  }
}

// ==================== BOOTSTRAP ====================
async function init() {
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
  console.error("Failed to initialize Deep-Space HPOP WebUI:", err);
  document.getElementById("hdr-mission-badge").textContent = "数据加载失败，请先运行 webui/build_data.py";
});
