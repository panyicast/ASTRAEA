import * as THREE from "three";

// ==================== PROCEDURAL PBR TEXTURES ====================
function makeSolarPanelTexture() {
  const c = document.createElement("canvas");
  c.width = 256;
  c.height = 128;
  const ctx = c.getContext("2d");

  // Deep silicon photovoltaic blue
  const grad = ctx.createLinearGradient(0, 0, 256, 128);
  grad.addColorStop(0, "#0b2447");
  grad.addColorStop(0.5, "#113669");
  grad.addColorStop(1, "#091d3a");
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, 256, 128);

  // Silver busbars & cell grid
  ctx.strokeStyle = "rgba(186, 230, 253, 0.45)";
  ctx.lineWidth = 1.5;
  for (let x = 0; x <= 256; x += 32) {
    ctx.beginPath();
    ctx.moveTo(x, 0);
    ctx.lineTo(x, 128);
    ctx.stroke();
  }
  ctx.strokeStyle = "rgba(125, 211, 252, 0.25)";
  ctx.lineWidth = 1;
  for (let y = 0; y <= 128; y += 16) {
    ctx.beginPath();
    ctx.moveTo(0, y);
    ctx.lineTo(256, y);
    ctx.stroke();
  }

  // Subtle gold interconnect strips
  ctx.fillStyle = "rgba(251, 191, 36, 0.35)";
  for (let x = 15; x < 256; x += 32) {
    ctx.fillRect(x, 0, 1.5, 128);
  }

  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  return tex;
}

function makeGoldFoilBumpTexture() {
  const c = document.createElement("canvas");
  c.width = 128;
  c.height = 128;
  const ctx = c.getContext("2d");
  const img = ctx.createImageData(128, 128);
  // Crinkled Kapton MLI micro-facets
  for (let y = 0; y < 128; y++) {
    for (let x = 0; x < 128; x++) {
      const i = (y * 128 + x) * 4;
      const v =
        128 +
        Math.sin(x * 0.45 + Math.cos(y * 0.35) * 2.2) * 48 +
        Math.cos(y * 0.55 - Math.sin(x * 0.4) * 1.9) * 48 +
        ((Math.sin(x * 1.7 + y * 2.3) * 0.5 + 0.5) * 30 - 15);
      const cl = Math.max(0, Math.min(255, Math.round(v)));
      img.data[i] = cl;
      img.data[i + 1] = cl;
      img.data[i + 2] = cl;
      img.data[i + 3] = 255;
    }
  }
  ctx.putImageData(img, 0, 0);
  const tex = new THREE.CanvasTexture(c);
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  return tex;
}

const solarTex = makeSolarPanelTexture();
const foilBump = makeGoldFoilBumpTexture();

// Shared Aerospace PBR Materials
const MAT = {
  goldFoil: new THREE.MeshStandardMaterial({
    color: 0xeab308,
    metalness: 0.88,
    roughness: 0.32,
    bumpMap: foilBump,
    bumpScale: 0.015,
    emissive: 0x451a03,
    emissiveIntensity: 0.25,
  }),
  silverMetal: new THREE.MeshStandardMaterial({
    color: 0xdbe4ee,
    metalness: 0.85,
    roughness: 0.26,
  }),
  titanium: new THREE.MeshStandardMaterial({
    color: 0x64748b,
    metalness: 0.78,
    roughness: 0.36,
  }),
  whiteThermal: new THREE.MeshStandardMaterial({
    color: 0xf1f5f9,
    metalness: 0.15,
    roughness: 0.45,
  }),
  darkNozzle: new THREE.MeshStandardMaterial({
    color: 0x1e293b,
    metalness: 0.72,
    roughness: 0.42,
    side: THREE.DoubleSide,
  }),
  solarCell: new THREE.MeshStandardMaterial({
    map: solarTex,
    metalness: 0.35,
    roughness: 0.22,
    emissive: 0x0c4a6e,
    emissiveIntensity: 0.28,
  }),
  goldMesh: new THREE.MeshStandardMaterial({
    color: 0xf59e0b,
    metalness: 0.75,
    roughness: 0.38,
    side: THREE.DoubleSide,
    emissive: 0x78350f,
    emissiveIntensity: 0.22,
  }),
  plumeOuter: new THREE.MeshBasicMaterial({
    color: 0xf97316,
    transparent: true,
    opacity: 0.65,
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    side: THREE.DoubleSide,
  }),
  plumeCore: new THREE.MeshBasicMaterial({
    color: 0x7dd3fc,
    transparent: true,
    opacity: 0.85,
    blending: THREE.AdditiveBlending,
    depthWrite: false,
    side: THREE.DoubleSide,
  }),
};

// ==================== REUSABLE SUB-ASSEMBLIES ====================
function createEngineNozzle(topR, botR, height) {
  const g = new THREE.Group();
  const bell = new THREE.Mesh(
    new THREE.CylinderGeometry(topR, botR, height, 20, 1, true),
    MAT.darkNozzle
  );
  bell.position.y = -height * 0.5;
  g.add(bell);

  // Inner throat glow cap
  const throat = new THREE.Mesh(
    new THREE.CircleGeometry(topR * 0.92, 16),
    new THREE.MeshBasicMaterial({ color: 0x334155, side: THREE.DoubleSide })
  );
  throat.rotation.x = Math.PI / 2;
  throat.position.y = -0.02;
  g.add(throat);

  // Exhaust Plume (hidden unless burning)
  const plume = new THREE.Group();
  plume.name = "enginePlume";
  const outer = new THREE.Mesh(
    new THREE.ConeGeometry(botR * 1.15, height * 3.6, 18, 1, true),
    MAT.plumeOuter
  );
  outer.rotation.x = Math.PI;
  outer.position.y = -height - height * 1.7;
  const core = new THREE.Mesh(
    new THREE.ConeGeometry(botR * 0.55, height * 2.4, 14, 1, true),
    MAT.plumeCore
  );
  core.rotation.x = Math.PI;
  core.position.y = -height - height * 1.1;
  plume.add(outer, core);
  plume.visible = false;
  g.add(plume);

  return { group: g, plume };
}

function createParabolicDish(radius, depth, material) {
  const pts = [];
  const steps = 12;
  for (let i = 0; i <= steps; i++) {
    const t = i / steps;
    const r = t * radius;
    const y = depth * t * t;
    pts.push(new THREE.Vector2(r, y));
  }
  const g = new THREE.Group();
  const dish = new THREE.Mesh(new THREE.LatheGeometry(pts, 28), material);
  g.add(dish);

  // Tripod feed-horn struts + central receiver
  const feedH = Math.max(depth * 1.85, radius * 0.45);
  const feed = new THREE.Mesh(new THREE.CylinderGeometry(radius * 0.06, radius * 0.09, radius * 0.16, 12), MAT.silverMetal);
  feed.position.y = feedH;
  g.add(feed);

  for (let k = 0; k < 3; k++) {
    const ang = (k * Math.PI * 2) / 3;
    const bx = Math.cos(ang) * radius * 0.72;
    const bz = Math.sin(ang) * radius * 0.72;
    const by = depth * 0.72 * 0.72;
    const p0 = new THREE.Vector3(bx, by, bz);
    const p1 = new THREE.Vector3(0, feedH, 0);
    const len = p0.distanceTo(p1);
    const strut = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.012, len, 6), MAT.silverMetal);
    strut.position.copy(p0).add(p1).multiplyScalar(0.5);
    strut.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), p1.clone().sub(p0).normalize());
    g.add(strut);
  }
  return g;
}

function createSolarWing(sideSign, panelCount, panelLen, panelWidth) {
  const g = new THREE.Group();
  // Yoke strut
  const yokeLen = 0.24;
  const yoke = new THREE.Mesh(new THREE.CylinderGeometry(0.018, 0.018, yokeLen, 8), MAT.silverMetal);
  yoke.rotation.z = Math.PI / 2;
  yoke.position.x = sideSign * (yokeLen * 0.5);
  g.add(yoke);

  const gap = 0.025;
  for (let i = 0; i < panelCount; i++) {
    const px = sideSign * (yokeLen + (i + 0.5) * panelLen + i * gap);
    // Silver backing frame
    const frame = new THREE.Mesh(
      new THREE.BoxGeometry(panelLen, 0.018, panelWidth + 0.03),
      MAT.silverMetal
    );
    frame.position.x = px;
    g.add(frame);
    // Photovoltaic top & bottom face
    const cells = new THREE.Mesh(
      new THREE.BoxGeometry(panelLen - 0.02, 0.024, panelWidth),
      MAT.solarCell
    );
    cells.position.x = px;
    g.add(cells);
  }
  return g;
}

// ==================== 1. APOLLO CSM + LM STACK ====================
function buildApolloModel(includeLM) {
  const root = new THREE.Group();
  // Longitudinal axis is +Y (forward), aft engine at -Y

  // Service Module (SM) cylinder
  const sm = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.58, 24), MAT.silverMetal);
  sm.position.y = -0.1;
  root.add(sm);

  // SM White Radiator Panels (4 around circumference)
  for (let i = 0; i < 4; i++) {
    const ang = (i * Math.PI) / 2 + Math.PI / 4;
    const rad = new THREE.Mesh(new THREE.BoxGeometry(0.14, 0.34, 0.02), MAT.whiteThermal);
    rad.position.set(Math.cos(ang) * 0.238, -0.1, Math.sin(ang) * 0.238);
    rad.rotation.y = -ang + Math.PI / 2;
    root.add(rad);

    // RCS Quad Thruster Pod
    const pod = new THREE.Mesh(new THREE.BoxGeometry(0.05, 0.07, 0.05), MAT.titanium);
    pod.position.set(Math.cos(ang) * 0.26, 0.08, Math.sin(ang) * 0.26);
    root.add(pod);
  }

  // SPS AJ10-137 Engine Bell
  const { group: sps, plume } = createEngineNozzle(0.08, 0.17, 0.32);
  sps.position.y = -0.39;
  root.add(sps);

  // S-Band 4-Dish High Gain Antenna boom at aft-side
  const hgaBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.01, 0.01, 0.28, 6), MAT.silverMetal);
  hgaBoom.position.set(0.24, -0.34, 0.12);
  hgaBoom.rotation.z = -0.6;
  root.add(hgaBoom);
  const hgaCluster = new THREE.Mesh(new THREE.CylinderGeometry(0.08, 0.06, 0.03, 12), MAT.whiteThermal);
  hgaCluster.position.set(0.34, -0.44, 0.16);
  hgaCluster.rotation.z = -0.6;
  root.add(hgaCluster);

  // Command Module (CM) conical capsule
  const cm = new THREE.Mesh(new THREE.CylinderGeometry(0.075, 0.24, 0.34, 24), MAT.silverMetal);
  cm.position.y = 0.36;
  root.add(cm);

  // Heat shield rim
  const rim = new THREE.Mesh(new THREE.TorusGeometry(0.24, 0.015, 8, 24), MAT.titanium);
  rim.rotation.x = Math.PI / 2;
  rim.position.y = 0.19;
  root.add(rim);

  // Docking probe / Lunar Module (LM) docked nose-to-nose
  const probe = new THREE.Mesh(new THREE.CylinderGeometry(0.015, 0.03, 0.14, 10), MAT.titanium);
  probe.position.y = 0.58;
  root.add(probe);

  let lmGroup = null;
  if (includeLM) {
    lmGroup = buildApolloLMSubAssembly();
    lmGroup.position.y = 0.72;
    root.add(lmGroup);
    probe.visible = false;
  }

  return { model: root, plume, parts: { lmGroup, probeGroup: probe } };
}

function buildApolloLMSubAssembly() {
  const lmGroup = new THREE.Group();
  // Ascent Stage (faceted dark titanium)
  const ascent = new THREE.Mesh(new THREE.DodecahedronGeometry(0.16, 0), MAT.titanium);
  ascent.position.y = -0.04;
  lmGroup.add(ascent);
  // Descent Stage (Gold Kapton octagonal)
  const descent = new THREE.Mesh(new THREE.CylinderGeometry(0.2, 0.2, 0.18, 8), MAT.goldFoil);
  descent.position.y = 0.14;
  lmGroup.add(descent);
  // 4 Deployed/Folded Landing Struts
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2;
    const leg = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.012, 0.28, 6), MAT.goldFoil);
    leg.position.set(Math.cos(a) * 0.26, 0.24, Math.sin(a) * 0.26);
    leg.rotation.z = -Math.cos(a) * 0.55;
    leg.rotation.x = Math.sin(a) * 0.55;
    lmGroup.add(leg);
    const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.04, 0.04, 0.015, 10), MAT.goldFoil);
    pad.position.set(Math.cos(a) * 0.34, 0.34, Math.sin(a) * 0.34);
    lmGroup.add(pad);
  }
  return lmGroup;
}

// Standalone Lunar Module (+Y = Ascent cabin up, -Y = Descent stage & LMDE nozzle down)
function buildApolloLMModel() {
  const root = new THREE.Group();

  const ascentGroup = new THREE.Group();
  const cabin = new THREE.Mesh(new THREE.DodecahedronGeometry(0.17, 0), MAT.titanium);
  cabin.position.y = 0.14;
  ascentGroup.add(cabin);

  const hatch = new THREE.Mesh(new THREE.CylinderGeometry(0.06, 0.075, 0.08, 12), MAT.silverMetal);
  hatch.position.y = 0.29;
  ascentGroup.add(hatch);

  const radar = createParabolicDish(0.075, 0.025, MAT.whiteThermal);
  radar.position.set(0, 0.25, 0.12);
  radar.rotation.x = Math.PI / 4;
  ascentGroup.add(radar);

  const { group: apsEng, plume: ascentPlume } = createEngineNozzle(0.03, 0.065, 0.12);
  apsEng.position.y = 0.0;
  ascentGroup.add(apsEng);
  root.add(ascentGroup);

  const descentGroup = new THREE.Group();
  const descentBus = new THREE.Mesh(new THREE.CylinderGeometry(0.21, 0.21, 0.19, 8), MAT.goldFoil);
  descentBus.position.y = -0.07;
  descentGroup.add(descentBus);

  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2;
    const leg = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.012, 0.3, 6), MAT.goldFoil);
    leg.position.set(Math.cos(a) * 0.26, -0.19, Math.sin(a) * 0.26);
    leg.rotation.z = Math.cos(a) * 0.55;
    leg.rotation.x = -Math.sin(a) * 0.55;
    descentGroup.add(leg);
    const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.042, 0.042, 0.015, 10), MAT.goldFoil);
    pad.position.set(Math.cos(a) * 0.34, -0.3, Math.sin(a) * 0.34);
    descentGroup.add(pad);
  }

  const { group: lmdeEng, plume: descentPlume } = createEngineNozzle(0.05, 0.11, 0.2);
  lmdeEng.position.y = -0.165;
  descentGroup.add(lmdeEng);
  root.add(descentGroup);

  return {
    model: root,
    plume: descentPlume,
    parts: { descentGroup, descentPlume, ascentPlume },
  };
}

// Compact Subsatellite / CubeSat (PFS-1 / PFS-2 / ICUBE-Q)
function buildSubsatelliteModel() {
  const root = new THREE.Group();
  const body = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.14, 0.22, 6), MAT.goldFoil);
  root.add(body);
  const cap = new THREE.Mesh(new THREE.CylinderGeometry(0.12, 0.14, 0.05, 6), MAT.silverMetal);
  cap.position.y = 0.135;
  root.add(cap);
  const wL = createSolarWing(-1, 1, 0.24, 0.16);
  wL.position.x = -0.13;
  const wR = createSolarWing(1, 1, 0.24, 0.16);
  wR.position.x = 0.13;
  root.add(wL, wR);
  const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.008, 0.32, 6), MAT.titanium);
  boom.position.y = -0.25;
  root.add(boom);
  return { model: root, plume: null, parts: {} };
}

// CE-6 Detached Lander + Ascender Stack
function buildCE6LanderAscenderModel() {
  const root = new THREE.Group();
  const lander = new THREE.Mesh(new THREE.CylinderGeometry(0.26, 0.28, 0.24, 8), MAT.goldFoil);
  lander.position.y = -0.04;
  root.add(lander);
  const asc = new THREE.Mesh(new THREE.CylinderGeometry(0.17, 0.21, 0.2, 8), MAT.silverMetal);
  asc.position.y = 0.18;
  root.add(asc);
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const leg = new THREE.Mesh(new THREE.CylinderGeometry(0.014, 0.014, 0.3, 6), MAT.silverMetal);
    leg.position.set(Math.cos(a) * 0.31, -0.17, Math.sin(a) * 0.31);
    leg.rotation.z = Math.cos(a) * 0.45;
    leg.rotation.x = -Math.sin(a) * 0.45;
    root.add(leg);
    const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.04, 0.04, 0.016, 10), MAT.titanium);
    pad.position.set(Math.cos(a) * 0.38, -0.3, Math.sin(a) * 0.38);
    root.add(pad);
  }
  const { group: eng, plume } = createEngineNozzle(0.055, 0.11, 0.2);
  eng.position.y = -0.16;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// ==================== 2. RELAY SATELLITE (QUEQIAO / QUEQIAO-2) ====================
function buildRelayModel() {
  const root = new THREE.Group();

  // Gold MLI main bus
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.34, 0.38, 0.34), MAT.goldFoil);
  root.add(bus);

  // Silver thermal radiator side plates
  const plate1 = new THREE.Mesh(new THREE.BoxGeometry(0.355, 0.24, 0.22), MAT.silverMetal);
  root.add(plate1);

  // Iconic 4.2m Gold-Mesh Parabolic Umbrella Antenna mounted on +Y deck
  const dish = createParabolicDish(0.56, 0.16, MAT.goldMesh);
  dish.position.y = 0.22;
  root.add(dish);

  // Dual multi-panel solar wings along +/- X
  const wL = createSolarWing(-1, 3, 0.32, 0.28);
  wL.position.x = -0.17;
  const wR = createSolarWing(1, 3, 0.32, 0.28);
  wR.position.x = 0.17;
  root.add(wL, wR);

  // Aft 490 N Engine Nozzle
  const { group: eng, plume } = createEngineNozzle(0.045, 0.09, 0.18);
  eng.position.y = -0.19;
  root.add(eng);

  return { model: root, plume };
}

// ==================== 3. LUNAR LANDER / SAMPLE-RETURN (CE-3/4/5/6) ====================
function buildLanderStackModel(isSampleReturn) {
  const root = new THREE.Group();

  // Octagonal Gold MLI Main Bus / Orbiter-Lander Stack
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.28, 0.3, 0.36, 8), MAT.goldFoil);
  root.add(bus);

  // Upper deck / Ascender + Return Capsule for CE-5/6
  if (isSampleReturn) {
    const asc = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.22, 0.22, 8), MAT.silverMetal);
    asc.position.y = 0.28;
    root.add(asc);
    const cap = new THREE.Mesh(new THREE.CylinderGeometry(0.08, 0.15, 0.14, 16), MAT.whiteThermal);
    cap.position.y = 0.45;
    root.add(cap);
  } else {
    const deck = new THREE.Mesh(new THREE.CylinderGeometry(0.26, 0.28, 0.08, 8), MAT.whiteThermal);
    deck.position.y = 0.22;
    root.add(deck);
  }

  // Side High-Gain Parabolic Dish
  const dish = createParabolicDish(0.18, 0.05, MAT.whiteThermal);
  dish.position.set(0, 0.18, 0.3);
  dish.rotation.x = Math.PI / 2.6;
  root.add(dish);

  // 4 Landing Legs around lower bus
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const leg = new THREE.Mesh(new THREE.CylinderGeometry(0.015, 0.015, 0.34, 6), MAT.silverMetal);
    leg.position.set(Math.cos(a) * 0.34, -0.2, Math.sin(a) * 0.34);
    leg.rotation.z = Math.cos(a) * 0.45;
    leg.rotation.x = -Math.sin(a) * 0.45;
    root.add(leg);
    const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.045, 0.045, 0.018, 12), MAT.titanium);
    pad.position.set(Math.cos(a) * 0.42, -0.34, Math.sin(a) * 0.42);
    root.add(pad);
  }

  // Dual Solar Wings
  const wL = createSolarWing(-1, 2, 0.34, 0.26);
  wL.position.set(-0.28, 0.04, 0);
  const wR = createSolarWing(1, 2, 0.34, 0.26);
  wR.position.set(0.28, 0.04, 0);
  root.add(wL, wR);

  // Main Engine Bell (YF-36 / 3000 N)
  const { group: eng, plume } = createEngineNozzle(0.06, 0.125, 0.22);
  eng.position.y = -0.18;
  root.add(eng);

  return { model: root, plume };
}

// ==================== 4. ORBITER / DEEP-SPACE PROBE (CE-1/2/5T1/DRO) ====================
function buildOrbiterModel() {
  const root = new THREE.Group();

  // DFH-3 / CAST Gold Foil Bus
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.4, 0.3), MAT.goldFoil);
  root.add(bus);

  // Top payload instrument bay
  const topBay = new THREE.Mesh(new THREE.BoxGeometry(0.24, 0.12, 0.24), MAT.whiteThermal);
  topBay.position.y = 0.26;
  root.add(topBay);

  // Side Steerable High-Gain Dish
  const dish = createParabolicDish(0.22, 0.06, MAT.whiteThermal);
  dish.position.set(0, 0.05, 0.24);
  dish.rotation.x = Math.PI / 2;
  root.add(dish);

  // Long 3-panel Solar Wings
  const wL = createSolarWing(-1, 3, 0.35, 0.26);
  wL.position.x = -0.16;
  const wR = createSolarWing(1, 3, 0.35, 0.26);
  wR.position.x = 0.16;
  root.add(wL, wR);

  // Aft 490 N / 80 N Engine Bell
  const { group: eng, plume } = createEngineNozzle(0.05, 0.1, 0.2);
  eng.position.y = -0.2;
  root.add(eng);

  return { model: root, plume };
}

// ==================== PUBLIC FACTORY ====================
export function createSpacecraftAssembly(mission, branchId = "primary") {
  const id = mission?.mission_id || "";
  if (branchId === "lm_ops") {
    return buildApolloLMModel();
  }
  if (branchId === "pfs1" || branchId === "pfs2" || branchId === "icube_q") {
    return buildSubsatelliteModel();
  }
  if (branchId === "lander_ascender") {
    return buildCE6LanderAscenderModel();
  }
  if (branchId === "service_module_ext" || branchId === "dro_b_resonant") {
    return buildOrbiterModel();
  }
  if (mission?.category === "apollo_lunar" || id.startsWith("APOLLO")) {
    return buildApolloModel(id !== "APOLLO_08");
  }
  if (id === "05_Queqiao" || id === "09_Queqiao2") {
    return buildRelayModel();
  }
  if (id === "03_CE3" || id === "06_CE4") {
    return buildLanderStackModel(false);
  }
  if (id === "07_CE5" || id === "10_CE6") {
    return buildLanderStackModel(true);
  }
  return buildOrbiterModel();
}
