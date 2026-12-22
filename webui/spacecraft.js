import * as THREE from "three";

// ==================== PROCEDURAL PBR TEXTURES ====================
function makeSolarPanelTexture() {
  const c = document.createElement("canvas");
  c.width = 256;
  c.height = 128;
  const ctx = c.getContext("2d");

  const grad = ctx.createLinearGradient(0, 0, 256, 128);
  grad.addColorStop(0, "#0a2244");
  grad.addColorStop(0.5, "#123a70");
  grad.addColorStop(1, "#081b36");
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, 256, 128);

  // Silver busbars & cell grid
  ctx.strokeStyle = "rgba(186, 230, 253, 0.5)";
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
  ctx.fillStyle = "rgba(251, 191, 36, 0.38)";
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

function makeGoldMeshTexture() {
  const c = document.createElement("canvas");
  c.width = 128;
  c.height = 128;
  const ctx = c.getContext("2d");
  ctx.fillStyle = "#b45309";
  ctx.fillRect(0, 0, 128, 128);
  ctx.strokeStyle = "#fbbf24";
  ctx.lineWidth = 1.2;
  for (let i = 0; i <= 128; i += 8) {
    ctx.beginPath();
    ctx.moveTo(i, 0);
    ctx.lineTo(i, 128);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(0, i);
    ctx.lineTo(128, i);
    ctx.stroke();
  }
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  tex.repeat.set(6, 6);
  return tex;
}

const solarTex = makeSolarPanelTexture();
const foilBump = makeGoldFoilBumpTexture();
const meshTex = makeGoldMeshTexture();

// Shared Aerospace PBR Materials (flagged shared so mission switches never dispose them)
const MAT = {
  goldFoil: new THREE.MeshStandardMaterial({
    color: 0xeab308,
    metalness: 0.88,
    roughness: 0.3,
    bumpMap: foilBump,
    bumpScale: 0.016,
    emissive: 0x451a03,
    emissiveIntensity: 0.24,
  }),
  amberFoil: new THREE.MeshStandardMaterial({
    color: 0xd97706,
    metalness: 0.85,
    roughness: 0.34,
    bumpMap: foilBump,
    bumpScale: 0.02,
    emissive: 0x431407,
    emissiveIntensity: 0.22,
  }),
  silverMetal: new THREE.MeshStandardMaterial({
    color: 0xdbe4ee,
    metalness: 0.86,
    roughness: 0.25,
  }),
  silverTile: new THREE.MeshStandardMaterial({
    color: 0xe2e8f0,
    metalness: 0.72,
    roughness: 0.28,
    bumpMap: foilBump,
    bumpScale: 0.005,
  }),
  titanium: new THREE.MeshStandardMaterial({
    color: 0x64748b,
    metalness: 0.78,
    roughness: 0.36,
  }),
  darkCarbon: new THREE.MeshStandardMaterial({
    color: 0x1e293b,
    metalness: 0.45,
    roughness: 0.58,
  }),
  darkGlass: new THREE.MeshStandardMaterial({
    color: 0x090d16,
    metalness: 0.92,
    roughness: 0.08,
    emissive: 0x0c4a6e,
    emissiveIntensity: 0.15,
  }),
  whiteThermal: new THREE.MeshStandardMaterial({
    color: 0xf1f5f9,
    metalness: 0.14,
    roughness: 0.44,
  }),
  esaBlue: new THREE.MeshStandardMaterial({
    color: 0x1d4ed8,
    metalness: 0.35,
    roughness: 0.4,
  }),
  darkNozzle: new THREE.MeshStandardMaterial({
    color: 0x1e293b,
    metalness: 0.74,
    roughness: 0.4,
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
    map: meshTex,
    color: 0xf59e0b,
    metalness: 0.78,
    roughness: 0.36,
    side: THREE.DoubleSide,
    emissive: 0x78350f,
    emissiveIntensity: 0.22,
  }),
  throatCap: new THREE.MeshBasicMaterial({
    color: 0x334155,
    side: THREE.DoubleSide,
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
  whiteCeramic: new THREE.MeshStandardMaterial({
    color: 0xf8fafc,
    metalness: 0.08,
    roughness: 0.32,
  }),
  whitePaint: new THREE.MeshStandardMaterial({
    color: 0xeef2f6,
    metalness: 0.12,
    roughness: 0.48,
  }),
  darkMetal: new THREE.MeshStandardMaterial({
    color: 0x334155,
    metalness: 0.78,
    roughness: 0.38,
  }),
  solarBlue: new THREE.MeshStandardMaterial({
    map: solarTex,
    color: 0x3b82f6,
    metalness: 0.38,
    roughness: 0.24,
    emissive: 0x1e3a8a,
    emissiveIntensity: 0.25,
  }),
  amberAccent: new THREE.MeshStandardMaterial({
    color: 0xf59e0b,
    metalness: 0.72,
    roughness: 0.34,
    emissive: 0x78350f,
    emissiveIntensity: 0.18,
  }),
  blueAccent: new THREE.MeshStandardMaterial({
    color: 0x2563eb,
    metalness: 0.42,
    roughness: 0.36,
    emissive: 0x1e3a8a,
    emissiveIntensity: 0.14,
  }),
};

for (const mat of Object.values(MAT)) {
  mat.userData.shared = true;
}

// ==================== REUSABLE SUB-ASSEMBLIES ====================
function addStrut(parent, p0, p1, radius, material) {
  const len = p0.distanceTo(p1);
  if (len < 1e-5) return null;
  const mesh = new THREE.Mesh(
    new THREE.CylinderGeometry(radius, radius, len, 6),
    material
  );
  mesh.position.copy(p0).add(p1).multiplyScalar(0.5);
  mesh.quaternion.setFromUnitVectors(
    new THREE.Vector3(0, 1, 0),
    p1.clone().sub(p0).normalize()
  );
  parent.add(mesh);
  return mesh;
}

function createEngineNozzle(topR, botR, height, withPlume = true) {
  const g = new THREE.Group();
  const bell = new THREE.Mesh(
    new THREE.CylinderGeometry(topR, botR, height, 20, 1, true),
    MAT.darkNozzle
  );
  bell.position.y = -height * 0.5;
  g.add(bell);

  // Subtle nozzle stiffening ring
  const ring = new THREE.Mesh(
    new THREE.TorusGeometry((topR + botR) * 0.5, Math.max(0.004, topR * 0.08), 6, 20),
    MAT.titanium
  );
  ring.rotation.x = Math.PI / 2;
  ring.position.y = -height * 0.52;
  g.add(ring);

  const throat = new THREE.Mesh(
    new THREE.CircleGeometry(topR * 0.92, 16),
    MAT.throatCap
  );
  throat.rotation.x = Math.PI / 2;
  throat.position.y = -0.015;
  g.add(throat);

  let plume = null;
  if (withPlume) {
    plume = new THREE.Group();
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
  }

  return { group: g, plume };
}

function createParabolicDish(radius, depth, material, options = {}) {
  const { ribs = 0, feedScale = 1.0, rimMat = null } = options;
  const pts = [];
  const steps = 12;
  for (let i = 0; i <= steps; i++) {
    const t = i / steps;
    pts.push(new THREE.Vector2(t * radius, depth * t * t));
  }
  const g = new THREE.Group();
  const dish = new THREE.Mesh(new THREE.LatheGeometry(pts, 28), material);
  g.add(dish);

  if (rimMat) {
    const rim = new THREE.Mesh(
      new THREE.TorusGeometry(radius, Math.max(0.006, radius * 0.022), 6, 28),
      rimMat
    );
    rim.rotation.x = Math.PI / 2;
    rim.position.y = depth;
    g.add(rim);
  }

  // Optional radial umbrella ribs (for Queqiao 4.2m deployable mesh dish)
  if (ribs > 0) {
    for (let i = 0; i < ribs; i++) {
      const ang = (i * Math.PI * 2) / ribs;
      const p0 = new THREE.Vector3(0, 0.005, 0);
      const p1 = new THREE.Vector3(
        Math.cos(ang) * radius,
        depth,
        Math.sin(ang) * radius
      );
      addStrut(g, p0, p1, Math.max(0.004, radius * 0.011), MAT.silverMetal);
    }
  }

  // Tripod feed-horn struts + central receiver
  const feedH = Math.max(depth * 1.85, radius * 0.44);
  const feed = new THREE.Mesh(
    new THREE.CylinderGeometry(
      radius * 0.055 * feedScale,
      radius * 0.085 * feedScale,
      radius * 0.15 * feedScale,
      12
    ),
    MAT.silverMetal
  );
  feed.position.y = feedH;
  g.add(feed);

  for (let k = 0; k < 3; k++) {
    const ang = (k * Math.PI * 2) / 3;
    const p0 = new THREE.Vector3(
      Math.cos(ang) * radius * 0.72,
      depth * 0.72 * 0.72,
      Math.sin(ang) * radius * 0.72
    );
    const p1 = new THREE.Vector3(0, feedH, 0);
    addStrut(g, p0, p1, Math.max(0.005, radius * 0.022), MAT.silverMetal);
  }
  return g;
}

function createSolarWing(sideSign, panelCount, panelLen, panelWidth, options = {}) {
  const { yokeLen = 0.2, gap = 0.022, frameMat = MAT.silverMetal } = options;
  const g = new THREE.Group();

  const yoke = new THREE.Mesh(
    new THREE.CylinderGeometry(0.015, 0.015, yokeLen, 8),
    frameMat
  );
  yoke.rotation.z = Math.PI / 2;
  yoke.position.x = sideSign * (yokeLen * 0.5);
  g.add(yoke);

  for (let i = 0; i < panelCount; i++) {
    const px = sideSign * (yokeLen + (i + 0.5) * panelLen + i * gap);
    const frame = new THREE.Mesh(
      new THREE.BoxGeometry(panelLen, 0.015, panelWidth + 0.024),
      frameMat
    );
    frame.position.x = px;
    g.add(frame);

    const cells = new THREE.Mesh(
      new THREE.BoxGeometry(panelLen - 0.018, 0.021, panelWidth),
      MAT.solarCell
    );
    cells.position.x = px;
    g.add(cells);
  }
  return g;
}

function createArticulatedLeg(angle, topR, topY, footR, footY, strutMat, padMat, withProbe = false) {
  const g = new THREE.Group();
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  const tx = -s;
  const tz = c;

  const pTop = new THREE.Vector3(c * topR, topY, s * topR);
  const pFoot = new THREE.Vector3(c * footR, footY, s * footR);
  const pMid = pTop.clone().lerp(pFoot, 0.56);

  // Main telescoping shock strut
  addStrut(g, pTop, pFoot, 0.012, strutMat);

  // Dual A-frame secondary diagonal struts from lower hull
  const sideSpread = topR * 0.34;
  const lowY = topY - (topY - footY) * 0.42;
  const pL = new THREE.Vector3(c * topR + tx * sideSpread, lowY, s * topR + tz * sideSpread);
  const pR = new THREE.Vector3(c * topR - tx * sideSpread, lowY, s * topR - tz * sideSpread);
  addStrut(g, pL, pMid, 0.008, strutMat);
  addStrut(g, pR, pMid, 0.008, strutMat);

  // Circular lunar footpad
  const pad = new THREE.Mesh(
    new THREE.CylinderGeometry(0.036, 0.044, 0.014, 12),
    padMat
  );
  pad.position.copy(pFoot);
  g.add(pad);

  if (withProbe) {
    const pProbeEnd = pFoot.clone().add(new THREE.Vector3(c * 0.015, -0.09, s * 0.015));
    addStrut(g, pFoot, pProbeEnd, 0.003, MAT.silverMetal);
  }
  return g;
}

function createRCSQuad(scale = 1.0) {
  const g = new THREE.Group();
  const base = new THREE.Mesh(
    new THREE.BoxGeometry(0.036 * scale, 0.05 * scale, 0.036 * scale),
    MAT.titanium
  );
  g.add(base);
  const dirs = [
    [0, 1, 0, 0, 0],
    [0, -1, 0, Math.PI, 0],
    [0, 0, 1, Math.PI / 2, 0],
    [0, 0, -1, -Math.PI / 2, 0],
  ];
  for (const [dx, dy, dz, rx, rz] of dirs) {
    const noz = new THREE.Mesh(
      new THREE.ConeGeometry(0.01 * scale, 0.028 * scale, 8),
      MAT.darkNozzle
    );
    noz.position.set(dx * 0.022 * scale, dy * 0.032 * scale, dz * 0.022 * scale);
    noz.rotation.set(rx, 0, rz);
    g.add(noz);
  }
  return g;
}

// Authentic Chinese blunt-cone bell-shaped skip-reentry capsule (CE-5T1 / CE-5 / CE-6)
function createChineseReturnCapsule(scale = 1.0) {
  const g = new THREE.Group();
  // Bell-shaped outer profile via LatheGeometry
  const pts = [
    new THREE.Vector2(0.0, 0.0),
    new THREE.Vector2(0.11 * scale, 0.008 * scale),
    new THREE.Vector2(0.145 * scale, 0.035 * scale),
    new THREE.Vector2(0.125 * scale, 0.11 * scale),
    new THREE.Vector2(0.095 * scale, 0.175 * scale),
    new THREE.Vector2(0.055 * scale, 0.21 * scale),
    new THREE.Vector2(0.0, 0.215 * scale),
  ];
  const shell = new THREE.Mesh(new THREE.LatheGeometry(pts, 24), MAT.silverTile);
  g.add(shell);

  // Dark ablative heatshield base cap
  const shield = new THREE.Mesh(
    new THREE.CylinderGeometry(0.146 * scale, 0.12 * scale, 0.028 * scale, 24),
    MAT.darkCarbon
  );
  shield.position.y = 0.016 * scale;
  g.add(shield);

  // Parachute compartment cap at nose
  const noseCap = new THREE.Mesh(
    new THREE.CylinderGeometry(0.048 * scale, 0.062 * scale, 0.024 * scale, 16),
    MAT.whiteThermal
  );
  noseCap.position.y = 0.212 * scale;
  g.add(noseCap);

  // Dark thermal band & attitude ports
  const band = new THREE.Mesh(
    new THREE.CylinderGeometry(0.112 * scale, 0.122 * scale, 0.022 * scale, 20, 1, true),
    MAT.darkCarbon
  );
  band.position.y = 0.13 * scale;
  g.add(band);

  return g;
}

// Stowed Yutu / Yutu-2 Lunar Rover on top deck of CE-3 / CE-4 Lander
function createYutuRover(scale = 1.0) {
  const g = new THREE.Group();
  // Gold-foil rectangular chassis
  const body = new THREE.Mesh(
    new THREE.BoxGeometry(0.13 * scale, 0.075 * scale, 0.16 * scale),
    MAT.goldFoil
  );
  body.position.y = 0.06 * scale;
  g.add(body);

  // Folded side solar wings
  for (const s of [-1, 1]) {
    const wing = new THREE.Mesh(
      new THREE.BoxGeometry(0.012 * scale, 0.07 * scale, 0.145 * scale),
      MAT.solarCell
    );
    wing.position.set(s * 0.076 * scale, 0.068 * scale, 0);
    wing.rotation.z = -s * 0.28;
    g.add(wing);
  }

  // Camera mast + stereo PanCam head
  const mast = new THREE.Mesh(
    new THREE.CylinderGeometry(0.006 * scale, 0.008 * scale, 0.095 * scale, 8),
    MAT.silverMetal
  );
  mast.position.set(0.02 * scale, 0.135 * scale, 0.045 * scale);
  g.add(mast);

  const camHead = new THREE.Mesh(
    new THREE.BoxGeometry(0.055 * scale, 0.026 * scale, 0.03 * scale),
    MAT.whiteThermal
  );
  camHead.position.set(0.02 * scale, 0.185 * scale, 0.048 * scale);
  g.add(camHead);

  // Small rover parabolic antenna
  const miniDish = createParabolicDish(0.036 * scale, 0.012 * scale, MAT.whiteThermal);
  miniDish.position.set(-0.035 * scale, 0.11 * scale, -0.035 * scale);
  miniDish.rotation.x = -0.35;
  g.add(miniDish);

  // 6 Rocker-Bogie wheels
  for (const sx of [-1, 1]) {
    for (const sz of [-0.058, 0, 0.058]) {
      const wheel = new THREE.Mesh(
        new THREE.CylinderGeometry(0.018 * scale, 0.018 * scale, 0.014 * scale, 10),
        MAT.titanium
      );
      wheel.rotation.z = Math.PI / 2;
      wheel.position.set(sx * 0.075 * scale, 0.018 * scale, sz * scale);
      g.add(wheel);
    }
  }
  return g;
}

// ==================== 1. CHINA LUNAR MISSIONS ====================

// 1.1 Chang'e-1 (01_CE1): DFH-3 cuboid bus, 2x3 solar wings, 60cm HGA, CCD & microwave deck
function buildCE1Model() {
  const root = new THREE.Group();

  // DFH-3 rectangular gold-foil cuboid (2.0 x 2.2 x 1.72 m proportion)
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.36, 0.28), MAT.goldFoil);
  root.add(bus);

  // Silver OSR thermal radiator panels on +/- Z faces
  for (const sz of [-1, 1]) {
    const rad = new THREE.Mesh(new THREE.BoxGeometry(0.24, 0.26, 0.012), MAT.silverMetal);
    rad.position.set(0, 0.0, sz * 0.143);
    root.add(rad);
  }

  // Nadir science payload bay on +Y deck (CCD stereo camera + laser altimeter + IIM)
  const payloadDeck = new THREE.Mesh(new THREE.BoxGeometry(0.26, 0.06, 0.22), MAT.whiteThermal);
  payloadDeck.position.y = 0.21;
  root.add(payloadDeck);

  const ccdLens = new THREE.Mesh(new THREE.CylinderGeometry(0.038, 0.044, 0.08, 14), MAT.darkCarbon);
  ccdLens.position.set(-0.06, 0.27, 0.04);
  root.add(ccdLens);

  const altimeter = new THREE.Mesh(new THREE.CylinderGeometry(0.025, 0.028, 0.07, 12), MAT.silverMetal);
  altimeter.position.set(0.06, 0.265, 0.03);
  root.add(altimeter);

  // Microwave radiometer patch array
  const mwArray = new THREE.Mesh(new THREE.BoxGeometry(0.11, 0.025, 0.09), MAT.goldFoil);
  mwArray.position.set(0.0, 0.252, -0.055);
  root.add(mwArray);

  // 60 cm White Steerable Parabolic High-Gain Dish on side boom
  const dishBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.01, 0.01, 0.16, 8), MAT.silverMetal);
  dishBoom.rotation.x = Math.PI / 2;
  dishBoom.position.set(0, 0.1, 0.2);
  root.add(dishBoom);

  const dish = createParabolicDish(0.17, 0.048, MAT.whiteThermal);
  dish.position.set(0, 0.1, 0.27);
  dish.rotation.x = Math.PI / 2;
  root.add(dish);

  // Two long 3-panel Solar Wings (18m span)
  const wL = createSolarWing(-1, 3, 0.34, 0.24, { yokeLen: 0.18 });
  wL.position.x = -0.16;
  const wR = createSolarWing(1, 3, 0.34, 0.24, { yokeLen: 0.18 });
  wR.position.x = 0.16;
  root.add(wL, wR);

  // Aft 490 N Engine Bell
  const { group: eng, plume } = createEngineNozzle(0.048, 0.095, 0.18);
  eng.position.y = -0.18;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 1.2 Chang'e-2 (02_CE2): Upgraded DFH-3 bus, larger X-band HGA, 7m CCD baffle, S-band mast
function buildCE2Model() {
  const root = new THREE.Group();

  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.36, 0.28), MAT.goldFoil);
  root.add(bus);

  // Upgraded white/silver thermal louver panels
  for (const sz of [-1, 1]) {
    const rad = new THREE.Mesh(new THREE.BoxGeometry(0.25, 0.27, 0.014), MAT.whiteThermal);
    rad.position.set(0, 0.0, sz * 0.144);
    root.add(rad);
  }

  // Upgraded +Y optical bay with prominent 7m-resolution CCD stereo camera hood
  const topBay = new THREE.Mesh(new THREE.BoxGeometry(0.26, 0.07, 0.22), MAT.silverMetal);
  topBay.position.y = 0.215;
  root.add(topBay);

  const camHood = new THREE.Mesh(new THREE.CylinderGeometry(0.055, 0.042, 0.11, 16), MAT.darkCarbon);
  camHood.position.set(-0.055, 0.295, 0.02);
  root.add(camHood);

  const camGlass = new THREE.Mesh(new THREE.CircleGeometry(0.046, 16), MAT.darkGlass);
  camGlass.rotation.x = -Math.PI / 2;
  camGlass.position.set(-0.055, 0.351, 0.02);
  root.add(camGlass);

  // Secondary S-band omni helical mast on top corner
  const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.01, 0.2, 8), MAT.silverMetal);
  mast.position.set(0.11, 0.33, -0.08);
  root.add(mast);

  // Larger upgraded X-band deep-space parabolic HGA dish (for SEL2 & Toutatis)
  const dish = createParabolicDish(0.24, 0.068, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  dish.position.set(0, 0.07, 0.24);
  dish.rotation.x = Math.PI / 2;
  root.add(dish);

  // Two 3-panel solar wings
  const wL = createSolarWing(-1, 3, 0.34, 0.24, { yokeLen: 0.18 });
  wL.position.x = -0.16;
  const wR = createSolarWing(1, 3, 0.34, 0.24, { yokeLen: 0.18 });
  wR.position.x = 0.16;
  root.add(wL, wR);

  // Aft 490 N Engine Bell
  const { group: eng, plume } = createEngineNozzle(0.048, 0.095, 0.18);
  eng.position.y = -0.18;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 1.3 Chang'e-3 & Chang'e-4 (03_CE3 / 06_CE4): Boxy gold-foil lander + Yutu/Yutu-2 rover on top deck
function buildCE34LanderModel(isCE4 = false) {
  const root = new THREE.Group();

  // Wide chamfered boxy gold-foil lander body (~3.6m wide, compact height)
  const lowerBus = new THREE.Mesh(new THREE.CylinderGeometry(0.32, 0.34, 0.24, 8), MAT.goldFoil);
  lowerBus.rotation.y = Math.PI / 8;
  lowerBus.position.y = 0.0;
  root.add(lowerBus);

  // Upper deck plate (white thermal)
  const deck = new THREE.Mesh(new THREE.CylinderGeometry(0.31, 0.32, 0.04, 8), MAT.whiteThermal);
  deck.rotation.y = Math.PI / 8;
  deck.position.y = 0.14;
  root.add(deck);

  // Yutu / Yutu-2 Rover perched on the top deck
  const rover = createYutuRover(1.1);
  rover.position.set(0.0, 0.16, -0.02);
  root.add(rover);

  // Dual rover deployment rail ramps on front edge (+Z)
  for (const sx of [-0.07, 0.07]) {
    const rail = new THREE.Mesh(new THREE.BoxGeometry(0.016, 0.014, 0.18), MAT.silverMetal);
    rail.position.set(sx, 0.175, 0.16);
    rail.rotation.x = 0.35;
    root.add(rail);
  }

  // Steerable white parabolic HGA dish on top-corner mast
  const hgaMast = new THREE.Mesh(new THREE.CylinderGeometry(0.01, 0.01, 0.16, 8), MAT.silverMetal);
  hgaMast.position.set(-0.21, 0.22, 0.16);
  root.add(hgaMast);

  const dish = createParabolicDish(0.14, 0.04, MAT.whiteThermal);
  dish.position.set(-0.21, 0.31, 0.18);
  dish.rotation.set(0.65, 0, 0.25);
  root.add(dish);

  // Scientific instrument box (CE-3 LOT/EUV or CE-4 LND)
  const sciBox = new THREE.Mesh(new THREE.BoxGeometry(0.08, 0.09, 0.08), MAT.silverMetal);
  sciBox.position.set(0.2, 0.2, 0.12);
  root.add(sciBox);

  // CE-4 signature: 3 long orthogonal 5-meter LFRS Low-Frequency Radio Spectrometer whip antennas!
  if (isCE4) {
    const antDirs = [
      new THREE.Vector3(0.45, 0.85, 0.35).normalize(),
      new THREE.Vector3(-0.4, 0.82, -0.45).normalize(),
      new THREE.Vector3(0.65, 0.45, -0.6).normalize(),
    ];
    const antBases = [
      new THREE.Vector3(0.22, 0.16, 0.2),
      new THREE.Vector3(-0.22, 0.16, -0.2),
      new THREE.Vector3(0.22, 0.16, -0.2),
    ];
    for (let i = 0; i < 3; i++) {
      const p0 = antBases[i];
      const p1 = p0.clone().addScaledVector(antDirs[i], 0.56);
      addStrut(root, p0, p1, 0.005, MAT.silverMetal);
    }
  }

  // 4 Articulated A-frame Landing Legs at 45° diagonals
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    root.add(createArticulatedLeg(a, 0.31, 0.06, 0.48, -0.3, MAT.silverMetal, MAT.titanium));
  }

  // Two rectangular 2-panel Solar Wings on +/- X
  const wL = createSolarWing(-1, 2, 0.28, 0.22, { yokeLen: 0.12 });
  wL.position.set(-0.31, 0.05, 0);
  const wR = createSolarWing(1, 2, 0.28, 0.22, { yokeLen: 0.12 });
  wR.position.set(0.31, 0.05, 0);
  root.add(wL, wR);

  // 7500 N Variable-Thrust YF-36 Main Engine Bell
  const { group: eng, plume } = createEngineNozzle(0.062, 0.125, 0.22);
  eng.position.y = -0.12;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 1.4 Chang'e-5T1 Primary (04_CE5T1): DFH-3A Service Module + Skip-Reentry Return Capsule ("Xiaofei")
function buildCE5T1PrimaryModel() {
  const root = new THREE.Group();

  // Service Module Group (hidden automatically after separation before Earth reentry)
  const serviceModuleGroup = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.36, 0.28), MAT.goldFoil);
  bus.position.y = -0.14;
  serviceModuleGroup.add(bus);

  const adapterRing = new THREE.Mesh(
    new THREE.CylinderGeometry(0.16, 0.19, 0.06, 20),
    MAT.titanium
  );
  adapterRing.position.y = 0.07;
  serviceModuleGroup.add(adapterRing);

  const dish = createParabolicDish(0.19, 0.052, MAT.whiteThermal);
  dish.position.set(0, -0.12, 0.22);
  dish.rotation.x = Math.PI / 2;
  serviceModuleGroup.add(dish);

  const wL = createSolarWing(-1, 3, 0.33, 0.23, { yokeLen: 0.17 });
  wL.position.set(-0.16, -0.14, 0);
  const wR = createSolarWing(1, 3, 0.33, 0.23, { yokeLen: 0.17 });
  wR.position.set(0.16, -0.14, 0);
  serviceModuleGroup.add(wL, wR);

  const { group: eng, plume } = createEngineNozzle(0.048, 0.095, 0.18);
  eng.position.y = -0.32;
  serviceModuleGroup.add(eng);
  root.add(serviceModuleGroup);

  // Iconic "Xiaofei" Skip-Reentry Return Capsule mounted at +Y
  const returnerGroup = createChineseReturnCapsule(1.15);
  returnerGroup.position.y = 0.09;
  root.add(returnerGroup);

  return {
    model: root,
    plume,
    parts: { serviceModuleGroup, returnerGroup },
  };
}

// 1.5 Chang'e-5T1 Service Module Extended (service_module_ext): Standalone DFH-3A bus with empty adapter ring
function buildCE5T1ServiceModuleModel() {
  const root = new THREE.Group();

  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.36, 0.28), MAT.goldFoil);
  root.add(bus);

  // Open circular returner adapter ring on +Y (empty after capsule release)
  const openRing = new THREE.Mesh(
    new THREE.TorusGeometry(0.14, 0.022, 10, 24),
    MAT.titanium
  );
  openRing.rotation.x = Math.PI / 2;
  openRing.position.y = 0.2;
  root.add(openRing);

  const dish = createParabolicDish(0.19, 0.052, MAT.whiteThermal);
  dish.position.set(0, 0.02, 0.22);
  dish.rotation.x = Math.PI / 2;
  root.add(dish);

  const wL = createSolarWing(-1, 3, 0.33, 0.23, { yokeLen: 0.17 });
  wL.position.x = -0.16;
  const wR = createSolarWing(1, 3, 0.33, 0.23, { yokeLen: 0.17 });
  wR.position.x = 0.16;
  root.add(wL, wR);

  const { group: eng, plume } = createEngineNozzle(0.048, 0.095, 0.18);
  eng.position.y = -0.18;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 1.6 Queqiao-1 (05_Queqiao): Compact CAST-100 bus + Giant 4.2m Gold-Mesh Umbrella + 3 NCLE Whip Antennas
function buildQueqiao1Model() {
  const root = new THREE.Group();

  // Compact CAST-100 (~425 kg) gold-foil cuboid bus
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.28, 0.28, 0.26), MAT.goldFoil);
  bus.position.y = -0.06;
  root.add(bus);

  const radPlate = new THREE.Mesh(new THREE.BoxGeometry(0.292, 0.18, 0.18), MAT.silverMetal);
  radPlate.position.y = -0.06;
  root.add(radPlate);

  // Iconic 4.2m Ribbed Gold-Mesh Umbrella Parabolic Dish (dominates silhouette)
  const dish = createParabolicDish(0.56, 0.16, MAT.goldMesh, {
    ribs: 12,
    rimMat: MAT.goldFoil,
  });
  dish.position.y = 0.11;
  root.add(dish);

  // S-band Earth-link horn antenna on side
  const sHorn = new THREE.Mesh(new THREE.CylinderGeometry(0.04, 0.022, 0.09, 12), MAT.whiteThermal);
  sHorn.rotation.x = Math.PI / 2;
  sHorn.position.set(0, -0.05, 0.18);
  root.add(sHorn);

  // Netherlands-China Low-Frequency Explorer (NCLE): 3 orthogonal 5m carbon-fiber whip antennas!
  const ncleDirs = [
    new THREE.Vector3(0.5, -0.75, 0.45).normalize(),
    new THREE.Vector3(-0.55, -0.7, -0.45).normalize(),
    new THREE.Vector3(0.15, -0.55, -0.82).normalize(),
  ];
  for (const dir of ncleDirs) {
    const p0 = new THREE.Vector3(0, -0.18, 0);
    const p1 = p0.clone().addScaledVector(dir, 0.54);
    addStrut(root, p0, p1, 0.0045, MAT.titanium);
  }

  // Two 3-panel solar wings
  const wL = createSolarWing(-1, 3, 0.28, 0.22, { yokeLen: 0.15 });
  wL.position.set(-0.14, -0.06, 0);
  const wR = createSolarWing(1, 3, 0.28, 0.22, { yokeLen: 0.15 });
  wR.position.set(0.14, -0.06, 0);
  root.add(wL, wR);

  // Aft 130 N thruster nozzle
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.14);
  eng.position.y = -0.2;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 1.7 Queqiao-2 (09_Queqiao2): Heavy 1200 kg rectangular bus + 4.2m Umbrella Dish + Secondary 0.6m Dish
function buildQueqiao2Model() {
  const root = new THREE.Group();

  // Larger ~1200 kg rectangular gold/silver bus
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.38, 0.42, 0.34), MAT.goldFoil);
  bus.position.y = -0.06;
  root.add(bus);

  const sideRad = new THREE.Mesh(new THREE.BoxGeometry(0.394, 0.28, 0.24), MAT.silverMetal);
  sideRad.position.y = -0.06;
  root.add(sideRad);

  // Giant 4.2m Ribbed Gold-Mesh Umbrella Dish on +Y deck
  const dish = createParabolicDish(0.58, 0.17, MAT.goldMesh, {
    ribs: 16,
    rimMat: MAT.goldFoil,
  });
  dish.position.y = 0.18;
  root.add(dish);

  // Secondary 0.6m white steerable parabolic Earth-link dish on +Z side
  const subBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.01, 0.01, 0.16, 8), MAT.silverMetal);
  subBoom.rotation.x = Math.PI / 2;
  subBoom.position.set(0.1, -0.02, 0.24);
  root.add(subBoom);

  const subDish = createParabolicDish(0.15, 0.042, MAT.whiteThermal);
  subDish.position.set(0.1, -0.02, 0.31);
  subDish.rotation.x = Math.PI / 2 + 0.18;
  root.add(subDish);

  // Extreme UV Camera & Neutral Atom Imager boxes on -Z side
  const sciPayload = new THREE.Mesh(new THREE.BoxGeometry(0.16, 0.12, 0.08), MAT.whiteThermal);
  sciPayload.position.set(-0.06, -0.04, -0.2);
  root.add(sciPayload);

  // Longer, wider 3-panel Solar Wings
  const wL = createSolarWing(-1, 3, 0.36, 0.28, { yokeLen: 0.18 });
  wL.position.set(-0.19, -0.06, 0);
  const wR = createSolarWing(1, 3, 0.36, 0.28, { yokeLen: 0.18 });
  wR.position.set(0.19, -0.06, 0);
  root.add(wL, wR);

  // Aft 490 N Main Engine Bell
  const { group: eng, plume } = createEngineNozzle(0.05, 0.098, 0.19);
  eng.position.y = -0.27;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 1.8 Chang'e-5 & Chang'e-6 4-Module Vertical Stack (07_CE5 / 10_CE6)
function buildCE56StackModel(isCE6 = false) {
  const root = new THREE.Group();

  // --- MODULE 1: ORBITER (Bottom, -Y) ---
  const orbiterGroup = new THREE.Group();
  const orbBus = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.25, 0.3, 8), MAT.goldFoil);
  orbBus.position.y = -0.24;
  orbiterGroup.add(orbBus);

  const orbRad = new THREE.Mesh(new THREE.CylinderGeometry(0.254, 0.254, 0.16, 8), MAT.silverMetal);
  orbRad.position.y = -0.24;
  orbiterGroup.add(orbRad);

  // Orbiter support ring holding the Returner
  const orbRing = new THREE.Mesh(new THREE.TorusGeometry(0.19, 0.018, 8, 20), MAT.titanium);
  orbRing.rotation.x = Math.PI / 2;
  orbRing.position.y = -0.08;
  orbiterGroup.add(orbRing);

  // Orbiter HGA parabolic dish on +Z side
  const orbDish = createParabolicDish(0.16, 0.045, MAT.whiteThermal);
  orbDish.position.set(0, -0.22, 0.29);
  orbDish.rotation.x = Math.PI / 2;
  orbiterGroup.add(orbDish);

  // Orbiter large 3-panel solar wings
  const wL = createSolarWing(-1, 3, 0.34, 0.24, { yokeLen: 0.16 });
  wL.position.set(-0.24, -0.24, 0);
  const wR = createSolarWing(1, 3, 0.34, 0.24, { yokeLen: 0.16 });
  wR.position.set(0.24, -0.24, 0);
  orbiterGroup.add(wL, wR);

  // 3000 N Orbiter Main Engine Bell
  const { group: orbEng, plume } = createEngineNozzle(0.056, 0.115, 0.2);
  orbEng.position.y = -0.39;
  orbiterGroup.add(orbEng);
  root.add(orbiterGroup);

  // --- MODULE 2: RETURNER (Nested inside Orbiter upper ring) ---
  const returnerGroup = createChineseReturnCapsule(1.0);
  returnerGroup.position.y = -0.08;
  root.add(returnerGroup);

  // --- MODULES 3 & 4: LANDER + ASCENDER (Stacked on top of Orbiter support truss) ---
  const landerAscenderGroup = new THREE.Group();

  // Connecting truss struts from Orbiter rim up to Lander base
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const p0 = new THREE.Vector3(Math.cos(a) * 0.21, -0.08, Math.sin(a) * 0.21);
    const p1 = new THREE.Vector3(Math.cos(a) * 0.26, 0.12, Math.sin(a) * 0.26);
    addStrut(landerAscenderGroup, p0, p1, 0.011, MAT.titanium);
  }

  // Lander octagonal gold-foil body
  const landerBus = new THREE.Mesh(new THREE.CylinderGeometry(0.26, 0.29, 0.22, 8), MAT.goldFoil);
  landerBus.position.y = 0.23;
  landerAscenderGroup.add(landerBus);

  // 4 Articulated landing legs around Lander
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    landerAscenderGroup.add(
      createArticulatedLeg(a, 0.27, 0.26, 0.39, 0.02, MAT.silverMetal, MAT.titanium)
    );
  }

  // Lander angled solar wings (distinctive fan/curved-cant look)
  const lwL = createSolarWing(-1, 2, 0.22, 0.17, { yokeLen: 0.09 });
  lwL.position.set(-0.26, 0.24, 0);
  lwL.rotation.z = 0.18;
  const lwR = createSolarWing(1, 2, 0.22, 0.17, { yokeLen: 0.09 });
  lwR.position.set(0.26, 0.24, 0);
  lwR.rotation.z = -0.18;
  landerAscenderGroup.add(lwL, lwR);

  // CE-6 international payload boxes (French DORN / Swedish NILS)
  if (isCE6) {
    const dorn = new THREE.Mesh(new THREE.BoxGeometry(0.06, 0.07, 0.06), MAT.whiteThermal);
    dorn.position.set(0.18, 0.36, 0.15);
    landerAscenderGroup.add(dorn);
  }

  // Ascender perched on top of Lander (+Y)
  const ascBus = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.2, 0.19, 6), MAT.goldFoil);
  ascBus.position.y = 0.44;
  landerAscenderGroup.add(ascBus);

  const ascCap = new THREE.Mesh(new THREE.CylinderGeometry(0.13, 0.16, 0.05, 6), MAT.silverMetal);
  ascCap.position.y = 0.56;
  landerAscenderGroup.add(ascCap);

  // Ascender top docking ring & omni antenna
  const dockRing = new THREE.Mesh(new THREE.TorusGeometry(0.075, 0.012, 8, 16), MAT.titanium);
  dockRing.rotation.x = Math.PI / 2;
  dockRing.position.y = 0.6;
  landerAscenderGroup.add(dockRing);

  // Ascender short solar wings
  const awL = createSolarWing(-1, 1, 0.18, 0.13, { yokeLen: 0.06 });
  awL.position.set(-0.18, 0.45, 0);
  const awR = createSolarWing(1, 1, 0.18, 0.13, { yokeLen: 0.06 });
  awR.position.set(0.18, 0.45, 0);
  landerAscenderGroup.add(awL, awR);

  root.add(landerAscenderGroup);

  return {
    model: root,
    plume,
    parts: { landerAscenderGroup, returnerGroup },
  };
}

// 1.9 Chang'e-6 Detached Lander + Ascender Stack (lander_ascender branch, supports lunar liftoff staging)
function buildCE6LanderAscenderModel() {
  const root = new THREE.Group();

  // --- ASCENDER (Upper, stays visible during ascent & LOR) ---
  const ascenderGroup = new THREE.Group();
  const ascBus = new THREE.Mesh(new THREE.CylinderGeometry(0.17, 0.21, 0.2, 6), MAT.goldFoil);
  ascBus.position.y = 0.18;
  ascenderGroup.add(ascBus);

  const ascCap = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.17, 0.05, 6), MAT.silverMetal);
  ascCap.position.y = 0.305;
  ascenderGroup.add(ascCap);

  const dockRing = new THREE.Mesh(new THREE.TorusGeometry(0.08, 0.012, 8, 16), MAT.titanium);
  dockRing.rotation.x = Math.PI / 2;
  dockRing.position.y = 0.34;
  ascenderGroup.add(dockRing);

  const awL = createSolarWing(-1, 1, 0.2, 0.14, { yokeLen: 0.07 });
  awL.position.set(-0.19, 0.19, 0);
  const awR = createSolarWing(1, 1, 0.2, 0.14, { yokeLen: 0.07 });
  awR.position.set(0.19, 0.19, 0);
  ascenderGroup.add(awL, awR);

  const { group: ascEng, plume: ascentPlume } = createEngineNozzle(0.036, 0.072, 0.13);
  ascEng.position.y = 0.075;
  ascenderGroup.add(ascEng);
  root.add(ascenderGroup);

  // --- LANDER (Lower, hidden automatically when Ascender lifts off) ---
  const landerGroup = new THREE.Group();
  const landerBus = new THREE.Mesh(new THREE.CylinderGeometry(0.27, 0.3, 0.24, 8), MAT.goldFoil);
  landerBus.position.y = -0.05;
  landerGroup.add(landerBus);

  const landerDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.26, 0.27, 0.035, 8), MAT.whiteThermal);
  landerDeck.position.y = 0.085;
  landerGroup.add(landerDeck);

  // Sampling robotic arm & drill silhouette on side
  const arm1 = new THREE.Vector3(0.26, 0.04, 0.1);
  const arm2 = new THREE.Vector3(0.38, -0.05, 0.18);
  addStrut(landerGroup, arm1, arm2, 0.011, MAT.silverMetal);

  // French DORN & Swedish NILS payload boxes
  const dorn = new THREE.Mesh(new THREE.BoxGeometry(0.065, 0.07, 0.065), MAT.whiteThermal);
  dorn.position.set(-0.2, 0.08, 0.16);
  landerGroup.add(dorn);

  // 4 Articulated A-frame Landing Legs
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    landerGroup.add(
      createArticulatedLeg(a, 0.28, -0.01, 0.44, -0.32, MAT.silverMetal, MAT.titanium)
    );
  }

  // Lander side solar wings
  const lwL = createSolarWing(-1, 2, 0.24, 0.18, { yokeLen: 0.09 });
  lwL.position.set(-0.28, -0.03, 0);
  const lwR = createSolarWing(1, 2, 0.24, 0.18, { yokeLen: 0.09 });
  lwR.position.set(0.28, -0.03, 0);
  landerGroup.add(lwL, lwR);

  // 7500 N Descent Engine Bell
  const { group: descEng, plume: descentPlume } = createEngineNozzle(0.06, 0.12, 0.2);
  descEng.position.y = -0.17;
  landerGroup.add(descEng);
  root.add(landerGroup);

  return {
    model: root,
    plume: descentPlume,
    parts: { landerGroup, descentPlume, ascentPlume },
  };
}

// 1.10 Pakistan ICUBE-Q (icube_q branch): 7 kg 6U Rectangular CubeSat with dual optical cameras
function buildICubeQModel() {
  const root = new THREE.Group();

  // 6U CubeSat anodized dark chassis (~20 x 30 x 10 cm proportion)
  const chassis = new THREE.Mesh(new THREE.BoxGeometry(0.22, 0.3, 0.12), MAT.darkCarbon);
  root.add(chassis);

  // Silver structural corner rails & gold MLI thermal patch
  const mliPatch = new THREE.Mesh(new THREE.BoxGeometry(0.18, 0.24, 0.126), MAT.goldFoil);
  root.add(mliPatch);

  // Dual optical camera lenses on +Y / +Z face
  for (const sx of [-0.048, 0.048]) {
    const bezel = new THREE.Mesh(new THREE.CylinderGeometry(0.026, 0.028, 0.03, 14), MAT.silverMetal);
    bezel.rotation.x = Math.PI / 2;
    bezel.position.set(sx, 0.05, 0.07);
    root.add(bezel);
    const lens = new THREE.Mesh(new THREE.CircleGeometry(0.02, 12), MAT.darkGlass);
    lens.position.set(sx, 0.05, 0.086);
    root.add(lens);
  }

  // S-band white patch antenna + tiny UHF whip
  const patch = new THREE.Mesh(new THREE.BoxGeometry(0.08, 0.08, 0.015), MAT.whiteThermal);
  patch.position.set(0, -0.06, 0.068);
  root.add(patch);

  addStrut(root, new THREE.Vector3(0.08, 0.15, 0), new THREE.Vector3(0.12, 0.34, 0.03), 0.004, MAT.silverMetal);

  // Two compact single-panel deployable solar wings
  const wL = createSolarWing(-1, 1, 0.28, 0.18, { yokeLen: 0.06 });
  wL.position.x = -0.11;
  const wR = createSolarWing(1, 1, 0.28, 0.18, { yokeLen: 0.06 });
  wR.position.x = 0.11;
  root.add(wL, wR);

  return { model: root, plume: null, parts: {} };
}

// 1.11 DRO-B Companion Microsatellite (CAS)
function buildDROBSubAssembly(withPlume = true) {
  const g = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.26, 0.26, 0.24), MAT.goldFoil);
  g.add(bus);

  const rad = new THREE.Mesh(new THREE.BoxGeometry(0.27, 0.17, 0.16), MAT.silverMetal);
  g.add(rad);

  // K-band Inter-Satellite Link (ISL) dish on top
  const islDish = createParabolicDish(0.11, 0.032, MAT.whiteThermal);
  islDish.position.set(0, 0.145, 0.03);
  g.add(islDish);

  // Two 2-panel solar wings
  const wL = createSolarWing(-1, 2, 0.26, 0.2, { yokeLen: 0.12 });
  wL.position.x = -0.13;
  const wR = createSolarWing(1, 2, 0.26, 0.2, { yokeLen: 0.12 });
  wR.position.x = 0.13;
  g.add(wL, wR);

  let plume = null;
  if (withPlume) {
    const res = createEngineNozzle(0.032, 0.065, 0.12, true);
    res.group.position.y = -0.13;
    g.add(res.group);
    plume = res.plume;
  }
  return { group: g, plume };
}

// 1.12 DRO-A Primary (08_DRO_AB): CAS satellite with K-band/laser ISL + docked DRO-B before separation
function buildDROAModel() {
  const root = new THREE.Group();

  // Compact trapezoidal/rectangular CAS bus
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.34, 0.28), MAT.goldFoil);
  bus.position.y = -0.06;
  root.add(bus);

  const rad = new THREE.Mesh(new THREE.BoxGeometry(0.334, 0.22, 0.19), MAT.silverMetal);
  rad.position.y = -0.06;
  root.add(rad);

  // Laser & K-band Inter-Satellite Link (ISL) terminal + parabolic dish on +Z side
  const islDish = createParabolicDish(0.16, 0.045, MAT.whiteThermal);
  islDish.position.set(0.05, -0.02, 0.22);
  islDish.rotation.x = Math.PI / 2;
  root.add(islDish);

  const laserTerm = new THREE.Mesh(new THREE.CylinderGeometry(0.032, 0.038, 0.08, 12), MAT.darkCarbon);
  laserTerm.rotation.x = Math.PI / 2;
  laserTerm.position.set(-0.08, 0.02, 0.17);
  root.add(laserTerm);

  // Two 2-panel solar wings
  const wL = createSolarWing(-1, 2, 0.32, 0.24, { yokeLen: 0.15 });
  wL.position.set(-0.16, -0.06, 0);
  const wR = createSolarWing(1, 2, 0.32, 0.24, { yokeLen: 0.15 });
  wR.position.set(0.16, -0.06, 0);
  root.add(wL, wR);

  // Aft main propulsion engine
  const { group: eng, plume } = createEngineNozzle(0.042, 0.085, 0.16);
  eng.position.y = -0.23;
  root.add(eng);

  // Docked DRO-B on top (+Y) until 2024-08-28 separation
  const { group: droBGroup } = buildDROBSubAssembly(false);
  droBGroup.scale.setScalar(0.82);
  droBGroup.position.y = 0.24;
  root.add(droBGroup);

  return { model: root, plume, parts: { droBGroup } };
}

function buildDROBModel() {
  const { group, plume } = buildDROBSubAssembly(true);
  return { model: group, plume, parts: {} };
}

// ==================== 2. NASA APOLLO PROGRAM ====================

// Authentic Faceted Grumman Lunar Module Sub-Assembly (used both docked and standalone)
function createApolloLMAscentCabin() {
  const g = new THREE.Group();

  // Forward crew cabin cylinder/faceted housing (dark titanium & silver)
  const midCabin = new THREE.Mesh(new THREE.CylinderGeometry(0.145, 0.155, 0.17, 8), MAT.titanium);
  midCabin.rotation.y = Math.PI / 8;
  g.add(midCabin);

  // Front cockpit visor face (+Z) with 2 iconic triangular/recessed windows
  const frontFace = new THREE.Mesh(new THREE.BoxGeometry(0.17, 0.14, 0.08), MAT.silverMetal);
  frontFace.position.set(0, 0.0, 0.11);
  g.add(frontFace);

  for (const sx of [-0.045, 0.045]) {
    const win = new THREE.Mesh(new THREE.BoxGeometry(0.04, 0.038, 0.015), MAT.darkGlass);
    win.position.set(sx, 0.02, 0.148);
    win.rotation.z = sx > 0 ? -0.22 : 0.22;
    g.add(win);
  }

  // Forward ingress/egress square hatch below windows
  const porchHatch = new THREE.Mesh(new THREE.BoxGeometry(0.06, 0.055, 0.016), MAT.darkCarbon);
  porchHatch.position.set(0, -0.038, 0.148);
  g.add(porchHatch);

  // Rear equipment bay box (-Z)
  const aftBay = new THREE.Mesh(new THREE.BoxGeometry(0.15, 0.13, 0.11), MAT.darkCarbon);
  aftBay.position.set(0, 0.01, -0.12);
  g.add(aftBay);

  // Side propellant tank bulges (+/- X)
  for (const sx of [-1, 1]) {
    const tank = new THREE.Mesh(new THREE.SphereGeometry(0.068, 12, 10), MAT.silverMetal);
    tank.scale.set(0.75, 1.0, 1.0);
    tank.position.set(sx * 0.14, -0.01, -0.01);
    g.add(tank);

    // 4 RCS thruster quads on ascent stage corners
    const q = createRCSQuad(0.75);
    q.position.set(sx * 0.175, 0.02, 0.09);
    g.add(q);
    const q2 = createRCSQuad(0.75);
    q2.position.set(sx * 0.175, 0.02, -0.09);
    g.add(q2);
  }

  // Top docking tunnel & hatch (+Y)
  const hatch = new THREE.Mesh(new THREE.CylinderGeometry(0.055, 0.07, 0.065, 12), MAT.silverMetal);
  hatch.position.y = 0.11;
  g.add(hatch);

  // Steerable S-band parabolic dish + Rendezvous Radar dish on upper front
  const sDish = createParabolicDish(0.062, 0.02, MAT.whiteThermal);
  sDish.position.set(0.075, 0.115, 0.09);
  sDish.rotation.x = 0.7;
  g.add(sDish);

  const rDish = createParabolicDish(0.05, 0.016, MAT.silverMetal);
  rDish.position.set(-0.06, 0.12, 0.095);
  rDish.rotation.x = 0.45;
  g.add(rDish);

  return g;
}

function createApolloLMDescentStage(isJMission = false, flipY = false) {
  const g = new THREE.Group();
  const sgn = flipY ? -1 : 1;

  // Iconic octagonal amber/gold Kapton foil descent stage
  const octBus = new THREE.Mesh(new THREE.CylinderGeometry(0.21, 0.21, 0.18, 8), MAT.amberFoil);
  octBus.rotation.y = Math.PI / 8;
  g.add(octBus);

  // Dark thermal blanket corner panels on alternating octagonal faces
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const panel = new THREE.Mesh(new THREE.BoxGeometry(0.14, 0.15, 0.015), MAT.darkCarbon);
    panel.position.set(Math.cos(a) * 0.195, 0, Math.sin(a) * 0.195);
    panel.rotation.y = -a + Math.PI / 2;
    g.add(panel);
  }

  // J-Mission (Apollo 15-17): Stowed Lunar Roving Vehicle (LRV) folded in Quadrant 1
  if (isJMission) {
    const lrvBay = new THREE.Mesh(new THREE.BoxGeometry(0.11, 0.13, 0.045), MAT.whiteThermal);
    lrvBay.position.set(0.145, 0, 0.145);
    lrvBay.rotation.y = Math.PI / 4;
    g.add(lrvBay);
  }

  // 4 Articulated Landing Legs with A-frame struts, circular footpads & lunar surface contact probes
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2;
    g.add(
      createArticulatedLeg(
        a,
        0.2,
        0.04 * sgn,
        0.36,
        -0.24 * sgn,
        MAT.goldFoil,
        MAT.goldFoil,
        !flipY
      )
    );
  }

  return g;
}

// 2.1 Apollo CSM (+ optional docked LM, Apollo 8 / 10-14 / 13 / 15-17)
function buildApolloCSMModel({ includeLM = true, isJMission = false, isApollo13 = false } = {}) {
  const root = new THREE.Group();

  // --- SERVICE MODULE (SM) ---
  const sm = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.56, 28), MAT.silverMetal);
  sm.position.y = -0.1;
  root.add(sm);

  // 4 White SM thermal radiator panels + 4 RCS Quad Pods
  for (let i = 0; i < 4; i++) {
    const ang = (i * Math.PI) / 2 + Math.PI / 4;
    const rad = new THREE.Mesh(new THREE.BoxGeometry(0.14, 0.34, 0.018), MAT.whiteThermal);
    rad.position.set(Math.cos(ang) * 0.238, -0.1, Math.sin(ang) * 0.238);
    rad.rotation.y = -ang + Math.PI / 2;
    root.add(rad);

    const rcs = createRCSQuad(1.0);
    rcs.position.set(Math.cos(ang) * 0.262, 0.09, Math.sin(ang) * 0.262);
    rcs.rotation.y = -ang + Math.PI / 2;
    root.add(rcs);
  }

  // Apollo 15-17 J-Mission: Open SIM (Scientific Instrument Module) Bay on SM side
  if (isJMission) {
    const simRecess = new THREE.Mesh(new THREE.BoxGeometry(0.14, 0.36, 0.04), MAT.darkCarbon);
    simRecess.position.set(-0.228, -0.09, 0);
    simRecess.rotation.y = Math.PI / 2;
    root.add(simRecess);

    const mapCam = new THREE.Mesh(new THREE.CylinderGeometry(0.032, 0.032, 0.06, 12), MAT.goldFoil);
    mapCam.rotation.z = Math.PI / 2;
    mapCam.position.set(-0.245, -0.01, 0.02);
    root.add(mapCam);

    const panCam = new THREE.Mesh(new THREE.CylinderGeometry(0.026, 0.03, 0.07, 12), MAT.silverMetal);
    panCam.rotation.z = Math.PI / 2;
    panCam.position.set(-0.245, -0.13, -0.02);
    root.add(panCam);
  }

  // Apollo 13: Darkened Sector 4 panel depicting O2 tank rupture bay
  if (isApollo13) {
    const dmgBay = new THREE.Mesh(new THREE.BoxGeometry(0.15, 0.36, 0.035), MAT.darkCarbon);
    dmgBay.position.set(0.228, -0.1, 0);
    dmgBay.rotation.y = Math.PI / 2;
    root.add(dmgBay);
  }

  // SPS AJ10-137 Large Bell Engine Nozzle
  const { group: sps, plume } = createEngineNozzle(0.078, 0.17, 0.32);
  sps.position.y = -0.38;
  root.add(sps);

  // Iconic S-Band 4-Dish High-Gain Antenna Cluster on aft-side boom
  const hgaBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.009, 0.009, 0.28, 6), MAT.silverMetal);
  hgaBoom.position.set(0.24, -0.33, 0.12);
  hgaBoom.rotation.z = -0.6;
  root.add(hgaBoom);

  const hgaCluster = new THREE.Group();
  hgaCluster.position.set(0.35, -0.44, 0.16);
  hgaCluster.rotation.set(0.4, 0, -0.6);
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const miniDish = createParabolicDish(0.044, 0.014, MAT.whiteThermal);
    miniDish.position.set(Math.cos(a) * 0.048, 0, Math.sin(a) * 0.048);
    hgaCluster.add(miniDish);
  }
  root.add(hgaCluster);

  // --- COMMAND MODULE (CM) ---
  const cm = new THREE.Mesh(new THREE.CylinderGeometry(0.075, 0.242, 0.33, 28), MAT.silverTile);
  cm.position.y = 0.355;
  root.add(cm);

  // Dark ablative heatshield base rim
  const rim = new THREE.Mesh(new THREE.TorusGeometry(0.242, 0.016, 8, 28), MAT.darkCarbon);
  rim.rotation.x = Math.PI / 2;
  rim.position.y = 0.19;
  root.add(rim);

  // 3 visible forward/side recessed dark cockpit windows on CM cone
  for (const ang of [-0.45, 0, 0.45]) {
    const win = new THREE.Mesh(new THREE.BoxGeometry(0.044, 0.032, 0.015), MAT.darkGlass);
    win.position.set(Math.sin(ang) * 0.165, 0.34, Math.cos(ang) * 0.165);
    win.rotation.set(-0.46, ang, 0);
    root.add(win);
  }

  // Forward Docking Probe (visible on Apollo 8 or after LM undocking)
  const probe = new THREE.Mesh(new THREE.CylinderGeometry(0.014, 0.032, 0.14, 10), MAT.titanium);
  probe.position.y = 0.57;
  root.add(probe);

  // Optional Lunar Module docked nose-to-nose (+Y)
  let lmGroup = null;
  if (includeLM) {
    lmGroup = new THREE.Group();
    // Nose-to-nose: LM Ascent Stage attaches to CM nose, LM Descent Stage faces +Y
    const ascDocked = createApolloLMAscentCabin();
    ascDocked.rotation.x = Math.PI;
    ascDocked.position.y = 0.08;
    lmGroup.add(ascDocked);

    const descDocked = createApolloLMDescentStage(isJMission, true);
    descDocked.position.y = 0.27;
    lmGroup.add(descDocked);

    lmGroup.position.y = 0.56;
    root.add(lmGroup);
    probe.visible = false;
  }

  return { model: root, plume, parts: { lmGroup, probeGroup: probe } };
}

// 2.2 Standalone Apollo Lunar Module (lm_ops branch: +Y Ascent up, -Y Descent down)
function buildApolloLMModel(isJMission = false) {
  const root = new THREE.Group();

  const ascentGroup = new THREE.Group();
  const cabin = createApolloLMAscentCabin();
  cabin.position.y = 0.14;
  ascentGroup.add(cabin);

  const { group: apsEng, plume: ascentPlume } = createEngineNozzle(0.032, 0.068, 0.12);
  apsEng.position.y = 0.03;
  ascentGroup.add(apsEng);
  root.add(ascentGroup);

  const descentGroup = createApolloLMDescentStage(isJMission, false);
  descentGroup.position.y = -0.07;

  const { group: lmdeEng, plume: descentPlume } = createEngineNozzle(0.052, 0.115, 0.2);
  lmdeEng.position.y = -0.095;
  descentGroup.add(lmdeEng);
  root.add(descentGroup);

  return {
    model: root,
    plume: descentPlume,
    parts: { descentGroup, descentPlume, ascentPlume },
  };
}

// 2.3 Apollo 15/16 Particles & Fields Subsatellite (pfs1 / pfs2): Hexagonal solar prism + 3 radial booms!
function buildApolloPFSModel() {
  const root = new THREE.Group();

  // Authentic 78 cm long x 36 cm hexagonal spin-stabilized prism wrapped in body-mounted solar cells
  const core = new THREE.Mesh(new THREE.CylinderGeometry(0.13, 0.13, 0.34, 6), MAT.solarCell);
  root.add(core);

  // Silver aluminum end caps
  const topCap = new THREE.Mesh(new THREE.CylinderGeometry(0.12, 0.132, 0.035, 6), MAT.silverMetal);
  topCap.position.y = 0.185;
  root.add(topCap);

  const botCap = new THREE.Mesh(new THREE.CylinderGeometry(0.132, 0.12, 0.035, 6), MAT.silverMetal);
  botCap.position.y = -0.185;
  root.add(botCap);

  // 3 Iconic 1.5 m Radial Deployable Booms (Magnetometer + S-band antenna) at 120°
  for (let k = 0; k < 3; k++) {
    const a = (k * Math.PI * 2) / 3;
    const p0 = new THREE.Vector3(Math.cos(a) * 0.12, -0.15, Math.sin(a) * 0.12);
    const p1 = new THREE.Vector3(Math.cos(a) * 0.62, -0.22, Math.sin(a) * 0.62);
    addStrut(root, p0, p1, 0.007, MAT.silverMetal);

    // Spherical magnetometer / sensor tip on boom end
    const tip = new THREE.Mesh(new THREE.SphereGeometry(0.022, 10, 8), MAT.goldFoil);
    tip.position.copy(p1);
    root.add(tip);
  }

  return { model: root, plume: null, parts: {} };
}

// ==================== 3. NASA ARTEMIS & CISLUNAR MISSIONS ====================

// 3.1 CAPSTONE (CAPSTONE): Authentic 12U CubeSat (~20x20x30 cm) + 2 wide 3-panel wings + flat X/S-band array
function buildCapstoneModel() {
  const root = new THREE.Group();

  // Compact 12U CubeSat rectangular anodized bus (20 x 30 x 20 cm proportion)
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.2, 0.3, 0.2), MAT.darkCarbon);
  root.add(bus);

  // Silver structural frame bands & gold MLI thermal blankets on side faces
  const goldSide = new THREE.Mesh(new THREE.BoxGeometry(0.17, 0.24, 0.206), MAT.goldFoil);
  root.add(goldSide);
  const silverSide = new THREE.Mesh(new THREE.BoxGeometry(0.206, 0.25, 0.16), MAT.silverMetal);
  root.add(silverSide);

  // Distinctive flat white/gold X-band/S-band slotted-array high-gain patch antenna on +Z face
  const hgaPlate = new THREE.Mesh(new THREE.BoxGeometry(0.17, 0.21, 0.018), MAT.whiteThermal);
  hgaPlate.position.set(0, 0.01, 0.115);
  root.add(hgaPlate);
  const hgaFace = new THREE.Mesh(new THREE.BoxGeometry(0.145, 0.185, 0.006), MAT.goldFoil);
  hgaFace.position.set(0, 0.01, 0.126);
  root.add(hgaFace);

  // Star tracker optical baffle & S-band omni stub on +Y deck
  const baffle = new THREE.Mesh(new THREE.CylinderGeometry(0.028, 0.02, 0.055, 12), MAT.darkCarbon);
  baffle.position.set(0.045, 0.175, 0.03);
  baffle.rotation.z = -0.3;
  root.add(baffle);

  addStrut(root, new THREE.Vector3(-0.05, 0.15, -0.04), new THREE.Vector3(-0.05, 0.26, -0.04), 0.005, MAT.silverMetal);

  // Two wide 3-panel rectangular deployable solar wings (large relative to 12U bus)
  const wL = createSolarWing(-1, 3, 0.26, 0.19, { yokeLen: 0.09, frameMat: MAT.darkCarbon });
  wL.position.set(-0.1, 0.02, 0);
  const wR = createSolarWing(1, 3, 0.26, 0.19, { yokeLen: 0.09, frameMat: MAT.darkCarbon });
  wR.position.set(0.1, 0.02, 0);
  root.add(wL, wR);

  // Stellar Exploration 8-thruster hydrazine propulsion module at -Y (NO large bell nozzle!)
  const propPlate = new THREE.Mesh(new THREE.BoxGeometry(0.18, 0.035, 0.18), MAT.titanium);
  propPlate.position.y = -0.165;
  root.add(propPlate);

  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const tinyNoz = new THREE.Mesh(new THREE.ConeGeometry(0.014, 0.035, 8), MAT.darkNozzle);
    tinyNoz.position.set(Math.cos(a) * 0.068, -0.195, Math.sin(a) * 0.068);
    root.add(tinyNoz);
  }

  // Compact central thruster plume for CAPSTONE burns
  const { group: microEng, plume } = createEngineNozzle(0.016, 0.032, 0.06);
  microEng.position.y = -0.175;
  root.add(microEng);

  return { model: root, plume, parts: {} };
}

// 3.2 Orion MPCV (ARTEMIS_1 / ARTEMIS_2): 32.5° Silver-Tile CM + CMA + ESA ESM + 4 X-Wing Solar Arrays
function buildOrionModel(isArtemis2 = false) {
  const root = new THREE.Group();

  // --- CREW MODULE (CM): 32.5° blunt cone with reflective silver thermal protection tiles ---
  const cmBody = new THREE.Mesh(new THREE.CylinderGeometry(0.11, 0.275, 0.235, 28), MAT.silverTile);
  cmBody.position.y = 0.295;
  root.add(cmBody);

  // Forward bay cover & docking ring
  const forwardCap = new THREE.Mesh(new THREE.CylinderGeometry(0.075, 0.112, 0.055, 20), MAT.whiteThermal);
  forwardCap.position.y = 0.435;
  root.add(forwardCap);

  const dockCollar = new THREE.Mesh(new THREE.TorusGeometry(0.068, 0.01, 8, 20), MAT.titanium);
  dockCollar.rotation.x = Math.PI / 2;
  dockCollar.position.y = 0.465;
  root.add(dockCollar);

  // 4 Recessed dark cockpit windows around upper CM cone
  for (const ang of [-0.55, -0.18, 0.18, 0.55]) {
    const win = new THREE.Mesh(new THREE.BoxGeometry(0.045, 0.032, 0.016), MAT.darkGlass);
    win.position.set(Math.sin(ang) * 0.182, 0.315, Math.cos(ang) * 0.182);
    win.rotation.set(-0.56, ang, 0);
    root.add(win);
  }

  // Dark Avcoat ablative heatshield
  const heatshield = new THREE.Mesh(new THREE.CylinderGeometry(0.28, 0.262, 0.038, 28), MAT.darkCarbon);
  heatshield.position.y = 0.165;
  root.add(heatshield);

  // --- CREW MODULE ADAPTER (CMA) ---
  const cma = new THREE.Mesh(new THREE.CylinderGeometry(0.258, 0.24, 0.085, 24), MAT.titanium);
  cma.position.y = 0.105;
  root.add(cma);

  // Artemis II ("Integrity"): O2O Optical Communications laser terminal dome on CMA side
  if (isArtemis2) {
    const o2o = new THREE.Mesh(new THREE.SphereGeometry(0.032, 12, 10), MAT.whiteThermal);
    o2o.position.set(0.245, 0.115, 0.06);
    root.add(o2o);
  }

  // --- EUROPEAN SERVICE MODULE (ESM) ---
  const esm = new THREE.Mesh(new THREE.CylinderGeometry(0.236, 0.236, 0.34, 24), MAT.silverMetal);
  esm.position.y = -0.105;
  root.add(esm);

  // White thermal radiator panels around ESM
  const radBand = new THREE.Mesh(
    new THREE.CylinderGeometry(0.243, 0.243, 0.23, 16, 1, true),
    MAT.whiteThermal
  );
  radBand.position.y = -0.095;
  root.add(radBand);

  // ESA accent stripe on ESM
  const esaBand = new THREE.Mesh(
    new THREE.CylinderGeometry(0.245, 0.245, 0.025, 20, 1, true),
    isArtemis2 ? MAT.esaBlue : MAT.titanium
  );
  esaBand.position.y = -0.22;
  root.add(esaBand);

  // Aft gold-foil thermal bulkhead
  const aftCap = new THREE.Mesh(new THREE.CylinderGeometry(0.225, 0.21, 0.025, 20), MAT.goldFoil);
  aftCap.position.y = -0.275;
  root.add(aftCap);

  // 4 Iconic Swept-Back X-Wing Solar Arrays (45°, 135°, 225°, 315°)
  for (let k = 0; k < 4; k++) {
    const az = (k * Math.PI) / 2 + Math.PI / 4;
    const pivot = new THREE.Group();
    pivot.position.set(0, -0.085, 0);
    pivot.rotation.y = az;

    const wing = createSolarWing(1, 3, 0.31, 0.185, { yokeLen: 0.16 });
    wing.position.set(0.236, 0, 0);
    wing.rotation.z = -0.24; // Swept-back X-wing cant
    pivot.add(wing);
    root.add(pivot);

    // 4 RCS thruster pods around ESM
    const rcsAz = (k * Math.PI) / 2;
    const rcs = createRCSQuad(0.85);
    rcs.position.set(Math.cos(rcsAz) * 0.255, -0.04, Math.sin(rcsAz) * 0.255);
    rcs.rotation.y = -rcsAz + Math.PI / 2;
    root.add(rcs);
  }

  // Main OMS-E (AJ10-190) Engine Bell + Plume
  const { group: eng, plume } = createEngineNozzle(0.06, 0.125, 0.23);
  eng.position.y = -0.285;
  root.add(eng);

  // 4 Pairs (8 total) of Auxiliary R-4D-11 Thrusters around aft ring
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 8;
    for (const da of [-0.14, 0.14]) {
      const aux = new THREE.Mesh(new THREE.ConeGeometry(0.018, 0.055, 8), MAT.darkNozzle);
      aux.position.set(Math.cos(a + da) * 0.188, -0.305, Math.sin(a + da) * 0.188);
      root.add(aux);
    }
  }

  return { model: root, plume, parts: {} };
}

// ==================== US LUNAR ORBITERS (CLEMENTINE, LP, GRAIL, LADEE) ====================
function buildClementineModel() {
  const root = new THREE.Group();
  // Octagonal prism bus (1.88 m tall x 1.14 m wide) with silver/gold MLI
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.19, 0.19, 0.42, 8), MAT.goldFoil);
  root.add(bus);
  // Top high-gain parabolic dish (1.1 m)
  const dish = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.03, 0.06, 20, 1, true), MAT.whiteCeramic);
  dish.position.y = 0.24;
  root.add(dish);
  // Dual single-axis gimbaled GaAs solar arrays
  for (const s of [-1, 1]) {
    const wing = createSolarWing(1, 2, 0.24, 0.15, { yokeLen: 0.12 });
    wing.position.set(s * 0.20, 0.0, 0);
    if (s < 0) wing.rotation.y = Math.PI;
    root.add(wing);
  }
  const { group: eng, plume } = createEngineNozzle(0.035, 0.08, 0.14);
  eng.position.y = -0.22;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildLunarProspectorModel() {
  const root = new THREE.Group();
  // Spin-stabilized graphite-epoxy drum (1.36 m diameter x 1.28 m tall) covered with solar cells
  const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.28, 24), MAT.solarCell || MAT.darkMetal);
  root.add(drum);
  const topCap = new THREE.Mesh(new THREE.CylinderGeometry(0.23, 0.23, 0.02, 24), MAT.goldFoil);
  topCap.position.y = 0.145;
  root.add(topCap);
  // Tall helical S-band mast antenna on top
  const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.015, 0.02, 0.26, 10), MAT.whiteCeramic);
  mast.position.y = 0.28;
  root.add(mast);
  // Three iconic 2.5 m radial science booms (120 deg apart)
  for (let k = 0; k < 3; k++) {
    const a = (k * 2 * Math.PI) / 3;
    const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.008, 0.52, 8), MAT.silverMetal || MAT.whiteCeramic);
    boom.rotation.z = Math.PI / 2;
    boom.rotation.y = a;
    boom.position.set(Math.cos(a) * 0.48, 0.02, Math.sin(a) * 0.48);
    root.add(boom);
    const tip = new THREE.Mesh(new THREE.BoxGeometry(0.05, 0.05, 0.05), MAT.goldFoil);
    tip.position.set(Math.cos(a) * 0.74, 0.02, Math.sin(a) * 0.74);
    root.add(tip);
  }
  const { group: eng, plume } = createEngineNozzle(0.025, 0.055, 0.10);
  eng.position.y = -0.15;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildGRAILModel(isFlow = false) {
  const root = new THREE.Group();
  // Compact washing-machine-sized rectangular bus (Ebb & Flow twin)
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.26, 0.30, 0.24), MAT.goldFoil);
  root.add(bus);
  // Distinct Ka-band LGRS horn on forward face (amber accent on Flow)
  const horn = new THREE.Mesh(new THREE.ConeGeometry(0.055, 0.10, 12), isFlow ? MAT.goldFoil : MAT.whiteCeramic);
  horn.rotation.x = Math.PI / 2;
  horn.position.set(0, 0.06, 0.16);
  root.add(horn);
  // Two fixed solar array wings
  for (const s of [-1, 1]) {
    const wing = createSolarWing(1, 2, 0.26, 0.16, { yokeLen: 0.09 });
    wing.position.set(s * 0.14, 0.02, 0);
    if (s < 0) wing.rotation.y = Math.PI;
    root.add(wing);
  }
  const { group: eng, plume } = createEngineNozzle(0.02, 0.045, 0.08);
  eng.position.y = -0.16;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildLADEEModel() {
  const root = new THREE.Group();
  // Modular Common Spacecraft Bus (octagonal body-mounted solar panels, 2.37 m x 1.85 m)
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.44, 8), MAT.solarCell || MAT.darkMetal);
  root.add(bus);
  const topDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.22, 0.22, 0.03, 8), MAT.goldFoil);
  topDeck.position.y = 0.23;
  root.add(topDeck);
  // LLCD optical laser terminal telescope + LDEX dust collector on top deck
  const llcd = new THREE.Mesh(new THREE.CylinderGeometry(0.045, 0.055, 0.11, 12), MAT.whiteCeramic);
  llcd.position.set(0.08, 0.29, 0.04);
  root.add(llcd);
  const ldex = new THREE.Mesh(new THREE.CylinderGeometry(0.06, 0.04, 0.08, 12), MAT.goldFoil);
  ldex.position.set(-0.08, 0.28, -0.04);
  root.add(ldex);
  const { group: eng, plume } = createEngineNozzle(0.035, 0.075, 0.13);
  eng.position.y = -0.23;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// ==================== 4. ARTEMIS P1/P2 & INTERNATIONAL LUNAR MISSIONS ====================

function buildArtemisThemisModel(isP2 = false) {
  const root = new THREE.Group();
  // Compact octagonal spin-stabilized THEMIS bus (0.84 m cube) with body-mounted solar panels
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.22, 0.2, 0.22), MAT.solarCell);
  root.add(bus);
  const topCap = new THREE.Mesh(new THREE.BoxGeometry(0.2, 0.025, 0.2), isP2 ? MAT.amberFoil : MAT.goldFoil);
  topCap.position.y = 0.11;
  root.add(topCap);
  // 4 Iconic long THEMIS wire electric-field booms + 2 magnetometer stacer booms
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    addStrut(root, new THREE.Vector3(Math.cos(a) * 0.11, 0, Math.sin(a) * 0.11),
      new THREE.Vector3(Math.cos(a) * 0.65, 0, Math.sin(a) * 0.65), 0.004, MAT.silverMetal);
    const tip = new THREE.Mesh(new THREE.SphereGeometry(0.016, 8, 8), MAT.goldFoil);
    tip.position.set(Math.cos(a) * 0.65, 0, Math.sin(a) * 0.65);
    root.add(tip);
  }
  const { group: eng, plume } = createEngineNozzle(0.015, 0.032, 0.06);
  eng.position.y = -0.11;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildHitenModel(isHagoromo = false) {
  const root = new THREE.Group();
  if (isHagoromo) {
    // 26-sided polyhedron (40 cm, 12 kg) covered in solar cells
    const poly = new THREE.Mesh(new THREE.IcosahedronGeometry(0.14, 1), MAT.solarCell);
    root.add(poly);
    const { group: eng, plume } = createEngineNozzle(0.02, 0.04, 0.06);
    eng.position.y = -0.14;
    root.add(eng);
    return { model: root, plume, parts: {} };
  }
  // Cylindrical spin-stabilized bus (1.4 m dia x 0.8 m tall) wrapped in solar cells
  const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.28, 24), MAT.solarCell);
  root.add(drum);
  const topDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.22, 0.24, 0.02, 24), MAT.goldFoil);
  topDeck.position.y = 0.15;
  root.add(topDeck);
  const dish = new THREE.Mesh(new THREE.CylinderGeometry(0.09, 0.02, 0.05, 16), MAT.whiteThermal);
  dish.position.y = 0.19;
  root.add(dish);
  const { group: eng, plume } = createEngineNozzle(0.022, 0.045, 0.08);
  eng.position.y = -0.15;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildKaguyaModel(subSat = "") {
  const root = new THREE.Group();
  if (subSat) {
    // Okina / Ouna octagonal spin-stabilized 53 kg subsatellites
    const oct = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.16, 0.18, 8), MAT.solarCell);
    root.add(oct);
    const cap = new THREE.Mesh(new THREE.CylinderGeometry(0.15, 0.15, 0.02, 8), subSat === "okina" ? MAT.goldFoil : MAT.silverMetal);
    cap.position.y = 0.1;
    root.add(cap);
    return { model: root, plume: null, parts: {} };
  }
  // Tall rectangular Kaguya (SELENE) bus (2.1x2.1x4.8 m) with 1 long solar paddle & 4 radar sounder antennas
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.24, 0.52, 0.24), MAT.goldFoil);
  root.add(bus);
  const hga = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.03, 0.06, 20), MAT.whiteThermal);
  hga.position.set(0.14, 0.15, 0);
  hga.rotation.z = -Math.PI / 2;
  root.add(hga);
  const wing = createSolarWing(-1, 4, 0.28, 0.22, { yokeLen: 0.1 });
  wing.position.set(-0.12, 0.08, 0);
  root.add(wing);
  // 4 Lunar Radar Sounder (LRS) 15 m dipole booms
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2;
    addStrut(root, new THREE.Vector3(0, -0.2, 0), new THREE.Vector3(Math.cos(a) * 0.55, -0.22, Math.sin(a) * 0.55), 0.004, MAT.silverMetal);
  }
  const { group: eng, plume } = createEngineNozzle(0.04, 0.085, 0.14);
  eng.position.y = -0.27;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildChandrayaan3Model(isPM = false) {
  const root = new THREE.Group();
  if (isPM) {
    // Propulsion Module: gold-foil box bus + single solar panel + 440 N LAM
    const pm = new THREE.Mesh(new THREE.BoxGeometry(0.28, 0.28, 0.28), MAT.goldFoil);
    root.add(pm);
    const wing = createSolarWing(1, 2, 0.26, 0.22, { yokeLen: 0.08 });
    wing.position.set(0.14, 0, 0);
    root.add(wing);
    const { group: eng, plume } = createEngineNozzle(0.04, 0.085, 0.15);
    eng.position.y = -0.15;
    root.add(eng);
    return { model: root, plume, parts: {} };
  }
  // Vikram Lander: gold-foil tapered trapezoidal lander + 4 landing legs + side solar panels
  const body = new THREE.Mesh(new THREE.CylinderGeometry(0.2, 0.28, 0.3, 4), MAT.goldFoil);
  body.rotation.y = Math.PI / 4;
  root.add(body);
  const panel = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.24, 0.02), MAT.solarCell);
  panel.position.set(0, 0.01, 0.21);
  root.add(panel);
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    addStrut(root, new THREE.Vector3(Math.cos(a) * 0.22, -0.12, Math.sin(a) * 0.22),
      new THREE.Vector3(Math.cos(a) * 0.38, -0.34, Math.sin(a) * 0.38), 0.012, MAT.silverMetal);
    const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.045, 0.045, 0.015, 10), MAT.titanium);
    pad.position.set(Math.cos(a) * 0.38, -0.34, Math.sin(a) * 0.38);
    root.add(pad);
  }
  const { group: eng, plume } = createEngineNozzle(0.045, 0.09, 0.15);
  eng.position.y = -0.16;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildSLIMModel() {
  const root = new THREE.Group();
  // Compact golden box-like SLIM lander with wrap-around solar cell sheet & twin 500 N OME nozzles
  const body = new THREE.Mesh(new THREE.BoxGeometry(0.28, 0.26, 0.22), MAT.goldFoil);
  root.add(body);
  const solarWrap = new THREE.Mesh(new THREE.BoxGeometry(0.29, 0.22, 0.03), MAT.solarCell);
  solarWrap.position.set(0, 0.02, 0.115);
  root.add(solarWrap);
  // 5 spherical 3D-printed crushable aluminum landing pads
  for (let k = 0; k < 4; k++) {
    const a = (k * Math.PI) / 2 + Math.PI / 4;
    const pad = new THREE.Mesh(new THREE.SphereGeometry(0.035, 10, 8), MAT.silverMetal);
    pad.position.set(Math.cos(a) * 0.18, -0.15, Math.sin(a) * 0.16);
    root.add(pad);
  }
  const { group: eng, plume } = createEngineNozzle(0.038, 0.075, 0.13);
  eng.position.y = -0.14;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildSMART1Model() {
  const root = new THREE.Group();
  // Compact 1 m cube ESA bus + iconic 14 m wide dual solar wings + glowing blue-cyan PPS-1350 Hall thruster
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.22, 0.22, 0.22), MAT.goldFoil);
  root.add(bus);
  const wL = createSolarWing(-1, 4, 0.3, 0.16, { yokeLen: 0.1 });
  wL.position.set(-0.11, 0, 0);
  const wR = createSolarWing(1, 4, 0.3, 0.16, { yokeLen: 0.1 });
  wR.position.set(0.11, 0, 0);
  root.add(wL, wR);
  const { group: eng, plume } = createEngineNozzle(0.025, 0.048, 0.07);
  eng.position.y = -0.12;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// ==================== 5. MARS EXPLORATION MISSIONS ====================

// 5.1 Tianwen-1 Orbiter + Detachable EDL Aeroshell Capsule (TIANWEN_1)
function buildTianwen1OrbiterModel() {
  const root = new THREE.Group();

  // Hexagonal gold-foil orbiter bus (SAST 509 Institute)
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.26, 0.34, 6), MAT.goldFoil);
  bus.position.y = -0.14;
  root.add(bus);

  const silverBand = new THREE.Mesh(new THREE.CylinderGeometry(0.256, 0.256, 0.14, 6), MAT.silverMetal);
  silverBand.position.y = -0.14;
  root.add(silverBand);

  // 2.5 m Steerable High-Gain Parabolic Antenna on +Z side
  const hgaBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.012, 0.16, 8), MAT.titanium);
  hgaBoom.rotation.x = Math.PI / 2;
  hgaBoom.position.set(0, -0.1, 0.28);
  root.add(hgaBoom);

  const hgaDish = createParabolicDish(0.26, 0.075, MAT.whiteThermal);
  hgaDish.position.set(0, -0.1, 0.36);
  hgaDish.rotation.x = Math.PI / 2 + 0.15;
  root.add(hgaDish);

  // Twin large 3-panel deep-space solar wings
  const wL = createSolarWing(-1, 3, 0.38, 0.26, { yokeLen: 0.18 });
  wL.position.set(-0.25, -0.14, 0);
  const wR = createSolarWing(1, 3, 0.38, 0.26, { yokeLen: 0.18 });
  wR.position.set(0.25, -0.14, 0);
  root.add(wL, wR);

  // 3000 N Main Bipropellant Engine Nozzle at -Y
  const { group: eng, plume } = createEngineNozzle(0.058, 0.118, 0.22);
  eng.position.y = -0.32;
  root.add(eng);

  // Detachable EDL Aeroshell Entry Capsule (contains Lander + Zhurong Rover) on +Y
  const edlCapsuleGroup = new THREE.Group();
  const sepRing = new THREE.Mesh(new THREE.TorusGeometry(0.2, 0.016, 8, 24), MAT.titanium);
  sepRing.rotation.x = Math.PI / 2;
  sepRing.position.y = 0.04;
  edlCapsuleGroup.add(sepRing);

  // 3.4 m blunt-cone heatshield (dark carbon) + white backshell
  const heatshield = new THREE.Mesh(new THREE.CylinderGeometry(0.32, 0.08, 0.12, 28), MAT.darkCarbon);
  heatshield.position.y = 0.11;
  edlCapsuleGroup.add(heatshield);

  const backshell = new THREE.Mesh(new THREE.CylinderGeometry(0.11, 0.32, 0.18, 28), MAT.whiteThermal);
  backshell.position.y = 0.26;
  edlCapsuleGroup.add(backshell);

  root.add(edlCapsuleGroup);

  return { model: root, plume, parts: { edlCapsuleGroup } };
}

// 5.2 Tianwen-1 Detached EDL Capsule / Zhurong Lander (lander_zhurong branch)
function buildTianwen1LanderModel() {
  const root = new THREE.Group();
  // Blunt-cone aeroshell + internal gold lander deck + 7500 N landing engine
  const heatshield = new THREE.Mesh(new THREE.CylinderGeometry(0.30, 0.07, 0.11, 28), MAT.darkCarbon);
  heatshield.position.y = -0.05;
  root.add(heatshield);

  const backshell = new THREE.Mesh(new THREE.CylinderGeometry(0.10, 0.30, 0.17, 28), MAT.whiteThermal);
  backshell.position.y = 0.09;
  root.add(backshell);

  const goldRing = new THREE.Mesh(new THREE.TorusGeometry(0.28, 0.014, 8, 24), MAT.goldFoil);
  goldRing.rotation.x = Math.PI / 2;
  goldRing.position.y = 0.005;
  root.add(goldRing);

  const { group: eng, plume } = createEngineNozzle(0.042, 0.085, 0.14);
  eng.position.y = -0.11;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// ==================== 6. INNER PLANET (MERCURY & VENUS) SPACECRAFT ====================

// 6.1 Mariner 10 (Octagonal bus, dual canted solar wings, 1.37 m HGA dish, 6 m mag boom)
function buildMariner10Model() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.22, 8), MAT.goldFoil);
  root.add(bus);

  const sunshade = new THREE.Mesh(new THREE.CylinderGeometry(0.27, 0.27, 0.02, 8), MAT.whiteThermal);
  sunshade.position.y = -0.12;
  root.add(sunshade);

  const dish = createParabolicDish(0.24, 0.075, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  dish.position.set(0.18, 0.24, 0.08);
  dish.rotation.set(0.55, 0, -0.45);
  root.add(dish);

  const lgaMast = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.014, 0.42, 8), MAT.silverMetal);
  lgaMast.position.set(-0.08, 0.30, -0.06);
  root.add(lgaMast);

  const wingL = createSolarWing(-1, 2, 0.34, 0.24, { yokeLen: 0.14 });
  wingL.position.set(-0.22, 0.02, 0);
  wingL.rotation.x = 0.28;
  const wingR = createSolarWing(1, 2, 0.34, 0.24, { yokeLen: 0.14 });
  wingR.position.set(0.22, 0.02, 0);
  wingR.rotation.x = -0.28;
  root.add(wingL, wingR);

  // 6 m magnetometer boom
  const magBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.010, 0.85, 6), MAT.titanium);
  magBoom.rotation.z = Math.PI / 2;
  magBoom.rotation.y = 0.5;
  magBoom.position.set(0.45, -0.04, -0.26);
  root.add(magBoom);

  const { group: eng, plume } = createEngineNozzle(0.028, 0.055, 0.10);
  eng.position.y = -0.13;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 6.2 MESSENGER (Curved white ceramic sunshade, compact composite bus, dual mirrored wings, 3.6 m boom)
function buildMessengerModel() {
  const root = new THREE.Group();
  // Iconic curved Nextel ceramic sunshade facing +Z
  const shield = new THREE.Mesh(
    new THREE.CylinderGeometry(0.38, 0.38, 0.56, 20, 1, true, -Math.PI * 0.38, Math.PI * 0.76),
    MAT.whiteThermal
  );
  shield.position.set(0, 0.02, -0.08);
  root.add(shield);

  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.28, 0.30, 0.26), MAT.darkCarbon);
  bus.position.set(0, 0.0, -0.05);
  root.add(bus);

  const topDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.16, 0.06, 8), MAT.goldFoil);
  topDeck.position.set(0, 0.18, -0.05);
  root.add(topDeck);

  const wingL = createSolarWing(-1, 2, 0.36, 0.22, { yokeLen: 0.16, frameMat: MAT.silverTile });
  wingL.position.set(-0.16, 0.02, -0.05);
  wingL.rotation.x = 0.35;
  const wingR = createSolarWing(1, 2, 0.36, 0.22, { yokeLen: 0.16, frameMat: MAT.silverTile });
  wingR.position.set(0.16, 0.02, -0.05);
  wingR.rotation.x = 0.35;
  root.add(wingL, wingR);

  // 3.6 m magnetometer boom extending aft (-Z)
  const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.011, 0.78, 6), MAT.silverMetal);
  boom.rotation.x = Math.PI / 2;
  boom.position.set(0, 0.02, -0.54);
  root.add(boom);

  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.set(0, -0.15, -0.05);
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 6.3 BepiColombo Cruise Stack (MTM + Twin 14 m Solar Wings + MPO + MOSIF/Mio)
function buildBepiColomboModel() {
  const root = new THREE.Group();
  // Rear MTM (Mercury Transfer Module)
  const mtm = new THREE.Mesh(new THREE.BoxGeometry(0.36, 0.26, 0.36), MAT.darkCarbon);
  mtm.position.y = -0.22;
  root.add(mtm);

  // Huge MTM twin solar wings (5 panels each)
  const wingL = createSolarWing(-1, 4, 0.34, 0.22, { yokeLen: 0.14 });
  wingL.position.set(-0.18, -0.22, 0);
  const wingR = createSolarWing(1, 4, 0.34, 0.22, { yokeLen: 0.14 });
  wingR.position.set(0.18, -0.22, 0);
  root.add(wingL, wingR);

  // Middle MPO (Mercury Planetary Orbiter — white high-temp thermal radiator)
  const mpo = new THREE.Mesh(new THREE.BoxGeometry(0.34, 0.26, 0.32), MAT.whiteThermal);
  mpo.position.y = 0.06;
  root.add(mpo);

  const hga = createParabolicDish(0.17, 0.05, MAT.whiteThermal, { rimMat: MAT.titanium });
  hga.position.set(0.24, 0.12, 0.06);
  hga.rotation.z = -Math.PI / 2.6;
  root.add(hga);

  // Upper MOSIF sunshield & octagonal Mio (MMO)
  const mosif = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.22, 0.16, 12), MAT.silverTile);
  mosif.position.y = 0.28;
  root.add(mosif);

  const mio = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.14, 0.10, 8), MAT.goldFoil);
  mio.position.y = 0.40;
  root.add(mio);

  // Quad QinetiQ T6 ion thruster cluster on MTM base
  const { group: eng, plume } = createEngineNozzle(0.035, 0.068, 0.11);
  eng.position.y = -0.35;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 6.4 Magellan (3.7 m Voyager-spare white SAR dish, 10-sided bus, twin square solar wings, Star 48B)
function buildMagellanModel() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.22, 0.22, 0.26, 10), MAT.whiteThermal);
  bus.position.y = -0.02;
  root.add(bus);

  const equip = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.16, 0.24), MAT.goldFoil);
  equip.position.y = 0.18;
  root.add(equip);

  // Signature 3.7 m white SAR HGA dish on top
  const sarDish = createParabolicDish(0.42, 0.13, MAT.whiteThermal, { rimMat: MAT.silverMetal, feedScale: 1.1 });
  sarDish.position.y = 0.28;
  root.add(sarDish);

  // Medium-gain altimeter horn on side
  const altHorn = new THREE.Mesh(new THREE.BoxGeometry(0.08, 0.18, 0.08), MAT.silverMetal);
  altHorn.position.set(0.22, 0.22, 0.05);
  root.add(altHorn);

  const wingL = createSolarWing(-1, 1, 0.44, 0.38, { yokeLen: 0.16 });
  wingL.position.set(-0.20, 0.16, 0);
  const wingR = createSolarWing(1, 1, 0.44, 0.38, { yokeLen: 0.16 });
  wingR.position.set(0.20, 0.16, 0);
  root.add(wingL, wingR);

  // Star 48B spherical solid motor / aft propulsion adapter
  const star48 = new THREE.Mesh(new THREE.SphereGeometry(0.16, 18, 14), MAT.titanium);
  star48.position.y = -0.26;
  root.add(star48);

  const { group: eng, plume } = createEngineNozzle(0.045, 0.095, 0.16);
  eng.position.y = -0.38;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 6.5 ESA Venus Express (Gold-MLI Mars-Express cubic bus, 1.3 m white HGA, reflective short solar wings)
function buildVenusExpressModel() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.34, 0.30), MAT.goldFoil);
  root.add(bus);

  const dish = createParabolicDish(0.24, 0.075, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  dish.position.set(0, 0.02, 0.18);
  dish.rotation.x = Math.PI / 2;
  root.add(dish);

  // High-flux Venus solar arrays with silver optical solar reflector strips
  const wingL = createSolarWing(-1, 2, 0.30, 0.24, { yokeLen: 0.12, frameMat: MAT.silverTile });
  wingL.position.set(-0.16, 0.02, 0);
  const wingR = createSolarWing(1, 2, 0.30, 0.24, { yokeLen: 0.12, frameMat: MAT.silverTile });
  wingR.position.set(0.16, 0.02, 0);
  root.add(wingL, wingR);

  const { group: eng, plume } = createEngineNozzle(0.032, 0.068, 0.12);
  eng.position.y = -0.18;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 6.6 JAXA Akatsuki / PLANET-C (Gold boxy bus, flat 1.6 m radial-line waveguide HGA, twin paddle wings)
function buildAkatsukiModel() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.32, 0.30, 0.30), MAT.goldFoil);
  root.add(bus);

  // White thermal radiator baffles on sides
  const rad1 = new THREE.Mesh(new THREE.BoxGeometry(0.03, 0.24, 0.24), MAT.whiteThermal);
  rad1.position.set(0.17, 0.0, 0);
  const rad2 = rad1.clone();
  rad2.position.x = -0.17;
  root.add(rad1, rad2);

  // Iconic 1.6 m flat radial-line slotted waveguide plate HGA (distinctive Akatsuki feature!)
  const flatHga = new THREE.Mesh(new THREE.CylinderGeometry(0.26, 0.26, 0.025, 24), MAT.whiteThermal);
  flatHga.rotation.x = Math.PI / 2;
  flatHga.position.set(0, 0.04, 0.20);
  root.add(flatHga);

  const hgaRim = new THREE.Mesh(new THREE.TorusGeometry(0.26, 0.010, 8, 24), MAT.silverMetal);
  hgaRim.position.set(0, 0.04, 0.20);
  root.add(hgaRim);

  // Twin short paddle solar arrays
  const wingL = createSolarWing(-1, 2, 0.28, 0.22, { yokeLen: 0.14 });
  wingL.position.set(-0.18, 0.0, 0);
  const wingR = createSolarWing(1, 2, 0.28, 0.22, { yokeLen: 0.14 });
  wingR.position.set(0.18, 0.0, 0);
  root.add(wingL, wingR);

  const { group: eng, plume } = createEngineNozzle(0.034, 0.070, 0.12);
  eng.position.y = -0.16;
  root.add(eng);

  return { model: root, plume, parts: {} };
}

// 6.7 NASA/JPL Mariner 2 (Hexagonal Ranger-derived bus, pyramidal superstructure, 5.05 m twin wings + Dacron vane, bottom HGA)
function buildMariner2Model() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 0.14, 6), MAT.goldFoil);
  root.add(bus);

  // Tall pyramidal tubular mast superstructure with radiometer & magnetometer
  const tower = new THREE.Mesh(new THREE.CylinderGeometry(0.05, 0.18, 0.62, 6, 1, true), MAT.silverMetal);
  tower.position.y = 0.38;
  root.add(tower);
  const topCap = new THREE.Mesh(new THREE.CylinderGeometry(0.07, 0.07, 0.06, 8), MAT.whiteThermal);
  topCap.position.y = 0.70;
  root.add(topCap);
  const radiometer = new THREE.Mesh(new THREE.CylinderGeometry(0.06, 0.06, 0.08, 12), MAT.silverMetal);
  radiometer.rotation.z = Math.PI / 2;
  radiometer.position.set(0.11, 0.36, 0);
  root.add(radiometer);

  // Two 5.05 m solar wings + Dacron solar-pressure balance vane on left tip
  const wingL = createSolarWing(-1, 3, 0.62, 0.17, { yokeLen: 0.10 });
  wingL.position.set(-0.22, -0.02, 0);
  const wingR = createSolarWing(1, 3, 0.62, 0.17, { yokeLen: 0.10 });
  wingR.position.set(0.22, -0.02, 0);
  root.add(wingL, wingR);

  const dacronVane = new THREE.Mesh(new THREE.BoxGeometry(0.16, 0.01, 0.15), MAT.whiteThermal);
  dacronVane.position.set(-1.00, -0.02, 0);
  root.add(dacronVane);

  // Bottom-mounted articulated 1.2 m parabolic dish HGA
  const hga = createParabolicDish(0.22, 0.055, MAT.whiteThermal);
  hga.rotation.x = Math.PI * 0.72;
  hga.position.set(0, -0.26, 0.12);
  root.add(hga);

  const { group: eng, plume } = createEngineNozzle(0.024, 0.048, 0.09);
  eng.position.y = -0.11;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.8 NASA/JPL Mariner 5 (Octagonal Mariner-4 bus, 4 cruciform solar wings + solar vanes, elliptical HGA dish)
function buildMariner5Model() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.26, 0.26, 0.18, 8), MAT.silverMetal);
  root.add(bus);
  const louverBand = new THREE.Mesh(new THREE.CylinderGeometry(0.265, 0.265, 0.08, 8), MAT.goldFoil);
  root.add(louverBand);

  // Four symmetric cruciform solar wings
  for (let k = 0; k < 4; k++) {
    const arm = new THREE.Group();
    arm.rotation.y = (k * Math.PI) / 2;
    const w = createSolarWing(1, 2, 0.44, 0.18, { yokeLen: 0.08 });
    w.position.set(0.24, 0.02, 0);
    arm.add(w);
    const vane = new THREE.Mesh(new THREE.BoxGeometry(0.10, 0.01, 0.16), MAT.whiteThermal);
    vane.position.set(0.80, 0.02, 0);
    arm.add(vane);
    root.add(arm);
  }

  // Elliptical HGA dish + low-gain waveguide mast on top
  const hga = createParabolicDish(0.24, 0.05, MAT.whiteThermal);
  hga.scale.set(1.2, 1.0, 0.75);
  hga.rotation.x = -0.35;
  hga.position.set(0, 0.24, 0.12);
  root.add(hga);

  const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.018, 0.018, 0.48, 8), MAT.silverMetal);
  mast.position.set(0, 0.32, 0);
  root.add(mast);

  const { group: eng, plume } = createEngineNozzle(0.024, 0.048, 0.09);
  eng.position.y = -0.14;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.9 NASA Pioneer Venus 1 Orbiter (2.5 m cylindrical solar drum, tall despun HGA dish, 4.7 m magnetometer boom, Star 24 SRM)
function buildPioneerVenus1Model() {
  const root = new THREE.Group();
  // Iconic 2.5 m flat spin-stabilized cylindrical solar drum
  const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.36, 0.36, 0.24, 24), MAT.solarBlue);
  root.add(drum);
  const topDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.35, 0.35, 0.02, 24), MAT.goldFoil);
  topDeck.position.y = 0.13;
  root.add(topDeck);
  const botDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.35, 0.35, 0.02, 24), MAT.silverMetal);
  botDeck.position.y = -0.13;
  root.add(botDeck);

  // Tall antenna mast with 1.09 m despun parabolic dish HGA
  const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.022, 0.026, 0.56, 12), MAT.silverMetal);
  mast.position.y = 0.40;
  root.add(mast);
  const hga = createParabolicDish(0.24, 0.06, MAT.whiteThermal);
  hga.rotation.x = Math.PI / 2 - 0.15;
  hga.position.set(0, 0.52, 0.06);
  root.add(hga);

  // Small surface radar mapper dish on forward shelf
  const radar = createParabolicDish(0.11, 0.03, MAT.silverMetal);
  radar.rotation.x = Math.PI / 2;
  radar.position.set(0.24, 0.18, 0.18);
  root.add(radar);

  // 4.7 m magnetometer boom extending radially
  const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.010, 0.012, 0.85, 8), MAT.silverMetal);
  boom.rotation.z = Math.PI / 2;
  boom.position.set(-0.76, 0.04, 0);
  root.add(boom);
  const magSensor = new THREE.Mesh(new THREE.SphereGeometry(0.032, 10, 10), MAT.goldFoil);
  magSensor.position.set(-1.18, 0.04, 0);
  root.add(magSensor);

  // Star 24 solid VOI motor nozzle at aft
  const { group: eng, plume } = createEngineNozzle(0.045, 0.095, 0.16);
  eng.position.y = -0.15;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.10 JAXA IKAROS (Iconic 14x14 m translucent golden-amber polyimide solar sail + central cylindrical drum bus)
function buildIkarosModel() {
  const root = new THREE.Group();
  // Central 1.6 m diameter cylindrical drum spacecraft
  const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.14, 0.10, 16), MAT.silverMetal);
  root.add(drum);
  const cap = new THREE.Mesh(new THREE.CylinderGeometry(0.12, 0.12, 0.02, 16), MAT.goldFoil);
  cap.position.y = 0.06;
  root.add(cap);

  // 14 m x 14 m square polyimide solar sail membrane (scaled prominently for 3D clarity)
  const sailMat = new THREE.MeshStandardMaterial({
    color: 0xf5c85b,
    emissive: 0x3a2404,
    metalness: 0.72,
    roughness: 0.24,
    transparent: true,
    opacity: 0.84,
    side: THREE.DoubleSide,
  });
  const sail = new THREE.Mesh(new THREE.PlaneGeometry(1.45, 1.45), sailMat);
  sail.rotation.x = -Math.PI / 2;
  sail.rotation.z = Math.PI / 4;
  root.add(sail);

  // Diagonal structural tethers & 4 corner tip masses (centrifugal deployment weights)
  const diagLen = 1.45 * Math.SQRT2;
  for (const ang of [0, Math.PI / 2]) {
    const rib = new THREE.Mesh(new THREE.BoxGeometry(diagLen, 0.010, 0.012), MAT.silverMetal);
    rib.rotation.y = ang;
    root.add(rib);
  }
  const halfDiag = diagLen * 0.5;
  const corners = [[halfDiag, 0], [-halfDiag, 0], [0, halfDiag], [0, -halfDiag]];
  for (const [cx, cz] of corners) {
    const tip = new THREE.Mesh(new THREE.SphereGeometry(0.032, 10, 10), MAT.whiteThermal);
    tip.position.set(cx, 0, cz);
    root.add(tip);
  }

  // Thin-film amorphous solar cells & LCD reflectivity control strips along sail perimeter
  const lcdMat = new THREE.MeshStandardMaterial({
    color: 0x2563eb,
    metalness: 0.55,
    roughness: 0.30,
    side: THREE.DoubleSide,
  });
  for (let k = 0; k < 4; k++) {
    const g = new THREE.Group();
    g.rotation.y = Math.PI / 4 + (k * Math.PI) / 2;
    const strip = new THREE.Mesh(new THREE.PlaneGeometry(0.85, 0.09), lcdMat);
    strip.rotation.x = -Math.PI / 2;
    strip.position.set(0, 0.008, 0.56);
    g.add(strip);
    root.add(g);
  }

  const { group: eng, plume } = createEngineNozzle(0.018, 0.036, 0.06);
  eng.position.y = -0.07;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.11 Soviet Venera 7 (3V compact bus + 1m titanium egg-shaped pressure lander + umbrella-ribbed HGA + domed-tip wings)
function buildEarlyVeneraModel({ busColor = 0x6b7c6e, capsuleColor = 0x4b5563, capsuleScale = 0.88, is3V = false } = {}) {
  const root = new THREE.Group();
  const busMat = new THREE.MeshStandardMaterial({ color: busColor, metalness: 0.56, roughness: 0.39 });
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.125, 0.145, 0.35, 20), busMat);
  root.add(bus);
  const collar = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.14, 0.045, 20), MAT.goldFoil);
  collar.position.y = 0.135;
  root.add(collar);
  // Nearly spherical 1 m descent capsule on top (1V/2V/3V lineage)
  const capMat = new THREE.MeshStandardMaterial({ color: capsuleColor, metalness: 0.62, roughness: 0.34 });
  const capsule = new THREE.Mesh(new THREE.SphereGeometry(0.16 * capsuleScale, 22, 16), capMat);
  capsule.scale.set(1.0, is3V ? 1.08 : 1.02, 1.0);
  capsule.position.y = 0.18 + 0.15 * capsuleScale;
  root.add(capsule);
  if (is3V) {
    // Venera 8 external photometer / gamma-ray boom tip
    const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.008, 0.12, 8), MAT.goldFoil);
    mast.position.set(0.0, 0.48, 0.0);
    root.add(mast);
  }
  // Signature 2.3 m umbrella-ribbed parabolic HGA dish
  const dish = createParabolicDish(0.26, 0.082, MAT.silverMetal, { ribs: 8, rimMat: MAT.whiteThermal, feedScale: 0.88 });
  dish.position.set(0.23, 0.02, 0);
  dish.rotation.z = -Math.PI / 2;
  root.add(dish);
  // Twin rectangular solar panels (>4 m span) with hemispherical thermal end domes
  const wingL = createSolarWing(-1, 2, 0.34, 0.15, { yokeLen: 0.075 });
  wingL.position.set(0, -0.02, -0.135);
  wingL.rotation.y = Math.PI / 2;
  const wingR = createSolarWing(1, 2, 0.34, 0.15, { yokeLen: 0.075 });
  wingR.position.set(0, -0.02, 0.135);
  wingR.rotation.y = Math.PI / 2;
  root.add(wingL, wingR);
  for (const s of [-1, 1]) {
    const dome = new THREE.Mesh(new THREE.SphereGeometry(0.052, 14, 10), MAT.whiteThermal);
    dome.position.set(0, -0.02, s * 0.56);
    root.add(dome);
  }
  const { group: eng, plume } = createEngineNozzle(0.024, 0.046, 0.088);
  eng.position.y = -0.20;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildVenera7Model() {
  const root = new THREE.Group();
  const oliveBusMat = new THREE.MeshStandardMaterial({ color: 0x6b7c6e, metalness: 0.58, roughness: 0.38 });
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.13, 0.15, 0.36, 20), oliveBusMat);
  root.add(bus);
  const collar = new THREE.Mesh(new THREE.CylinderGeometry(0.145, 0.145, 0.05, 20), MAT.goldFoil);
  collar.position.y = 0.14;
  root.add(collar);
  // Iconic 1 m dark titanium egg-shaped pressure-hull lander on top
  const lander = new THREE.Mesh(new THREE.SphereGeometry(0.16, 22, 16), MAT.titanium);
  lander.scale.set(1.0, 1.12, 1.0);
  lander.position.y = 0.33;
  root.add(lander);
  // Side-mounted folding umbrella-ribbed parabolic HGA dish (signature 3V feature)
  const dish = createParabolicDish(0.27, 0.085, MAT.silverMetal, { ribs: 8, rimMat: MAT.whiteThermal, feedScale: 0.9 });
  dish.position.set(0.24, 0.02, 0);
  dish.rotation.z = -Math.PI / 2;
  root.add(dish);
  // Twin short solar wings with hemispherical thermal-radiator end domes
  const wingL = createSolarWing(-1, 2, 0.34, 0.16, { yokeLen: 0.08 });
  wingL.position.set(0, -0.02, -0.14);
  wingL.rotation.y = Math.PI / 2;
  const wingR = createSolarWing(1, 2, 0.34, 0.16, { yokeLen: 0.08 });
  wingR.position.set(0, -0.02, 0.14);
  wingR.rotation.y = Math.PI / 2;
  root.add(wingL, wingR);
  for (const s of [-1, 1]) {
    const dome = new THREE.Mesh(new THREE.SphereGeometry(0.055, 14, 10), MAT.whiteThermal);
    dome.position.set(0, -0.02, s * 0.58);
    root.add(dome);
  }
  const { group: eng, plume } = createEngineNozzle(0.024, 0.048, 0.09);
  eng.position.y = -0.20;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.12 Soviet Venera 9 (4V-1 heavy orbiter + olive-green pressurized torus + 2.4m white spherical lander + side HGA)
function buildVenera9Model() {
  const root = new THREE.Group();
  const oliveTorusMat = new THREE.MeshStandardMaterial({ color: 0x4d6b53, metalness: 0.52, roughness: 0.42 });
  const cyl = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.18, 0.40, 24), MAT.whiteThermal);
  root.add(cyl);
  // Iconic 4V-1 lower pressurized toroidal instrument bay
  const torus = new THREE.Mesh(new THREE.TorusGeometry(0.23, 0.072, 14, 28), oliveTorusMat);
  torus.rotation.x = Math.PI / 2;
  torus.position.y = -0.16;
  root.add(torus);
  // Dark metallic separation adapter + upper 2.4 m white spherical descent aeroshell
  const adapter = new THREE.Mesh(new THREE.CylinderGeometry(0.15, 0.17, 0.08, 20), MAT.titanium);
  adapter.position.y = 0.23;
  root.add(adapter);
  const sphere = new THREE.Mesh(new THREE.SphereGeometry(0.24, 24, 18), MAT.whiteThermal);
  sphere.position.y = 0.46;
  root.add(sphere);
  const seam = new THREE.Mesh(new THREE.TorusGeometry(0.242, 0.010, 8, 24), MAT.goldFoil);
  seam.rotation.x = Math.PI / 2;
  seam.position.y = 0.46;
  root.add(seam);
  // Side 1.6 m parabolic HGA dish
  const dish = createParabolicDish(0.22, 0.065, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  dish.position.set(0.26, 0.04, 0);
  dish.rotation.z = -Math.PI / 2;
  root.add(dish);
  const wingL = createSolarWing(-1, 2, 0.44, 0.20, { yokeLen: 0.10 });
  wingL.position.set(0, -0.02, -0.18);
  wingL.rotation.y = Math.PI / 2;
  const wingR = createSolarWing(1, 2, 0.44, 0.20, { yokeLen: 0.10 });
  wingR.position.set(0, -0.02, 0.18);
  wingR.rotation.y = Math.PI / 2;
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.24;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.13 Soviet Venera 15 (4V-2 elongated bus + iconic 6m x 1.4m Polyus-V curved SAR mesh antenna + 1m altimeter dish, NO lander)
function buildVenera15Model() {
  const root = new THREE.Group();
  const cyl = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.18, 0.50, 24), MAT.silverMetal);
  root.add(cyl);
  const torus = new THREE.Mesh(new THREE.TorusGeometry(0.23, 0.068, 14, 28), MAT.goldFoil);
  torus.rotation.x = Math.PI / 2;
  torus.position.y = -0.20;
  root.add(torus);
  // Iconic top-mounted Polyus-V 6m x 1.4m curved cylindrical-parabolic SAR radar antenna
  const sarGroup = new THREE.Group();
  sarGroup.position.set(0, 0.40, 0);
  sarGroup.rotation.x = 0.24;
  const sarMeshMat = new THREE.MeshStandardMaterial({
    color: 0xeab308, metalness: 0.72, roughness: 0.34, side: THREE.DoubleSide,
  });
  const sarCurve = new THREE.Mesh(
    new THREE.CylinderGeometry(0.32, 0.32, 0.96, 20, 1, true, -0.52, 1.04),
    sarMeshMat
  );
  sarCurve.rotation.z = Math.PI / 2;
  sarCurve.position.y = -0.20;
  sarGroup.add(sarCurve);
  // Structural backing ribs & feed waveguide bar
  for (const xOff of [-0.36, 0, 0.36]) {
    const strut = new THREE.Mesh(new THREE.BoxGeometry(0.025, 0.14, 0.025), MAT.titanium);
    strut.position.set(xOff, -0.06, 0);
    sarGroup.add(strut);
  }
  const feedBar = new THREE.Mesh(new THREE.BoxGeometry(0.86, 0.024, 0.024), MAT.whiteThermal);
  feedBar.position.set(0, 0.16, 0);
  sarGroup.add(feedBar);
  root.add(sarGroup);
  // Secondary 1 m radio-altimeter dish on forward deck
  const altDish = createParabolicDish(0.12, 0.035, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  altDish.position.set(0.14, 0.26, 0.16);
  altDish.rotation.x = 0.4;
  root.add(altDish);
  // Side 2.6 m communications HGA dish
  const hga = createParabolicDish(0.24, 0.072, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  hga.position.set(0.26, 0.04, 0);
  hga.rotation.z = -Math.PI / 2;
  root.add(hga);
  const wingL = createSolarWing(-1, 2, 0.42, 0.19, { yokeLen: 0.10 });
  wingL.position.set(0, 0.0, -0.18);
  wingL.rotation.y = Math.PI / 2;
  const wingR = createSolarWing(1, 2, 0.42, 0.19, { yokeLen: 0.10 });
  wingR.position.set(0, 0.0, 0.18);
  wingR.rotation.y = Math.PI / 2;
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.28;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.14 Soviet Vega 1 (5VK Venus+Halley flagship: dark Whipple comet dust shields, wide 10m 3-panel wings, ASP-G optical platform, Venus sphere)
function buildVega1Model() {
  const root = new THREE.Group();
  const dustMat = new THREE.MeshStandardMaterial({ color: 0x334155, metalness: 0.72, roughness: 0.36 });
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.17, 0.44, 24), MAT.silverMetal);
  root.add(bus);
  const torus = new THREE.Mesh(new THREE.TorusGeometry(0.22, 0.065, 14, 28), MAT.goldFoil);
  torus.rotation.x = Math.PI / 2;
  torus.position.y = -0.16;
  root.add(torus);
  // Signature dual-layer Whipple Halley comet dust bumper shields wrapping front & sides
  const frontShield = new THREE.Mesh(new THREE.BoxGeometry(0.46, 0.42, 0.025), dustMat);
  frontShield.position.set(0, 0.02, 0.24);
  root.add(frontShield);
  for (const s of [-1, 1]) {
    const sideShield = new THREE.Mesh(new THREE.BoxGeometry(0.022, 0.38, 0.34), dustMat);
    sideShield.position.set(s * 0.24, 0.02, 0.08);
    sideShield.rotation.y = s * 0.18;
    root.add(sideShield);
  }
  // Top spherical Venus lander + balloon capsule (pre-release stack)
  const venusPod = new THREE.Mesh(new THREE.SphereGeometry(0.21, 22, 16), MAT.whiteThermal);
  venusPod.position.y = 0.42;
  root.add(venusPod);
  // Articulated ASP-G optical Halley tracking scan platform on side boom
  const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.016, 0.016, 0.38, 10), MAT.silverMetal);
  boom.position.set(0.28, -0.10, 0.12);
  boom.rotation.z = -Math.PI / 3;
  root.add(boom);
  const camHead = new THREE.Mesh(new THREE.BoxGeometry(0.12, 0.10, 0.13), MAT.goldFoil);
  camHead.position.set(0.44, -0.20, 0.14);
  root.add(camHead);
  const lens = new THREE.Mesh(new THREE.CylinderGeometry(0.028, 0.028, 0.06, 12), MAT.titanium);
  lens.rotation.x = Math.PI / 2;
  lens.position.set(0.44, -0.20, 0.22);
  root.add(lens);
  // Iconic 10 m span wide 3-panel twin solar arrays
  const wingL = createSolarWing(-1, 3, 0.66, 0.22, { yokeLen: 0.10 });
  wingL.position.set(-0.22, 0.04, -0.04);
  const wingR = createSolarWing(1, 3, 0.66, 0.22, { yokeLen: 0.10 });
  wingR.position.set(0.22, 0.04, -0.04);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.26;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.15 NASA Pioneer Venus 2 Multiprobe (Matches Pioneer Venus 1 scale: 2.5m solar drum + 1 white Large Probe + 3 gold Small Probes)
function buildPioneerVenus2Model() {
  const root = new THREE.Group();
  // Spin-stabilized 2.5 m cylindrical solar drum (same scale as Pioneer Venus 1)
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.34, 0.34, 0.20, 28), MAT.solarBlue);
  root.add(bus);
  const topDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.33, 0.33, 0.025, 28), MAT.goldFoil);
  topDeck.position.y = 0.11;
  root.add(topDeck);
  const botDeck = new THREE.Mesh(new THREE.CylinderGeometry(0.32, 0.28, 0.06, 28), MAT.silverMetal);
  botDeck.position.y = -0.13;
  root.add(botDeck);
  // Central 1.5 m conical Large Probe (white aeroshell + dark carbon-phenolic heatshield ring)
  const largeProbe = new THREE.Mesh(new THREE.ConeGeometry(0.19, 0.18, 24), MAT.whiteThermal);
  largeProbe.position.set(0, 0.22, 0);
  root.add(largeProbe);
  const largeBase = new THREE.Mesh(new THREE.CylinderGeometry(0.195, 0.18, 0.025, 24), MAT.titanium);
  largeBase.position.set(0, 0.135, 0);
  root.add(largeBase);
  // Three Small Probes mounted symmetrically at 120° around top deck
  for (let i = 0; i < 3; i++) {
    const a = (i * 2 * Math.PI) / 3 + Math.PI / 6;
    const sp = new THREE.Mesh(new THREE.ConeGeometry(0.088, 0.10, 18), MAT.goldFoil);
    sp.position.set(0.23 * Math.cos(a), 0.17, 0.23 * Math.sin(a));
    root.add(sp);
  }
  const { group: eng, plume } = createEngineNozzle(0.022, 0.044, 0.08);
  eng.position.y = -0.17;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.16 UNISEC SHIN'EN / UNITEC-1 (20 kg compact 35cm university deep-space micro-cube, passive ballistic)
function buildShinEnModel() {
  const root = new THREE.Group();
  const body = new THREE.Mesh(new THREE.BoxGeometry(0.24, 0.22, 0.22), MAT.titanium);
  root.add(body);
  // Solar cell patches on 4 side faces + gold thermal top plate
  for (const s of [-1, 1]) {
    const px = new THREE.Mesh(new THREE.BoxGeometry(0.015, 0.17, 0.17), MAT.solarBlue);
    px.position.x = s * 0.125;
    const pz = new THREE.Mesh(new THREE.BoxGeometry(0.17, 0.17, 0.015), MAT.solarBlue);
    pz.position.z = s * 0.115;
    root.add(px, pz);
  }
  const goldCap = new THREE.Mesh(new THREE.BoxGeometry(0.20, 0.02, 0.20), MAT.goldFoil);
  goldCap.position.y = 0.12;
  root.add(goldCap);
  // Four delicate canted whip telemetry antennas
  for (let i = 0; i < 4; i++) {
    const a = (i * Math.PI) / 2 + Math.PI / 4;
    const whip = new THREE.Mesh(new THREE.CylinderGeometry(0.004, 0.005, 0.30, 6), MAT.silverMetal);
    whip.position.set(0.14 * Math.cos(a), 0.20, 0.14 * Math.sin(a));
    whip.rotation.z = -Math.cos(a) * 0.45;
    whip.rotation.x = Math.sin(a) * 0.45;
    root.add(whip);
  }
  return { model: root, plume: null, parts: {} };
}

// 6.17 Soviet Venera 13 (4V-1M gold-MLI flyby relay bus + striped 2.4m descent sphere + braking ring + magnetometer boom)
function buildVenera13Model() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.17, 0.38, 24), MAT.goldFoil);
  root.add(bus);
  // Metallic silver lower instrument torus (visually distinct from Venera 9's olive torus)
  const torus = new THREE.Mesh(new THREE.TorusGeometry(0.22, 0.064, 14, 28), MAT.silverMetal);
  torus.rotation.x = Math.PI / 2;
  torus.position.y = -0.15;
  root.add(torus);
  // Top 2.4 m white thermal-shield spherical descent module + aerodynamic ring
  const sphere = new THREE.Mesh(new THREE.SphereGeometry(0.23, 24, 18), MAT.whiteThermal);
  sphere.position.y = 0.42;
  root.add(sphere);
  const aeroRing = new THREE.Mesh(new THREE.TorusGeometry(0.245, 0.018, 10, 24), MAT.titanium);
  aeroRing.rotation.x = Math.PI / 2;
  aeroRing.position.y = 0.36;
  root.add(aeroRing);
  // Large tilted white parabolic HGA dish on front
  const dish = createParabolicDish(0.25, 0.072, MAT.whiteThermal, { rimMat: MAT.goldFoil });
  dish.position.set(0, 0.04, 0.25);
  dish.rotation.x = Math.PI / 2 - 0.15;
  root.add(dish);
  // Extended solar-wind / magnetometer boom on opposite side
  const magBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.010, 0.56, 8), MAT.silverMetal);
  magBoom.rotation.x = Math.PI / 2;
  magBoom.position.set(0, -0.04, -0.44);
  root.add(magBoom);
  const magTip = new THREE.Mesh(new THREE.SphereGeometry(0.026, 10, 10), MAT.goldFoil);
  magTip.position.set(0, -0.04, -0.72);
  root.add(magTip);
  // Twin angled solar wings
  const wingL = createSolarWing(-1, 2, 0.46, 0.20, { yokeLen: 0.10 });
  wingL.position.set(-0.18, -0.02, 0);
  const wingR = createSolarWing(1, 2, 0.46, 0.20, { yokeLen: 0.10 });
  wingR.position.set(0.18, -0.02, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.22;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

// 6.18 Soviet Vega 2 (5VK Halley-cruise post-Venus configuration: open gold lander adapter ring + silver Whipple shield + dual plasma-wave booms)
function buildVega2Model() {
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.17, 0.44, 24), MAT.whiteThermal);
  root.add(bus);
  const torus = new THREE.Mesh(new THREE.TorusGeometry(0.22, 0.065, 14, 28), MAT.goldFoil);
  torus.rotation.x = Math.PI / 2;
  torus.position.y = -0.16;
  root.add(torus);
  // Open gold-rimmed lander adapter ring (post-Venus deployment) + top HGA dish
  const adapterRing = new THREE.Mesh(new THREE.TorusGeometry(0.16, 0.022, 10, 24), MAT.goldFoil);
  adapterRing.rotation.x = Math.PI / 2;
  adapterRing.position.y = 0.24;
  root.add(adapterRing);
  const dish = createParabolicDish(0.22, 0.065, MAT.whiteThermal, { rimMat: MAT.silverMetal });
  dish.position.set(0, 0.27, 0.06);
  dish.rotation.x = 0.25;
  root.add(dish);
  // Angled silver-titanium Whipple comet dust shield
  const shield = new THREE.Mesh(new THREE.BoxGeometry(0.48, 0.42, 0.024), MAT.silverTile);
  shield.position.set(0, 0.02, 0.24);
  root.add(shield);
  // Articulated ASP-G optical tracking platform rotated forward
  const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.016, 0.016, 0.40, 10), MAT.silverMetal);
  boom.position.set(-0.28, -0.08, 0.14);
  boom.rotation.z = Math.PI / 3;
  root.add(boom);
  const camHead = new THREE.Mesh(new THREE.BoxGeometry(0.13, 0.10, 0.14), MAT.goldFoil);
  camHead.position.set(-0.45, -0.18, 0.16);
  root.add(camHead);
  // Wide 10 m 3-panel twin solar arrays + wingtip APV-N plasma-wave antenna booms
  const wingL = createSolarWing(-1, 3, 0.66, 0.22, { yokeLen: 0.10, frameMat: MAT.silverTile });
  wingL.position.set(-0.22, 0.04, -0.04);
  const wingR = createSolarWing(1, 3, 0.66, 0.22, { yokeLen: 0.10, frameMat: MAT.silverTile });
  wingR.position.set(0.22, 0.04, -0.04);
  root.add(wingL, wingR);
  for (const s of [-1, 1]) {
    const plasmaBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.006, 0.006, 0.42, 6), MAT.goldFoil);
    plasmaBoom.position.set(s * 0.96, 0.24, -0.04);
    plasmaBoom.rotation.z = -s * 0.25;
    root.add(plasmaBoom);
  }
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.26;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildVenera10Model() {
  // Soviet 4V-1 No. 661 Venus orbiter + 2.4 m spherical descent capsule (distinct thermal hood & helix relay)
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.19, 0.21, 0.36, 16), MAT.darkMetal);
  root.add(bus);
  const radBand = new THREE.Mesh(new THREE.CylinderGeometry(0.22, 0.22, 0.07, 16), MAT.whitePaint);
  radBand.position.y = -0.05;
  root.add(radBand);
  const tankRing = new THREE.Mesh(new THREE.TorusGeometry(0.20, 0.045, 10, 20), MAT.silverMetal);
  tankRing.rotation.x = Math.PI / 2;
  tankRing.position.y = -0.15;
  root.add(tankRing);
  // Top descent sphere with golden polar thermal cap
  const capsule = new THREE.Mesh(new THREE.SphereGeometry(0.19, 20, 14), MAT.whitePaint);
  capsule.position.y = 0.33;
  root.add(capsule);
  const cap = new THREE.Mesh(new THREE.SphereGeometry(0.194, 16, 8, 0, Math.PI * 2, 0, Math.PI * 0.35), MAT.goldFoil);
  cap.position.y = 0.33;
  root.add(cap);
  // Angled HGA dish + opposite helical UHF relay mast
  const dish = createParabolicDish(0.19, 0.06, MAT.whitePaint);
  dish.position.set(0.0, 0.04, 0.26);
  dish.rotation.x = Math.PI / 2.2;
  root.add(dish);
  const helix = new THREE.Mesh(new THREE.CylinderGeometry(0.025, 0.025, 0.28, 10), MAT.goldFoil);
  helix.position.set(0.0, 0.12, -0.24);
  helix.rotation.x = -0.4;
  root.add(helix);
  const wingL = createSolarWing(-1, 2, 0.48, 0.19, { yokeLen: 0.08, frameMat: MAT.silverTile });
  wingL.position.set(-0.20, 0.0, 0);
  const wingR = createSolarWing(1, 2, 0.48, 0.19, { yokeLen: 0.08, frameMat: MAT.silverTile });
  wingR.position.set(0.20, 0.0, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.24;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildVenera11Model() {
  // Soviet 4V-1 No. 360 flyby relay bus + lander + Signe-2MZ1 French/Soviet GRB drum
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.20, 0.34, 12), MAT.silverMetal);
  root.add(bus);
  const belt = new THREE.Mesh(new THREE.TorusGeometry(0.195, 0.042, 10, 18), MAT.goldFoil);
  belt.rotation.x = Math.PI / 2;
  belt.position.y = -0.14;
  root.add(belt);
  // Descent sphere with equatorial aero-drag collar
  const capsule = new THREE.Mesh(new THREE.SphereGeometry(0.185, 20, 14), MAT.whitePaint);
  capsule.position.y = 0.32;
  root.add(capsule);
  const collar = new THREE.Mesh(new THREE.TorusGeometry(0.185, 0.022, 8, 20), MAT.amberAccent);
  collar.rotation.x = Math.PI / 2;
  collar.position.y = 0.28;
  root.add(collar);
  // Side Signe-2MZ1 gamma-ray burst detector drum on boom
  const grbBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.012, 0.24, 8), MAT.silverMetal);
  grbBoom.position.set(-0.14, -0.04, 0.18);
  grbBoom.rotation.x = Math.PI / 2.4;
  root.add(grbBoom);
  const grbDrum = new THREE.Mesh(new THREE.CylinderGeometry(0.055, 0.055, 0.09, 12), MAT.goldFoil);
  grbDrum.position.set(-0.18, -0.04, 0.30);
  grbDrum.rotation.x = Math.PI / 2;
  root.add(grbDrum);
  const dish = createParabolicDish(0.18, 0.055, MAT.whitePaint);
  dish.position.set(0.12, 0.04, 0.24);
  dish.rotation.x = Math.PI / 2.3;
  root.add(dish);
  const wingL = createSolarWing(-1, 2, 0.46, 0.18, { yokeLen: 0.08, frameMat: MAT.darkMetal });
  wingL.position.set(-0.19, 0.0, 0);
  const wingR = createSolarWing(1, 2, 0.46, 0.18, { yokeLen: 0.08, frameMat: MAT.darkMetal });
  wingR.position.set(0.19, 0.0, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.23;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildVenera12Model() {
  // Soviet 4V-1 No. 361 flyby relay bus (gold MLI wrap + twin plasma/GRB booms)
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.20, 0.34, 16), MAT.goldFoil);
  root.add(bus);
  const skirt = new THREE.Mesh(new THREE.CylinderGeometry(0.21, 0.18, 0.09, 16), MAT.darkMetal);
  skirt.position.y = -0.15;
  root.add(skirt);
  const capsule = new THREE.Mesh(new THREE.SphereGeometry(0.185, 20, 14), MAT.silverTile);
  capsule.position.y = 0.32;
  root.add(capsule);
  const heatBand = new THREE.Mesh(new THREE.TorusGeometry(0.186, 0.018, 8, 20), MAT.darkMetal);
  heatBand.rotation.x = Math.PI / 2;
  heatBand.position.y = 0.30;
  root.add(heatBand);
  const dish = createParabolicDish(0.19, 0.058, MAT.silverMetal);
  dish.position.set(0.0, 0.04, 0.25);
  dish.rotation.x = Math.PI / 2.2;
  root.add(dish);
  const wingL = createSolarWing(-1, 2, 0.48, 0.18, { yokeLen: 0.08, frameMat: MAT.silverTile });
  wingL.position.set(-0.19, 0.02, 0);
  const wingR = createSolarWing(1, 2, 0.48, 0.18, { yokeLen: 0.08, frameMat: MAT.silverTile });
  wingR.position.set(0.19, 0.02, 0);
  root.add(wingL, wingR);
  // Wingtip plasma-wave sensors
  for (const s of [-1, 1]) {
    const tip = new THREE.Mesh(new THREE.CylinderGeometry(0.007, 0.007, 0.26, 6), MAT.amberAccent);
    tip.position.set(s * 0.74, 0.14, 0);
    tip.rotation.z = -s * 0.2;
    root.add(tip);
  }
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.24;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildVenera14Model() {
  // Soviet 4V-1M No. 761 flyby relay bus + basalt-drilling descent sphere
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.19, 0.21, 0.35, 16), MAT.blueAccent);
  root.add(bus);
  const mliBand = new THREE.Mesh(new THREE.CylinderGeometry(0.205, 0.205, 0.12, 16), MAT.goldFoil);
  mliBand.position.y = -0.02;
  root.add(mliBand);
  const torus = new THREE.Mesh(new THREE.TorusGeometry(0.20, 0.045, 10, 20), MAT.silverMetal);
  torus.rotation.x = Math.PI / 2;
  torus.position.y = -0.15;
  root.add(torus);
  const capsule = new THREE.Mesh(new THREE.SphereGeometry(0.19, 20, 14), MAT.whitePaint);
  capsule.position.y = 0.33;
  root.add(capsule);
  const brakeCollar = new THREE.Mesh(new THREE.CylinderGeometry(0.22, 0.22, 0.026, 16), MAT.goldFoil);
  brakeCollar.position.y = 0.26;
  root.add(brakeCollar);
  const dish = createParabolicDish(0.20, 0.06, MAT.whitePaint);
  dish.position.set(-0.08, 0.05, 0.26);
  dish.rotation.x = Math.PI / 2.2;
  root.add(dish);
  const uhf = new THREE.Mesh(new THREE.ConeGeometry(0.045, 0.14, 10), MAT.goldFoil);
  uhf.position.set(0.14, 0.10, 0.20);
  uhf.rotation.x = Math.PI / 2.5;
  root.add(uhf);
  const wingL = createSolarWing(-1, 2, 0.48, 0.19, { yokeLen: 0.08, frameMat: MAT.silverTile });
  wingL.position.set(-0.20, 0.0, 0);
  const wingR = createSolarWing(1, 2, 0.48, 0.19, { yokeLen: 0.08, frameMat: MAT.silverTile });
  wingR.position.set(0.20, 0.0, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.24;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildVenera16Model() {
  // Soviet 4V-2 No. 861 twin polar SAR orbiter (extended propellant cylinder + 6x1.4 m Polyus-V SAR dish)
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.17, 0.19, 0.56, 16), MAT.silverTile);
  root.add(bus);
  const tankCollar = new THREE.Mesh(new THREE.TorusGeometry(0.195, 0.048, 10, 20), MAT.goldFoil);
  tankCollar.rotation.x = Math.PI / 2;
  tankCollar.position.y = -0.20;
  root.add(tankCollar);
  // Signature 6.0 x 1.4 m rectangular Polyus-V SAR parabolic trough antenna on top
  const sarPlate = new THREE.Mesh(new THREE.BoxGeometry(0.56, 0.032, 0.17), MAT.silverMetal);
  sarPlate.position.set(0, 0.34, 0.04);
  sarPlate.rotation.x = 0.25;
  root.add(sarPlate);
  const sarFeed = new THREE.Mesh(new THREE.BoxGeometry(0.08, 0.08, 0.08), MAT.goldFoil);
  sarFeed.position.set(0, 0.42, 0.08);
  root.add(sarFeed);
  // Secondary Omega radar altimeter dish + side 2.6 m comms HGA dish
  const altDish = createParabolicDish(0.11, 0.035, MAT.goldFoil);
  altDish.position.set(0.18, 0.22, 0.18);
  altDish.rotation.x = Math.PI / 2.6;
  root.add(altDish);
  const hgaDish = createParabolicDish(0.21, 0.065, MAT.whitePaint);
  hgaDish.position.set(0, -0.02, 0.26);
  hgaDish.rotation.x = Math.PI / 2;
  root.add(hgaDish);
  // Large twin 3-panel polar SAR solar arrays
  const wingL = createSolarWing(-1, 3, 0.62, 0.20, { yokeLen: 0.08, frameMat: MAT.darkMetal });
  wingL.position.set(-0.19, 0.0, 0);
  const wingR = createSolarWing(1, 3, 0.62, 0.20, { yokeLen: 0.08, frameMat: MAT.darkMetal });
  wingR.position.set(0.19, 0.0, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.036, 0.072, 0.13);
  eng.position.y = -0.34;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildGenericDeepSpaceProbeModel() {
  // Generic outer-planet / deep-space probe: octagonal bus + large HGA dish + RTG/mag booms
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.18, 0.24, 8), MAT.goldFoil);
  root.add(bus);
  const dish = createParabolicDish(0.32, 0.085, MAT.whitePaint);
  dish.position.set(0, 0.20, 0);
  root.add(dish);
  const feed = new THREE.Mesh(new THREE.CylinderGeometry(0.015, 0.024, 0.16, 8), MAT.darkMetal);
  feed.position.set(0, 0.27, 0);
  root.add(feed);
  const rtgBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.014, 0.014, 0.52, 8), MAT.darkMetal);
  rtgBoom.rotation.z = Math.PI / 2.6;
  rtgBoom.position.set(-0.28, -0.08, 0);
  root.add(rtgBoom);
  const rtgCan = new THREE.Mesh(new THREE.CylinderGeometry(0.036, 0.036, 0.22, 10), MAT.darkMetal);
  rtgCan.rotation.z = Math.PI / 2.6;
  rtgCan.position.set(-0.44, -0.14, 0);
  root.add(rtgCan);
  const magBoom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.008, 0.72, 6), MAT.silverMetal);
  magBoom.rotation.z = -Math.PI / 2.2;
  magBoom.position.set(0.38, -0.04, 0);
  root.add(magBoom);
  const { group: eng, plume } = createEngineNozzle(0.03, 0.06, 0.11);
  eng.position.y = -0.18;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildGenericSpaceTelescopeModel() {
  // Generic L1/L2 observatory / space telescope: optical baffle barrel + multi-layer sunshield + solar wings
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.17, 0.19, 0.22, 8), MAT.goldFoil);
  bus.position.y = -0.10;
  root.add(bus);
  const shield = new THREE.Mesh(new THREE.BoxGeometry(0.56, 0.024, 0.44), MAT.silverTile);
  shield.position.y = 0.04;
  root.add(shield);
  const barrel = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.15, 0.34, 16), MAT.whitePaint);
  barrel.position.y = 0.24;
  root.add(barrel);
  const aperture = new THREE.Mesh(new THREE.CylinderGeometry(0.125, 0.125, 0.02, 16), MAT.darkMetal);
  aperture.position.y = 0.41;
  root.add(aperture);
  const wingL = createSolarWing(-1, 2, 0.42, 0.16, { yokeLen: 0.06, frameMat: MAT.darkMetal });
  wingL.position.set(-0.19, -0.10, 0);
  const wingR = createSolarWing(1, 2, 0.42, 0.16, { yokeLen: 0.06, frameMat: MAT.darkMetal });
  wingR.position.set(0.19, -0.10, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.024, 0.05, 0.09);
  eng.position.y = -0.25;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildGenericCubeSatModel() {
  // Generic 6U/12U deep-space CubeSat: compact gold-foil box + deployable solar paddles
  const root = new THREE.Group();
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.16, 0.24, 0.12), MAT.goldFoil);
  root.add(bus);
  const panelL = createSolarWing(-1, 2, 0.34, 0.11, { yokeLen: 0.03, frameMat: MAT.silverMetal });
  panelL.position.set(-0.08, 0.02, 0);
  const panelR = createSolarWing(1, 2, 0.34, 0.11, { yokeLen: 0.03, frameMat: MAT.silverMetal });
  panelR.position.set(0.08, 0.02, 0);
  root.add(panelL, panelR);
  const ant = new THREE.Mesh(new THREE.BoxGeometry(0.10, 0.015, 0.10), MAT.whitePaint);
  ant.position.y = 0.13;
  root.add(ant);
  const { group: eng, plume } = createEngineNozzle(0.014, 0.028, 0.05);
  eng.position.y = -0.15;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildGenericPlanetaryOrbiterModel(accentHex = 0x38bdf8) {
  // Generic planetary / lunar orbiter: hexagonal bus + top HGA dish + twin 3-panel solar arrays
  const root = new THREE.Group();
  const accentMat = new THREE.MeshStandardMaterial({
    color: accentHex,
    metalness: 0.45,
    roughness: 0.38,
  });
  const bus = new THREE.Mesh(new THREE.BoxGeometry(0.26, 0.30, 0.24), MAT.silverTile);
  root.add(bus);
  const collar = new THREE.Mesh(new THREE.BoxGeometry(0.28, 0.05, 0.26), accentMat);
  collar.position.y = 0.13;
  root.add(collar);
  const dish = createParabolicDish(0.21, 0.06, MAT.whitePaint);
  dish.position.set(0, 0.22, 0.12);
  dish.rotation.x = Math.PI / 3.2;
  root.add(dish);
  const wingL = createSolarWing(-1, 3, 0.56, 0.18, { yokeLen: 0.07, frameMat: MAT.darkMetal });
  wingL.position.set(-0.14, 0.0, 0);
  const wingR = createSolarWing(1, 3, 0.56, 0.18, { yokeLen: 0.07, frameMat: MAT.darkMetal });
  wingR.position.set(0.14, 0.0, 0);
  root.add(wingL, wingR);
  const { group: eng, plume } = createEngineNozzle(0.032, 0.064, 0.12);
  eng.position.y = -0.21;
  root.add(eng);
  return { model: root, plume, parts: {} };
}

function buildSovietYe8Model(variant = "sample_return") {
  // Soviet NPO Lavochkin Ye-8 platform (Luna 16/17/19/20/21/22/24):
  // KT descent/propulsion stage with 4 spherical tanks + KTDU-417 engine + variant payload
  const root = new THREE.Group();
  const baseMat = new THREE.MeshStandardMaterial({
    color: variant === "orbiter" ? 0x6b7c6e : 0x7d8a78,
    metalness: 0.48,
    roughness: 0.42,
  });

  // KT descent/propulsion stage core + 4 spherical propellant tanks
  const ktCore = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.22, 0.16, 12), baseMat);
  ktCore.position.y = -0.06;
  root.add(ktCore);
  for (let i = 0; i < 4; i++) {
    const a = (i * Math.PI) / 2 + Math.PI / 4;
    const tank = new THREE.Mesh(new THREE.SphereGeometry(0.095, 14, 12), MAT.silverMetal);
    tank.position.set(Math.cos(a) * 0.20, -0.05, Math.sin(a) * 0.20);
    root.add(tank);
  }

  // KTDU-417 main engine nozzle
  const { group: eng, plume } = createEngineNozzle(0.038, 0.075, 0.13);
  eng.position.y = -0.20;
  root.add(eng);

  if (variant !== "orbiter") {
    // 4 landing legs with circular footpads
    for (let i = 0; i < 4; i++) {
      const a = (i * Math.PI) / 2;
      const strut = new THREE.Mesh(new THREE.CylinderGeometry(0.012, 0.012, 0.26, 8), MAT.darkMetal);
      strut.position.set(Math.cos(a) * 0.25, -0.18, Math.sin(a) * 0.25);
      strut.rotation.z = -Math.cos(a) * 0.45;
      strut.rotation.x = Math.sin(a) * 0.45;
      root.add(strut);
      const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.045, 0.05, 0.018, 12), MAT.goldFoil);
      pad.position.set(Math.cos(a) * 0.32, -0.29, Math.sin(a) * 0.32);
      root.add(pad);
    }
  }

  if (variant === "sample_return") {
    // Ye-8-5 / Ye-8-5M ascent stage + spherical Earth-return capsule + drill boom
    const ascCore = new THREE.Mesh(new THREE.CylinderGeometry(0.12, 0.14, 0.20, 12), MAT.goldFoil);
    ascCore.position.y = 0.12;
    root.add(ascCore);
    const capsule = new THREE.Mesh(new THREE.SphereGeometry(0.085, 16, 14), MAT.whitePaint);
    capsule.position.y = 0.29;
    root.add(capsule);
    const drillArm = new THREE.Mesh(new THREE.CylinderGeometry(0.01, 0.01, 0.30, 8), MAT.silverMetal);
    drillArm.position.set(0.24, 0.04, 0.0);
    drillArm.rotation.z = -0.35;
    root.add(drillArm);
  } else if (variant === "lunokhod") {
    // Ye-8 Lunokhod 1 / 2 pressurized bathtub rover + open solar lid + 8 wheels
    const tub = new THREE.Mesh(new THREE.CylinderGeometry(0.19, 0.14, 0.14, 14), MAT.silverTile);
    tub.position.y = 0.14;
    root.add(tub);
    const lid = new THREE.Mesh(new THREE.CylinderGeometry(0.19, 0.19, 0.016, 14), MAT.solarBlue);
    lid.position.set(0.0, 0.27, -0.10);
    lid.rotation.x = -0.75;
    root.add(lid);
    for (const side of [-1, 1]) {
      for (let w = 0; w < 4; w++) {
        const wheel = new THREE.Mesh(new THREE.CylinderGeometry(0.036, 0.036, 0.02, 10), MAT.darkMetal);
        wheel.rotation.z = Math.PI / 2;
        wheel.position.set(side * 0.18, 0.05, -0.12 + w * 0.08);
        root.add(wheel);
      }
    }
  } else {
    // Ye-8LS heavy lunar orbiter (Luna 19 / Luna 22): wheelless Lunokhod instrument bay + dish
    const bay = new THREE.Mesh(new THREE.CylinderGeometry(0.19, 0.15, 0.18, 14), MAT.silverTile);
    bay.position.y = 0.12;
    root.add(bay);
    const dish = createParabolicDish(0.16, 0.05, MAT.whitePaint);
    dish.position.set(0.0, 0.25, 0.08);
    dish.rotation.x = Math.PI / 4;
    root.add(dish);
  }
  return { model: root, plume, parts: {} };
}

function buildEarlyUSLunarModel(family = "ranger") {
  const root = new THREE.Group();
  const plume = createEnginePlume(0.055, 0.28, 0xffaa44);
  plume.position.y = -0.26;
  root.add(plume);

  if (family === "pioneer4") {
    // Pioneer 4: gold-striped fiberglass cone + top whip probe
    const cone = new THREE.Mesh(new THREE.ConeGeometry(0.14, 0.34, 16), MAT.goldFoil);
    cone.position.y = 0.04;
    root.add(cone);
    const band = new THREE.Mesh(new THREE.CylinderGeometry(0.11, 0.135, 0.06, 16), MAT.whitePaint);
    band.position.y = -0.08;
    root.add(band);
    const tip = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.008, 0.24, 8), MAT.silverTile);
    tip.position.y = 0.30;
    root.add(tip);
  } else if (family === "ranger") {
    // Ranger Block II/III: hexagonal bus + upper TV tower + twin solar wings + bottom HGA dish
    const bus = new THREE.Mesh(new THREE.CylinderGeometry(0.18, 0.18, 0.14, 6), MAT.goldFoil);
    root.add(bus);
    const tower = new THREE.Mesh(new THREE.CylinderGeometry(0.07, 0.14, 0.28, 8), MAT.silverTile);
    tower.position.y = 0.20;
    root.add(tower);
    for (const side of [-1, 1]) {
      const wing = new THREE.Mesh(new THREE.BoxGeometry(0.42, 0.014, 0.16), MAT.solarBlue);
      wing.position.set(side * 0.38, -0.02, 0);
      root.add(wing);
    }
    const dish = createParabolicDish(0.14, 0.045, MAT.whitePaint);
    dish.position.set(0, -0.14, 0.12);
    dish.rotation.x = Math.PI * 0.72;
    root.add(dish);
  } else if (family === "surveyor") {
    // Surveyor tripod lander: triangular frame + 3 splayed legs + retro housing + top solar/HGA mast
    const frame = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.22, 0.14, 3), MAT.silverTile);
    frame.position.y = 0.02;
    root.add(frame);
    const retro = new THREE.Mesh(new THREE.SphereGeometry(0.11, 12, 10), MAT.darkMetal);
    retro.position.y = -0.08;
    root.add(retro);
    for (let i = 0; i < 3; i++) {
      const a = (i * 2 * Math.PI) / 3;
      const leg = new THREE.Mesh(new THREE.CylinderGeometry(0.016, 0.016, 0.30, 8), MAT.silverTile);
      leg.position.set(Math.cos(a) * 0.22, -0.12, Math.sin(a) * 0.22);
      leg.rotation.z = -Math.cos(a) * 0.55;
      leg.rotation.x = Math.sin(a) * 0.55;
      root.add(leg);
      const pad = new THREE.Mesh(new THREE.CylinderGeometry(0.05, 0.055, 0.02, 10), MAT.goldFoil);
      pad.position.set(Math.cos(a) * 0.31, -0.23, Math.sin(a) * 0.31);
      root.add(pad);
    }
    const mast = new THREE.Mesh(new THREE.CylinderGeometry(0.018, 0.018, 0.30, 8), MAT.silverTile);
    mast.position.y = 0.22;
    root.add(mast);
    const panel = new THREE.Mesh(new THREE.BoxGeometry(0.26, 0.014, 0.16), MAT.solarBlue);
    panel.position.set(0, 0.36, 0);
    panel.rotation.x = 0.3;
    root.add(panel);
    const hga = new THREE.Mesh(new THREE.BoxGeometry(0.16, 0.16, 0.018), MAT.whitePaint);
    hga.position.set(0.12, 0.26, 0.08);
    hga.rotation.y = -0.4;
    root.add(hga);
  } else if (family === "lunar_orbiter") {
    // Lunar Orbiter 1-5: gold foil camera drum + 4 cruciform solar paddles + side HGA dish
    const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.18, 0.24, 12), MAT.goldFoil);
    root.add(drum);
    const deck = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.14, 0.08, 12), MAT.silverTile);
    deck.position.y = 0.16;
    root.add(deck);
    for (let i = 0; i < 4; i++) {
      const a = (i * Math.PI) / 2;
      const paddle = new THREE.Mesh(new THREE.BoxGeometry(0.28, 0.012, 0.14), MAT.solarBlue);
      paddle.position.set(Math.cos(a) * 0.30, -0.08, Math.sin(a) * 0.30);
      paddle.rotation.y = -a;
      root.add(paddle);
    }
    const dish = createParabolicDish(0.13, 0.04, MAT.whitePaint);
    dish.position.set(0.24, 0.04, 0);
    dish.rotation.z = -Math.PI / 2;
    root.add(dish);
  } else if (family === "explorer_rae") {
    // Explorer 49 (RAE-B): spin drum + iconic long crossed V-antennas
    const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.14, 0.14, 0.22, 12), MAT.goldFoil);
    root.add(drum);
    for (const [sx, sy] of [[1, 1], [-1, 1], [1, -1], [-1, -1]]) {
      const ant = new THREE.Mesh(new THREE.CylinderGeometry(0.006, 0.006, 0.72, 6), MAT.silverTile);
      ant.position.set(sx * 0.26, sy * 0.24, 0);
      ant.rotation.z = -sx * sy * 0.82;
      root.add(ant);
    }
  } else {
    // Explorer 33 / 35 (AIMP-1/2): octagonal spin drum + 4 angled solar paddles + magnetometer boom
    const drum = new THREE.Mesh(new THREE.CylinderGeometry(0.16, 0.16, 0.14, 8), MAT.silverTile);
    root.add(drum);
    for (let i = 0; i < 4; i++) {
      const a = (i * Math.PI) / 2 + Math.PI / 4;
      const paddle = new THREE.Mesh(new THREE.BoxGeometry(0.24, 0.012, 0.10), MAT.solarBlue);
      paddle.position.set(Math.cos(a) * 0.28, 0.0, Math.sin(a) * 0.28);
      paddle.rotation.y = -a;
      paddle.rotation.x = 0.35;
      root.add(paddle);
    }
    const boom = new THREE.Mesh(new THREE.CylinderGeometry(0.008, 0.008, 0.36, 6), MAT.goldFoil);
    boom.position.y = 0.24;
    root.add(boom);
  }
  return { model: root, plume, parts: {} };
}

// ==================== PUBLIC FACTORY ====================
export function createSpacecraftAssembly(mission, branchId = "primary") {
  const id = mission?.mission_id || "";
  const isJMission = id === "APOLLO_15" || id === "APOLLO_16" || id === "APOLLO_17";

  // --- Companion / Separated Branches ---
  if (branchId === "lander_zhurong") {
    return buildTianwen1LanderModel();
  }
  if (branchId === "lm_ops") {
    return buildApolloLMModel(isJMission);
  }
  if (branchId === "pfs1" || branchId === "pfs2") {
    return buildApolloPFSModel();
  }
  if (branchId === "icube_q") {
    return buildICubeQModel();
  }
  if (branchId === "lander_ascender") {
    return buildCE6LanderAscenderModel();
  }
  if (branchId === "service_module_ext") {
    return buildCE5T1ServiceModuleModel();
  }
  if (branchId === "dro_b_resonant") {
    return buildDROBModel();
  }
  if (branchId === "GRAIL_Flow") {
    return buildGRAILModel(true);
  }
  if (branchId === "ARTEMIS_P2") {
    return buildArtemisThemisModel(true);
  }
  if (branchId === "HITEN_Hagoromo") {
    return buildHitenModel(true);
  }
  if (branchId === "KAGUYA_Okina") {
    return buildKaguyaModel("okina");
  }
  if (branchId === "KAGUYA_Ouna") {
    return buildKaguyaModel("ouna");
  }
  if (branchId === "CHANDRAYAAN_3_PM") {
    return buildChandrayaan3Model(true);
  }

  // --- Mission-Specific Primary Spacecraft ---
  if (id === "LUNA_16" || id === "LUNA_20" || id === "LUNA_24") {
    return buildSovietYe8Model("sample_return");
  }
  if (id === "LUNA_17" || id === "LUNA_21") {
    return buildSovietYe8Model("lunokhod");
  }
  if (id === "LUNA_19" || id === "LUNA_22") {
    return buildSovietYe8Model("orbiter");
  }
  if (id === "PIONEER_4") {
    return buildEarlyUSLunarModel("pioneer4");
  }
  if (id.startsWith("RANGER_")) {
    return buildEarlyUSLunarModel("ranger");
  }
  if (id.startsWith("SURVEYOR_")) {
    return buildEarlyUSLunarModel("surveyor");
  }
  if (id.startsWith("LUNAR_ORBITER_")) {
    return buildEarlyUSLunarModel("lunar_orbiter");
  }
  if (id === "EXPLORER_49") {
    return buildEarlyUSLunarModel("explorer_rae");
  }
  if (id === "EXPLORER_33" || id === "EXPLORER_35") {
    return buildEarlyUSLunarModel("explorer_imp");
  }
  if (id === "MARINER_10") {
    return buildMariner10Model();
  }
  if (id === "MESSENGER") {
    return buildMessengerModel();
  }
  if (id === "BEPICOLOMBO") {
    return buildBepiColomboModel();
  }
  if (id === "MAGELLAN") {
    return buildMagellanModel();
  }
  if (id === "VENUS_EXPRESS") {
    return buildVenusExpressModel();
  }
  if (id === "AKATSUKI") {
    return buildAkatsukiModel();
  }
  if (id === "MARINER_2") {
    return buildMariner2Model();
  }
  if (id === "MARINER_5") {
    return buildMariner5Model();
  }
  if (id === "PIONEER_VENUS_1") {
    return buildPioneerVenus1Model();
  }
  if (id === "IKAROS") {
    return buildIkarosModel();
  }
  if (id === "VENERA_1") {
    return buildEarlyVeneraModel({ busColor: 0x8e99a4, capsuleColor: 0x9aa4b0, capsuleScale: 0.72, is3V: false });
  }
  if (id === "ZOND_1") {
    return buildEarlyVeneraModel({ busColor: 0x7b8878, capsuleColor: 0xb09872, capsuleScale: 0.80, is3V: false });
  }
  if (id === "VENERA_2") {
    return buildEarlyVeneraModel({ busColor: 0x7f8e88, capsuleColor: 0x8f9aa4, capsuleScale: 0.74, is3V: false });
  }
  if (id === "VENERA_3") {
    return buildEarlyVeneraModel({ busColor: 0x6f7f70, capsuleColor: 0xc8a468, capsuleScale: 0.86, is3V: false });
  }
  if (id === "VENERA_4") {
    return buildEarlyVeneraModel({ busColor: 0x7a8068, capsuleColor: 0xc29c5a, capsuleScale: 0.86, is3V: false });
  }
  if (id === "VENERA_5") {
    return buildEarlyVeneraModel({ busColor: 0x627366, capsuleColor: 0x8b6c4a, capsuleScale: 0.90, is3V: false });
  }
  if (id === "VENERA_6") {
    return buildEarlyVeneraModel({ busColor: 0x5c6d75, capsuleColor: 0x7d6552, capsuleScale: 0.90, is3V: false });
  }
  if (id === "VENERA_8") {
    return buildEarlyVeneraModel({ busColor: 0x697a6b, capsuleColor: 0x9aa4b0, capsuleScale: 0.98, is3V: true });
  }
  if (id === "VENERA_7") {
    return buildVenera7Model();
  }
  if (id === "VENERA_9") {
    return buildVenera9Model();
  }
  if (id === "VENERA_15") {
    return buildVenera15Model();
  }
  if (id === "VEGA_1") {
    return buildVega1Model();
  }
  if (id === "PIONEER_VENUS_2") {
    return buildPioneerVenus2Model();
  }
  if (id === "SHIN_EN") {
    return buildShinEnModel();
  }
  if (id === "VENERA_13") {
    return buildVenera13Model();
  }
  if (id === "VEGA_2") {
    return buildVega2Model();
  }
  if (id === "VENERA_10") {
    return buildVenera10Model();
  }
  if (id === "VENERA_11") {
    return buildVenera11Model();
  }
  if (id === "VENERA_12") {
    return buildVenera12Model();
  }
  if (id === "VENERA_14") {
    return buildVenera14Model();
  }
  if (id === "VENERA_16") {
    return buildVenera16Model();
  }
  if (id === "TIANWEN_1") {
    return buildTianwen1OrbiterModel();
  }
  if (id === "01_CE1") {
    return buildCE1Model();
  }
  if (id === "02_CE2") {
    return buildCE2Model();
  }
  if (id === "03_CE3") {
    return buildCE34LanderModel(false);
  }
  if (id === "04_CE5T1") {
    return buildCE5T1PrimaryModel();
  }
  if (id === "05_Queqiao") {
    return buildQueqiao1Model();
  }
  if (id === "06_CE4") {
    return buildCE34LanderModel(true);
  }
  if (id === "07_CE5") {
    return buildCE56StackModel(false);
  }
  if (id === "08_DRO_AB") {
    return buildDROAModel();
  }
  if (id === "09_Queqiao2") {
    return buildQueqiao2Model();
  }
  if (id === "10_CE6") {
    return buildCE56StackModel(true);
  }
  if (id === "CLEMENTINE") {
    return buildClementineModel();
  }
  if (id === "LUNAR_PROSPECTOR") {
    return buildLunarProspectorModel();
  }
  if (id === "GRAIL") {
    return buildGRAILModel(false);
  }
  if (id === "LADEE") {
    return buildLADEEModel();
  }
  if (id === "ARTEMIS_P1") {
    return buildArtemisThemisModel(false);
  }
  if (id === "HITEN") {
    return buildHitenModel(false);
  }
  if (id === "KAGUYA") {
    return buildKaguyaModel("");
  }
  if (id === "CHANDRAYAAN_3") {
    return buildChandrayaan3Model(false);
  }
  if (id === "SLIM") {
    return buildSLIMModel();
  }
  if (id === "SMART_1") {
    return buildSMART1Model();
  }
  if (id === "CAPSTONE") {
    return buildCapstoneModel();
  }
  if (id === "ICE_ISEE3" || id === "SAKIGAKE" || id === "SUISEI") {
    return buildPioneerVenus1Model();
  }
  if (id === "CONTOUR") {
    return buildMessengerModel();
  }
  if (id === "PROCYON") {
    return buildShinEnModel();
  }
  if (id === "NEA_SCOUT") {
    return buildIkarosModel();
  }
  if (id === "ODIN") {
    return buildCapstoneModel();
  }
  if (id === "ARTEMIS_1") {
    return buildOrionModel(false);
  }
  if (id === "ARTEMIS_2" || id.startsWith("ARTEMIS")) {
    return buildOrionModel(true);
  }
  if (mission?.category === "apollo_lunar" || id.startsWith("APOLLO")) {
    return buildApolloCSMModel({
      includeLM: id !== "APOLLO_08",
      isJMission,
      isApollo13: id === "APOLLO_13",
    });
  }

  // --- Domain-Aware Generic 3D Fallbacks ---
  const cat = String(mission?.category || "").toLowerCase();
  const nameHint = `${id} ${mission?.name_en || ""} ${mission?.orbit_type_cn || ""}`.toLowerCase();
  if (
    id === "BIOSENTINEL" ||
    id === "CUSP" ||
    id === "LUNAR_FLASHLIGHT" ||
    id === "LUNAR_TRAILBLAZER" ||
    nameHint.includes("cubesat") ||
    nameHint.includes("立方星")
  ) {
    return buildGenericCubeSatModel();
  }
  if (
    cat === "outer" ||
    id.startsWith("VOYAGER") ||
    id.startsWith("PIONEER") ||
    id === "CASSINI" ||
    id === "GALILEO" ||
    id === "JUNO" ||
    id === "JUICE" ||
    id === "EUROPA_CLIPPER" ||
    id === "NEW_HORIZONS" ||
    id === "ULYSSES"
  ) {
    return buildGenericDeepSpaceProbeModel();
  }
  if (
    cat.includes("solar") ||
    cat.includes("observatory") ||
    id === "JWST" ||
    id === "EUCLID" ||
    id === "GAIA" ||
    id === "HERSCHEL" ||
    id === "PLANCK" ||
    id === "SPITZER" ||
    id === "KEPLER" ||
    id === "ROMAN" ||
    id === "SOHO" ||
    id.startsWith("STEREO") ||
    id === "PARKER_SOLAR_PROBE" ||
    id === "SOLAR_ORBITER" ||
    id === "ADITYA_L1" ||
    id === "DSCOVR" ||
    id === "ACE" ||
    id === "WIND" ||
    id === "WMAP" ||
    id === "TESS" ||
    id === "GENESIS" ||
    id === "LISA_PATHFINDER" ||
    id === "SPEKTR_RG" ||
    id === "IMAP" ||
    id === "SWFO_L1" ||
    id === "CARRUTHERS" ||
    id.startsWith("HELIOS")
  ) {
    return buildGenericSpaceTelescopeModel();
  }
  if (cat === "small_body") {
    return buildGenericDeepSpaceProbeModel();
  }
  if (cat === "mars") {
    return buildGenericPlanetaryOrbiterModel(0xd97706);
  }
  if (cat === "venus" || cat === "mercury") {
    return buildGenericPlanetaryOrbiterModel(0xeab308);
  }
  return buildGenericPlanetaryOrbiterModel(0x38bdf8);
}
