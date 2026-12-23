/**
 * Zero-dependency Node.js (v22+) CDP frame renderer for Chang'e-5 HPOP Promo Video.
 * - Serves webui/ locally over HTTP
 * - Launches Chrome headless with WebGL enabled at 1920x1080
 * - Drives window.__renderFrame(f, total) deterministically via CDP
 * - Pipes JPEG frames straight into ffmpeg + muxes synthesized soundtrack
 * - Extracts 7 keyframe JPGs for visual QA
 */

import http from "node:http";
import fs from "node:fs";
import path from "node:path";
import { spawn, spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const REPO_ROOT = path.resolve(__dirname, "..", "..");
const WEBUI_DIR = path.join(REPO_ROOT, "webui");
const OUT_DIR = path.join(REPO_ROOT, "hpop", "outputs", "videos");
const AUDIO_WAV = path.join(OUT_DIR, "ce5_promo_audio.wav");
const OUT_MP4 = path.join(OUT_DIR, "CE5_HPOP_Promo_1080p.mp4");
const QA_DIR = path.join(OUT_DIR, "qa_frames");

const HOST = ["127", "0", "0", "1"].join(".");
const FPS = 30;
const DURATION_S = 60;
const TOTAL_FRAMES = FPS * DURATION_S; // 1800 frames
const CDP_PORT = 9333;

const MIME = {
  ".html": "text/html; charset=utf-8",
  ".js": "application/javascript; charset=utf-8",
  ".mjs": "application/javascript; charset=utf-8",
  ".css": "text/css; charset=utf-8",
  ".json": "application/json; charset=utf-8",
  ".jpg": "image/jpeg",
  ".jpeg": "image/jpeg",
  ".png": "image/png",
  ".svg": "image/svg+xml",
};

function startStaticServer() {
  return new Promise((resolve) => {
    const server = http.createServer((req, res) => {
      const cleanUrl = (req.url || "/").split("?")[0];
      let decodedPath;
      try {
        decodedPath = decodeURIComponent(cleanUrl);
      } catch {
        res.writeHead(400);
        res.end("Bad request");
        return;
      }
      const filePath = path.resolve(WEBUI_DIR, decodedPath.replace(/^\/+/, ""));
      const insideWebui = filePath === WEBUI_DIR || filePath.startsWith(WEBUI_DIR + path.sep);
      if (!insideWebui || !fs.existsSync(filePath) || fs.statSync(filePath).isDirectory()) {
        res.writeHead(404);
        res.end("Not found");
        return;
      }
      const ext = path.extname(filePath).toLowerCase();
      res.writeHead(200, { "Content-Type": MIME[ext] || "application/octet-stream" });
      fs.createReadStream(filePath).pipe(res);
    });
    server.listen(0, HOST, () => {
      resolve({ server, port: server.address().port });
    });
  });
}

function findChrome() {
  if (process.env.CHROME_PATH && fs.existsSync(process.env.CHROME_PATH)) {
    return process.env.CHROME_PATH;
  }
  const pathNames = process.platform === "win32"
    ? ["chrome.exe", "msedge.exe", "chromium.exe"]
    : ["google-chrome", "chromium", "chromium-browser", "microsoft-edge"];
  const locator = process.platform === "win32" ? "where" : "which";
  for (const bin of pathNames) {
    const res = spawnSync(locator, [bin], { encoding: "utf8" });
    if (res.status === 0 && res.stdout) {
      const first = res.stdout.split(/\r?\n/).map((s) => s.trim()).find((s) => s && fs.existsSync(s));
      if (first) return first;
    }
  }
  const candidates = process.platform === "darwin"
    ? [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
      ]
    : process.platform === "win32"
      ? [
          path.join(process.env.PROGRAMFILES || "C:\\Program Files", "Google", "Chrome", "Application", "chrome.exe"),
          path.join(process.env["PROGRAMFILES(X86)"] || "C:\\Program Files (x86)", "Microsoft", "Edge", "Application", "msedge.exe"),
          path.join(process.env.PROGRAMFILES || "C:\\Program Files", "Microsoft", "Edge", "Application", "msedge.exe"),
        ]
      : ["/usr/bin/google-chrome", "/usr/bin/chromium", "/usr/bin/chromium-browser"];
  for (const p of candidates) {
    if (fs.existsSync(p)) return p;
  }
  throw new Error("No Chrome/Chromium/Edge executable found. Set CHROME_PATH to specify one.");
}

async function waitForCDP(port, timeoutMs = 20000) {
  const t0 = Date.now();
  const listUrl = `http://${HOST}:${port}/json/list`;
  while (Date.now() - t0 < timeoutMs) {
    try {
      const res = await fetch(listUrl);
      const targets = await res.json();
      const page = targets.find((x) => x.type === "page" && x.webSocketDebuggerUrl);
      if (page) return page.webSocketDebuggerUrl;
    } catch {}
    await new Promise((r) => setTimeout(r, 250));
  }
  throw new Error("Timed out waiting for Chrome CDP endpoint.");
}

class CDPClient {
  constructor(wsUrl) {
    this.ws = new WebSocket(wsUrl);
    this.nextId = 1;
    this.pending = new Map();
    this.ready = new Promise((resolve, reject) => {
      this.ws.addEventListener("open", resolve);
      this.ws.addEventListener("error", reject);
    });
    this.ws.addEventListener("message", (evt) => {
      const msg = JSON.parse(evt.data.toString());
      if (msg.id && this.pending.has(msg.id)) {
        const { resolve, reject } = this.pending.get(msg.id);
        this.pending.delete(msg.id);
        if (msg.error) reject(new Error(msg.error.message));
        else resolve(msg.result);
      }
    });
  }
  send(method, params = {}) {
    const id = this.nextId++;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.ws.send(JSON.stringify({ id, method, params }));
    });
  }
  close() {
    this.ws.close();
  }
}

async function main() {
  fs.mkdirSync(OUT_DIR, { recursive: true });
  fs.mkdirSync(QA_DIR, { recursive: true });

  const { server, port } = await startStaticServer();
  const chromePath = findChrome();
  const userDataDir = path.join(OUT_DIR, "_chrome_profile");
  fs.mkdirSync(userDataDir, { recursive: true });

  const targetUrl = `http://${HOST}:${port}/promo_ce5.html`;
  console.log(`[1/4] Local webui server ready on port ${port}`);
  console.log(`[2/4] Launching headless Chrome (${chromePath})...`);

  const chrome = spawn(chromePath, [
    "--headless=new",
    "--no-sandbox",
    "--disable-gpu-sandbox",
    "--enable-webgl",
    "--ignore-gpu-blocklist",
    "--window-size=1920,1080",
    "--force-device-scale-factor=1",
    "--hide-scrollbars",
    `--remote-debugging-port=${CDP_PORT}`,
    `--user-data-dir=${userDataDir}`,
    "about:blank",
  ], { stdio: "ignore" });

  let cdp;
  let ffmpeg;
  try {
    const wsUrl = await waitForCDP(CDP_PORT);
    cdp = new CDPClient(wsUrl);
    await cdp.ready;

    await cdp.send("Page.enable");
    await cdp.send("Runtime.enable");
    await cdp.send("Emulation.setDeviceMetricsOverride", {
      width: 1920,
      height: 1080,
      deviceScaleFactor: 1,
      mobile: false,
    });

    await cdp.send("Page.navigate", { url: targetUrl });

    // Wait for window.__promoReady === true
    let ready = false;
    for (let i = 0; i < 120; i++) {
      const r = await cdp.send("Runtime.evaluate", { expression: "Boolean(window.__promoReady)", returnByValue: true });
      if (r.result?.value === true) { ready = true; break; }
      await new Promise((res) => setTimeout(res, 250));
    }
    if (!ready) throw new Error("promo_ce5.html did not become ready within 30s.");
    console.log("[3/4] Scene & textures loaded. Starting 1800-frame capture -> FFmpeg...");

    const hasAudio = fs.existsSync(AUDIO_WAV);
    const ffArgs = [
      "-y",
      "-f", "image2pipe",
      "-vcodec", "mjpeg",
      "-framerate", String(FPS),
      "-i", "-",
    ];
    if (hasAudio) {
      ffArgs.push("-i", AUDIO_WAV, "-c:a", "aac", "-b:a", "320k", "-shortest");
    }
    ffArgs.push(
      "-c:v", "libx264",
      "-preset", "medium",
      "-crf", "16",
      "-pix_fmt", "yuv420p",
      "-movflags", "+faststart",
      OUT_MP4
    );

    ffmpeg = spawn("ffmpeg", ffArgs, { stdio: ["pipe", "ignore", "pipe"] });
    let ffStderr = "";
    ffmpeg.stderr.on("data", (d) => { ffStderr += d.toString(); });

    const qaFrames = new Map([
      [45,   "01_opening_title.jpg"],
      [300,  "02_act1_translunar.jpg"],
      [540,  "03_act2_lunar_loi.jpg"],
      [960,  "04_act3_transearth_sep.jpg"],
      [1275, "05_act4_sun_earth_l1.jpg"],
      [1560, "06_act5_dro_synodic.jpg"],
      [1740, "07_closing_summary.jpg"],
    ]);

    const tStart = Date.now();
    for (let f = 0; f < TOTAL_FRAMES; f++) {
      await cdp.send("Runtime.evaluate", {
        expression: `window.__renderFrame(${f}, ${TOTAL_FRAMES})`,
        returnByValue: false,
      });
      const shot = await cdp.send("Page.captureScreenshot", {
        format: "jpeg",
        quality: 94,
        fromSurface: true,
      });
      const buf = Buffer.from(shot.data, "base64");
      if (qaFrames.has(f)) {
        fs.writeFileSync(path.join(QA_DIR, qaFrames.get(f)), buf);
      }
      if (!ffmpeg.stdin.write(buf)) {
        await new Promise((r) => ffmpeg.stdin.once("drain", r));
      }
      if ((f + 1) % 150 === 0 || f === TOTAL_FRAMES - 1) {
        const elapsed = ((Date.now() - tStart) / 1000).toFixed(1);
        const pct = (((f + 1) / TOTAL_FRAMES) * 100).toFixed(1);
        console.log(`  Frame ${f + 1}/${TOTAL_FRAMES} (${pct}%) - ${elapsed}s elapsed`);
      }
    }

    ffmpeg.stdin.end();
    const exitCode = await new Promise((resolve) => ffmpeg.on("close", resolve));
    if (exitCode !== 0) {
      throw new Error(`FFmpeg failed with exit code ${exitCode}:\n${ffStderr.slice(-1500)}`);
    }

    const stat = fs.statSync(OUT_MP4);
    console.log(`[4/4] DONE! Output: ${OUT_MP4} (${(stat.size / 1024 / 1024).toFixed(2)} MB)`);
  } finally {
    if (cdp) cdp.close();
    chrome.kill();
    server.close();
    fs.rmSync(userDataDir, { recursive: true, force: true });
  }
}

main().catch((err) => {
  console.error("RENDER ERROR:", err);
  process.exit(1);
});
