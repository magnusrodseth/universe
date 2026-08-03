import init, { Sim, golden_trajectory } from "./wasm/universe_wasm.js";

const R_MIN_AU = 0.4;
const R_MAX_AU = 5.0;
const VIEW_AU = R_MAX_AU * 1.18; // half-width of the viewport, in AU
const SECONDS_PER_YEAR = 31_557_600;
const MAX_DPR = 1.5; // full retina quadruples the fill cost for no visible gain

/**
 * Harvard spectral sequence, hot to cool. Bodies are tinted by orbital
 * radius, so the disc's radial structure is legible without a legend.
 */
const SPECTRAL = ["#c6d4ff", "#e2e9ff", "#f4f6ff", "#fff0d9", "#ffd9a3", "#ffb36b"];

const el = (id) => document.getElementById(id);
const sky = el("sky");
const grid = el("grid");
const ctx = sky.getContext("2d", { alpha: false });
const gtx = grid.getContext("2d");

const ui = {
  tick: el("stat-tick"),
  time: el("stat-time"),
  dt: el("stat-dt"),
  solver: el("stat-solver"),
  energy: el("stat-energy"),
  fps: el("stat-fps"),
  hash: el("stat-hash"),
  play: el("btn-play"),
  reset: el("btn-reset"),
  seed: el("in-seed"),
  count: el("in-count"),
  theta: el("in-theta"),
  thetaOut: el("out-theta"),
  thetaNote: el("note-theta"),
  speed: el("in-speed"),
  speedOut: el("out-speed"),
  trails: el("in-trails"),
  verify: el("btn-verify"),
  verifyStatus: el("verify-status"),
  verdict: el("verdict"),
  verdictOp: el("verdict-op"),
  rows: el("ledger-rows"),
  capScale: el("cap-scale"),
  explain: el("btn-explain"),
  explainer: el("explainer"),
  explainClose: el("btn-explain-close"),
  explainRun: el("btn-explain-run"),
  explainReseed: el("btn-explain-reseed"),
};

let sim = null;
let memory = null;
let posView = null;
/** Body indices grouped by spectral bucket, so a frame costs 6 fill calls. */
let buckets = [];
let baselineEnergy = 0;
let running = true;
let dpr = 1;

/* ── rendering ──────────────────────────────────────────────── */

function resize() {
  dpr = Math.min(window.devicePixelRatio || 1, MAX_DPR);
  const w = Math.floor(sky.clientWidth * dpr);
  const h = Math.floor(sky.clientHeight * dpr);
  for (const c of [sky, grid]) {
    c.width = w;
    c.height = h;
  }
  clearSky();
  drawGrid();
}

function clearSky() {
  ctx.fillStyle = "#06070c";
  ctx.fillRect(0, 0, sky.width, sky.height);
}

/**
 * The scale ring: concentric circles at whole AU, drawn once onto a separate
 * static canvas. Keeping it off the animated layer means the trail fade never
 * smears it, and it costs nothing per frame.
 */
function drawGrid() {
  const w = grid.width;
  const h = grid.height;
  const cx = w / 2;
  const cy = h / 2;
  const scale = Math.min(w, h) / 2 / VIEW_AU;

  gtx.clearRect(0, 0, w, h);
  gtx.lineWidth = 1;
  gtx.font = `${10.5 * dpr}px "JetBrains Mono", monospace`;
  gtx.textBaseline = "middle";

  gtx.fillStyle = "rgba(126,142,186,0.34)";
  for (let au = 1; au <= Math.floor(VIEW_AU); au++) {
    const r = au * scale;
    gtx.strokeStyle = "rgba(126,142,186,0.10)";
    gtx.beginPath();
    gtx.arc(cx, cy, r, 0, Math.PI * 2);
    gtx.stroke();

    // Labelled on the diagonal, away from the dense orbital midline.
    const t = -Math.PI / 4;
    gtx.fillStyle = "rgba(126,142,186,0.34)";
    gtx.fillText(`${au}`, cx + r * Math.cos(t) + 5 * dpr, cy + r * Math.sin(t) - 5 * dpr);
  }

  // Corner ticks: frame the viewport as an instrument aperture.
  const m = 18 * dpr;
  const len = 14 * dpr;
  gtx.strokeStyle = "rgba(126,142,186,0.30)";
  for (const [x, sx] of [
    [m, 1],
    [w - m, -1],
  ]) {
    for (const [y, sy] of [
      [m, 1],
      [h - m, -1],
    ]) {
      gtx.beginPath();
      gtx.moveTo(x + sx * len, y);
      gtx.lineTo(x, y);
      gtx.lineTo(x, y + sy * len);
      gtx.stroke();
    }
  }
}

function positions() {
  // The view detaches if wasm memory grows; rebuild it when that happens.
  if (!posView || posView.buffer !== memory.buffer) {
    posView = new Float32Array(memory.buffer, sim.positions_ptr(), sim.positions_len());
  }
  return posView;
}

function draw() {
  const w = sky.width;
  const h = sky.height;
  const cx = w / 2;
  const cy = h / 2;
  const scale = Math.min(w, h) / 2 / VIEW_AU;

  if (ui.trails.checked) {
    // A slow fade lets a body's own orbit accumulate into a visible arc.
    ctx.globalCompositeOperation = "source-over";
    ctx.fillStyle = "rgba(6, 7, 12, 0.075)";
    ctx.fillRect(0, 0, w, h);
  } else {
    clearSky();
  }

  // Additive blending: overlapping bodies sum toward white instead of
  // painting over each other, so density reads as brightness. This is how
  // the disc gets structure rather than looking like scattered dust.
  ctx.globalCompositeOperation = "lighter";

  sim.refresh();
  const pos = positions();
  const size = Math.max(1, Math.round(1.6 * dpr));
  const half = size / 2;

  // One path and one fillStyle change per spectral bucket, rather than per
  // body. Canvas state changes are the dominant cost at these counts.
  for (let b = 0; b < buckets.length; b++) {
    const bucket = buckets[b];
    if (bucket.length === 0) continue;
    ctx.fillStyle = SPECTRAL[b];
    ctx.beginPath();
    for (let k = 0; k < bucket.length; k++) {
      const i = bucket[k];
      const px = cx + pos[i * 3] * scale;
      const py = cy - pos[i * 3 + 1] * scale;
      if (px < 0 || py < 0 || px > w || py > h) continue;
      ctx.rect(px - half, py - half, size, size);
    }
    ctx.fill();
  }

  // The star, drawn last and still additive so it blooms into the disc.
  const glow = ctx.createRadialGradient(cx, cy, 0, cx, cy, 30 * dpr);
  glow.addColorStop(0, "rgba(255,250,238,1)");
  glow.addColorStop(0.18, "rgba(255,231,190,0.6)");
  glow.addColorStop(0.5, "rgba(255,196,126,0.16)");
  glow.addColorStop(1, "rgba(255,170,90,0)");
  ctx.fillStyle = glow;
  ctx.beginPath();
  ctx.arc(cx, cy, 30 * dpr, 0, Math.PI * 2);
  ctx.fill();

  ctx.globalCompositeOperation = "source-over";
}

/* ── simulation lifecycle ───────────────────────────────────── */

function thetaValue() {
  return parseInt(ui.theta.value, 10) / 100;
}

function rebuild() {
  const seed = Math.max(0, parseInt(ui.seed.value, 10) || 0);
  const count = Math.min(4000, Math.max(2, parseInt(ui.count.value, 10) || 2));
  const theta = thetaValue();

  sim = new Sim(seed, count, R_MIN_AU, R_MAX_AU, theta);
  posView = null;
  baselineEnergy = sim.total_energy();

  // Spectral bucket is fixed at spawn: a body's orbital radius barely
  // changes, and this keeps a square root out of the render loop.
  sim.refresh();
  const pos = positions();
  buckets = SPECTRAL.map(() => []);
  for (let i = 1; i < sim.len(); i++) {
    const r = Math.hypot(pos[i * 3], pos[i * 3 + 1]);
    const t = (r - R_MIN_AU) / (R_MAX_AU - R_MIN_AU);
    const b = Math.min(SPECTRAL.length - 1, Math.max(0, Math.floor(t * SPECTRAL.length)));
    buckets[b].push(i);
  }

  ui.solver.textContent = sim.solver_label();
  ui.dt.textContent = `${(sim.dt_seconds() / 3600).toFixed(1)} h`;
  ui.capScale.textContent = `${VIEW_AU.toFixed(1)} AU`;
  clearSky();
}

let lastStats = 0;
let lastEnergy = 0;
let frames = 0;
let fpsMark = 0;

function tickStats(now) {
  // Cheap readouts at 8 Hz.
  if (now - lastStats > 125) {
    lastStats = now;
    ui.tick.textContent = sim.tick().toLocaleString();
    ui.time.textContent = `${((sim.tick() * sim.dt_seconds()) / SECONDS_PER_YEAR).toFixed(2)} yr`;
    ui.hash.textContent = sim.state_hash();
  }
  // total_energy is O(n^2), the same cost as a physics step. Once a second.
  if (now - lastEnergy > 1000) {
    lastEnergy = now;
    const drift = Math.abs((sim.total_energy() - baselineEnergy) / baselineEnergy);
    ui.energy.textContent = drift.toExponential(2);
  }
  frames++;
  if (now - fpsMark > 500) {
    ui.fps.textContent = `${Math.round((frames * 1000) / (now - fpsMark))} fps`;
    frames = 0;
    fpsMark = now;
  }
}

function frame(now) {
  if (running) {
    const steps = parseInt(ui.speed.value, 10);
    if (steps > 0) sim.step(steps);
  }
  draw();
  tickStats(now);
  requestAnimationFrame(frame);
}

/* ── determinism ledger ─────────────────────────────────────── */

let expectedRows = [];

function parseTrajectory(text) {
  return text
    .trim()
    .split("\n")
    .map((line) => {
      const [solver, tick, hash] = line.split(/\s+/);
      return { solver, tick, hash };
    });
}

function renderLedger(rows, states) {
  ui.rows.innerHTML = "";
  for (let i = 0; i < rows.length; i++) {
    const r = rows[i];
    const tr = document.createElement("tr");
    if (states && states[i]) tr.className = states[i];
    tr.innerHTML =
      `<td>${r.solver}</td><td>${r.tick}</td>` +
      `<td class="hash">${r.hash}</td>` +
      `<td class="glyph">${states && states[i] === "is-pass" ? "✓" : states && states[i] === "is-fail" ? "✗" : "·"}</td>`;
    ui.rows.appendChild(tr);
  }
}

async function loadReference() {
  const text = await fetch("/golden/disc_seed42.txt").then((r) => r.text());
  expectedRows = parseTrajectory(text);
  renderLedger(expectedRows, null);
  ui.verifyStatus.textContent = `${expectedRows.length} checkpoints on record`;
}

const reducedMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

async function verify() {
  ui.verify.disabled = true;
  ui.verdict.className = "ledger__verdict";
  ui.verdictOp.textContent = "?";
  ui.verifyStatus.className = "ledger__status";
  ui.verifyStatus.textContent = "recomputing in wasm…";

  // Yield a frame so the pending state paints before wasm blocks the thread.
  await new Promise(requestAnimationFrame);

  const t0 = performance.now();
  const actual = parseTrajectory(golden_trajectory());
  const elapsed = performance.now() - t0;

  const states = expectedRows.map((r, i) => (actual[i] && actual[i].hash === r.hash ? "is-pass" : "is-fail"));
  const failed = states.filter((s) => s === "is-fail").length;

  // Resolve the ledger one row at a time. The checkpoints were computed in
  // sequence, so showing them settle in sequence says something true.
  renderLedger(expectedRows, states.map(() => null));
  const trs = [...ui.rows.children];
  const step = reducedMotion ? 0 : 26;
  for (let i = 0; i < trs.length; i++) {
    if (step) await new Promise((r) => setTimeout(r, step));
    trs[i].className = states[i];
    trs[i].lastElementChild.textContent = states[i] === "is-pass" ? "✓" : "✗";
  }

  if (failed === 0) {
    ui.verdict.className = "ledger__verdict is-pass";
    ui.verdictOp.textContent = "≡";
    ui.verifyStatus.className = "ledger__status is-pass";
    ui.verifyStatus.textContent = `${states.length}/${states.length} identical · ${elapsed.toFixed(0)} ms`;
  } else {
    ui.verdict.className = "ledger__verdict is-fail";
    ui.verdictOp.textContent = "≠";
    ui.verifyStatus.className = "ledger__status is-fail";
    ui.verifyStatus.textContent = `${failed}/${states.length} diverged`;
  }
  ui.verify.disabled = false;
}

/* ── tooltips ───────────────────────────────────────────────────
   One floating element reused by every label, rather than fifteen hidden
   nodes in the DOM. Opens on hover and on keyboard focus, and flips to the
   left when the anchor sits in the right-hand rail.
   ─────────────────────────────────────────────────────────────── */

const tooltip = document.createElement("div");
tooltip.className = "tooltip";
tooltip.setAttribute("role", "tooltip");
document.body.appendChild(tooltip);

let tipTimer = null;

function showTip(anchor) {
  clearTimeout(tipTimer);
  tooltip.textContent = anchor.dataset.tip;

  // Measure off-screen first, then decide which side to open on.
  tooltip.style.left = "-9999px";
  tooltip.style.top = "0px";
  tooltip.classList.add("is-visible");

  const a = anchor.getBoundingClientRect();
  const t = tooltip.getBoundingClientRect();
  const gap = 10;
  const pad = 12;

  let left = a.left;
  if (a.left + t.width + pad > window.innerWidth) left = a.right - t.width;
  left = Math.max(pad, Math.min(left, window.innerWidth - t.width - pad));

  let top = a.bottom + gap;
  if (top + t.height + pad > window.innerHeight) top = a.top - t.height - gap;
  top = Math.max(pad, top);

  tooltip.style.left = `${Math.round(left)}px`;
  tooltip.style.top = `${Math.round(top)}px`;
}

function hideTip() {
  tipTimer = setTimeout(() => tooltip.classList.remove("is-visible"), 60);
}

for (const anchor of document.querySelectorAll(".tip[data-tip]")) {
  anchor.addEventListener("mouseenter", () => showTip(anchor));
  anchor.addEventListener("mouseleave", hideTip);
  anchor.addEventListener("focus", () => showTip(anchor));
  anchor.addEventListener("blur", hideTip);
}
document.addEventListener("keydown", (e) => {
  if (e.key !== "Escape") return;
  tooltip.classList.remove("is-visible");
  if (!ui.explainer.hidden) closeExplainer();
});

/* ── the explainer ──────────────────────────────────────────────
   Rises over the viewport with the disc still visible behind it, so the
   thing being described stays on screen while you read about it. The two
   closing actions do rather than tell: one runs the cross-platform check,
   the other reseeds so you watch a different universe appear.
   ─────────────────────────────────────────────────────────────── */

function openExplainer() {
  ui.explainer.hidden = false;
  // One frame between unhiding and adding the class, or the transition
  // has nothing to animate from.
  requestAnimationFrame(() => {
    ui.explainer.classList.add("is-open");
    ui.explain.classList.add("is-hidden");
    ui.explain.setAttribute("aria-expanded", "true");
    ui.explainClose.focus();
  });
}

function closeExplainer() {
  ui.explainer.classList.remove("is-open");
  ui.explain.classList.remove("is-hidden");
  ui.explain.setAttribute("aria-expanded", "false");
  setTimeout(() => {
    ui.explainer.hidden = true;
  }, 280);
}

ui.explain.addEventListener("click", openExplainer);
ui.explainClose.addEventListener("click", closeExplainer);
ui.explainer.addEventListener("click", (e) => {
  if (e.target === ui.explainer) closeExplainer();
});
ui.explainRun.addEventListener("click", () => {
  closeExplainer();
  verify();
});
ui.explainReseed.addEventListener("click", () => {
  // A visibly different universe, then straight back to watching it.
  ui.seed.value = String((parseInt(ui.seed.value, 10) || 0) + 1);
  rebuild();
  closeExplainer();
});

/* ── wiring ─────────────────────────────────────────────────── */

ui.play.addEventListener("click", () => {
  running = !running;
  ui.play.textContent = running ? "pause" : "play";
});
ui.reset.addEventListener("click", rebuild);
ui.seed.addEventListener("change", rebuild);
ui.count.addEventListener("change", rebuild);
ui.speed.addEventListener("input", () => {
  ui.speedOut.textContent = ui.speed.value;
});
ui.theta.addEventListener("input", () => {
  const t = thetaValue();
  ui.thetaOut.textContent = t.toFixed(2);
  ui.thetaNote.textContent = t === 0 ? "exact pairwise, O(n²)" : "barnes-hut, O(n log n)";
});
// Rebuild on release, not on every slider tick: changing the solver restarts
// the universe, and doing that mid-drag would be unusable.
ui.theta.addEventListener("change", rebuild);
ui.verify.addEventListener("click", verify);
window.addEventListener("resize", resize);

// Apply defaults explicitly. Browsers restore slider positions across
// reloads even with autocomplete="off", which silently changes what the
// page starts with.
const DEFAULTS = { seed: "42", count: "400", theta: "50", speed: "2", trails: true };
ui.seed.value = DEFAULTS.seed;
ui.count.value = DEFAULTS.count;
ui.theta.value = DEFAULTS.theta;
ui.speed.value = DEFAULTS.speed;
ui.trails.checked = DEFAULTS.trails;
ui.thetaOut.textContent = (parseInt(DEFAULTS.theta, 10) / 100).toFixed(2);
ui.speedOut.textContent = DEFAULTS.speed;

const wasmExports = await init();
memory = wasmExports.memory;
resize();
rebuild();
loadReference();
requestAnimationFrame(frame);
