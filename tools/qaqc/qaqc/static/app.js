// Inundate QA/QC dashboard. Plain JS over the server's JSON API (qaqc/server.py).
"use strict";

// Every colour comes from the theme tokens in style.css (light "Topo sheet", dark "Control room"),
// read again whenever the theme changes. Engines keep fixed categorical slots, never cycled.
// Sequential (magnitude): water, light to dark (dark theme: dark to light). Diverging (B - A):
// ochre or amber below zero, neutral at zero, purple or lilac above.
let ENGINE_COLORS = {}, EXTRA_COLORS = [], SEQ = [], DIV = [], NULL_COLOR = "", C = {};
function readTheme() {
  const cs = getComputedStyle(document.documentElement), v = (k) => cs.getPropertyValue("--" + k).trim();
  ENGINE_COLORS = { swmm5: v("eng-swmm5"), openswmm: v("eng-openswmm"), inundate: v("eng-inundate"), "inundate-swmm5": v("eng-inundate-swmm5") };
  EXTRA_COLORS = [0, 1, 2, 3].map((i) => v("eng-x" + i));
  SEQ = [0, 1, 2, 3, 4, 5, 6].map((i) => v("water-" + i));
  DIV = [0, 1, 2, 3, 4, 5, 6].map((i) => v("div-" + i));
  NULL_COLOR = v("null");
  C = Object.fromEntries(["text", "text-2", "surface", "line", "sel", "casing", "node-stroke", "outfall", "polygon", "extent",
    "ground", "crown", "invert", "grid", "zero", "diff-line", "cursor", "font"].map((k) => [k.replace(/-(.)/g, (_, c) => c.toUpperCase()), v(k)]));
}
readTheme();
// Plotly layouts get the theme's font, text, grid and background here.
function plotReact(el, traces, layout, config) {
  const ax = (a) => ({ gridcolor: C.grid, linecolor: C.line, zerolinecolor: C.zero, tickcolor: C.line, ...a });
  const lay = { ...layout, paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)", font: { family: C.font, color: C.text2, size: 12 },
    hoverlabel: { bgcolor: C.surface, bordercolor: C.line, font: { family: C.font, color: C.text } } };
  for (const k of Object.keys(lay)) if (/^[xy]axis\d*$/.test(k)) lay[k] = ax(lay[k]);
  if (lay.legend) lay.legend = { ...lay.legend, font: { color: C.text, ...(lay.legend.font || {}) } };
  return Plotly.react(el, traces, lay, config);
}
const emptyPlot = (el, text) => plotReact(el, [], { annotations: [{ text, showarrow: false, xref: "paper", yref: "paper", x: 0.5, y: 0.5, font: { color: C.text2, size: 13 } }], xaxis: { visible: false }, yaxis: { visible: false }, margin: { t: 10 } }, { responsive: true });

const NODE_VARS = { depth: "Depth", head: "Head (HGL)", flooding: "Flooding", total_inflow: "Total inflow", volume: "Volume" };
const LINK_VARS = { flow: "Flow", velocity: "Velocity", depth: "Depth", capacity: "Capacity (d/D)" };
const SURF_FIELDS = { depth: "Depth", head: "Water level", speed: "Speed" };
const SURF_UNITS = { depth: "m", head: "m", speed: "m/s" };

const S = {
  status: null, models: [], model: null, net: null, runs: [],
  plot: new Set(), A: null, B: null,
  show: "A", when: "time", nodeVar: "depth", linkVar: "flow",
  times: [], ti: 0, playing: null,
  sel: null, cmp: { node: null, link: null }, tblKind: "node", sort: { key: "max_abs_diff", dir: -1 },
  proj: null, map: null, layers: { nodes: {}, links: {} }, group: null,
  scale: { node: null, link: null }, frameBusy: false, frameAgain: false,
  profile: null, job: null,
  surf: { field: "depth", dry: 0.01, layer: null, mesh: null, meshRun: null, values: null, scale: null, label: "" },
};

// ---------------------------------------------------------------- helpers
const $ = (q) => document.querySelector(q);
const api = async (url, opts) => {
  const r = await fetch(url, opts);
  if (!r.ok) {
    let msg = r.statusText;
    try { msg = (await r.json()).detail || msg; } catch (e) { /* not JSON */ }
    throw new Error(msg);
  }
  const ct = r.headers.get("content-type") || "";
  return ct.includes("json") ? r.json() : r.text();
};
const qs = (o) => new URLSearchParams(Object.fromEntries(Object.entries(o).filter(([, v]) => v !== null && v !== undefined))).toString();
function toast(msg, ms = 3500) {
  const t = $("#toast"); t.textContent = msg; t.style.display = "block";
  clearTimeout(toast._t); toast._t = setTimeout(() => (t.style.display = "none"), ms);
}
const fmt = (v, d = 4) => (v === null || v === undefined || Number.isNaN(v)) ? "–" : (Math.abs(v) >= 1e5 || (Math.abs(v) < 1e-3 && v !== 0) ? v.toExponential(2) : (+v.toPrecision(d)).toString());
// Run summaries: below 0.001 reads as "< 0.001", not as an exponent.
const small = (v, d) => (v !== null && v !== undefined && Math.abs(v) < 1e-3 && v !== 0 ? "&lt;&nbsp;0.001" : fmt(v, d));
function hms(s) {
  const sign = s < 0 ? "-" : ""; s = Math.abs(Math.round(s));
  const h = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60), x = s % 60;
  return `${sign}${h}:${String(m).padStart(2, "0")}:${String(x).padStart(2, "0")}`;
}
const runById = (id) => S.runs.find((r) => r.id === id);
function runColor(run) {
  if (!run) return C.text2;
  if (ENGINE_COLORS[run.engine]) return ENGINE_COLORS[run.engine];
  const extras = [...new Set(S.runs.map((r) => r.engine).filter((e) => !ENGINE_COLORS[e]))];
  return EXTRA_COLORS[extras.indexOf(run.engine) % EXTRA_COLORS.length];
}
// The run's own clock time ("ran 04:24"), so it never reads as a simulation time.
const runName = (run) => run ? `${run.label}, ran ${run.id.slice(9, 13).replace(/(..)(..)/, "$1:$2")}` : "";
function unitOf(kind, v) {
  if (!S.net) return "";
  const L = S.net.length_unit, Q = S.net.flow_units.toLowerCase();
  if (kind === "node") return { depth: L, head: L, flooding: Q, total_inflow: Q, volume: L + "³" }[v] || "";
  return { flow: Q, velocity: L + "/s", depth: L, capacity: "" }[v] || "";
}

// ---------------------------------------------------------------- startup
async function init() {
  S.status = await api("/api/status");
  $("#ws").textContent = "workspace: " + S.status.workspace;
  const box = $("#engine-boxes");
  box.innerHTML = "";
  for (const p of S.status.presets) {
    const ok = S.status.engines[p.kind].ok;
    const l = document.createElement("label");
    if (!ok) l.className = "na";
    l.innerHTML = `<input type="checkbox" value="${p.key}" ${ok ? "checked" : "disabled"}> <span class="swatch" data-engine="${p.key}" style="background:${ENGINE_COLORS[p.key]}"></span> ${p.label}` +
      (ok ? "" : ` <span class="small">(not installed: ${S.status.engines[p.kind].hint})</span>`);
    box.appendChild(l);
  }
  for (const [k, v] of Object.entries(NODE_VARS)) $("#node-var").add(new Option(v, k));
  for (const [k, v] of Object.entries(LINK_VARS)) $("#link-var").add(new Option(v, k));
  wire();
  await loadModels();
}

async function loadModels(select) {
  S.models = await api("/api/models");
  const sel = $("#model-select");
  sel.innerHTML = "";
  if (!S.models.length) sel.add(new Option("No models yet: add a .inp under Model setup", ""));
  $("#setup").open = !S.models.length;
  for (const m of S.models) sel.add(new Option(m.name + (m.exists ? "" : " (file missing)"), m.key));
  const want = select || localStorage.getItem("qaqc.model");
  if (want && S.models.some((m) => m.key === want)) sel.value = want;
  if (sel.value) await openModel(sel.value);
}

async function openModel(key) {
  S.model = key;
  localStorage.setItem("qaqc.model", key);
  const m = S.models.find((x) => x.key === key);
  $("#epsg").value = m.epsg || "";
  $("#cpl-row").style.display = m.kind === "coupling" ? "" : "none";
  $("#org-x").value = m.origin_x ?? ""; $("#org-y").value = m.origin_y ?? ""; $("#mpu").value = m.metres_per_unit ?? "";
  for (const box of document.querySelectorAll("#engine-boxes input")) {
    const kind = S.status.presets.find((p) => p.key === box.value).kind;
    const usable = S.status.engines[kind].ok && (m.kind !== "coupling" || box.value === "inundate");
    box.disabled = !usable;
    if (!usable) box.checked = false;
    else if (!box.dataset.touched) box.checked = true;
  }
  S.net = await api(`/api/models/${key}/network`);
  $("#model-info").textContent = `${S.net.nodes.length} nodes, ${S.net.links.length} links, ${S.net.flow_units}` + (S.net.title ? `. ${S.net.title}` : "");
  const dl = $("#find-list"), nl = $("#node-list");
  dl.innerHTML = ""; nl.innerHTML = "";
  for (const n of S.net.nodes) { dl.appendChild(new Option(n.id, "node:" + n.id)); nl.appendChild(new Option(n.id)); }
  for (const l of S.net.links) dl.appendChild(new Option(l.id, "link:" + l.id));
  S.sel = null; S.profile = null; S.cmp = { node: null, link: null };
  await setupProjection(m.epsg);
  drawNetwork();
  S.surf.layer = new SurfaceLayer().addTo(S.map);
  S.surf.mesh = null; S.surf.meshRun = null;
  S.map.on("click", pickCell);
  await loadRuns(true);
}

// ---------------------------------------------------------------- map
async function setupProjection(epsg) {
  S.proj = null;
  if (epsg) {
    try {
      const code = String(epsg).replace(/^EPSG:/i, "");
      let def = localStorage.getItem("qaqc.epsg." + code);
      if (!def) {
        def = (await (await fetch(`https://epsg.io/${code}.proj4`)).text()).trim();
        if (!def.startsWith("+proj")) throw new Error("unknown EPSG code");
        localStorage.setItem("qaqc.epsg." + code, def);
      }
      const p = proj4(def, "WGS84");
      S.proj = (x, y) => { const [lon, lat] = p.forward([x, y]); return [lat, lon]; };
    } catch (e) {
      toast(`Map CRS EPSG:${epsg} not applied (${e.message}); drawing in model coordinates.`);
    }
  }
  if (S.map) { S.map.remove(); S.map = null; }
  if (S.proj) {
    S.map = L.map("map", { preferCanvas: true, zoomSnap: 0.25 });
    L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png", {
      maxZoom: 21, maxNativeZoom: 19, attribution: "© OpenStreetMap contributors",
    }).addTo(S.map);
  } else {
    const xs = S.net.nodes.filter((n) => n.x !== null).map((n) => n.x);
    const ys = S.net.nodes.filter((n) => n.y !== null).map((n) => n.y);
    const x0 = xs.length ? Math.min(...xs) : 0, y0 = ys.length ? Math.min(...ys) : 0;
    S.proj = null;
    S.local = (x, y) => [y - y0, x - x0];
    S.map = L.map("map", { crs: L.CRS.Simple, preferCanvas: true, zoomSnap: 0.25, minZoom: -30, maxZoom: 12 });
  }
}
const ll = (x, y) => (S.proj ? S.proj(x, y) : S.local(x, y));
const nodeStroke = (n) => (n && n.kind === "outfall" ? C.outfall : C.nodeStroke);

function drawNetwork() {
  const nodes = Object.fromEntries(S.net.nodes.map((n) => [n.id, n]));
  S.layers = { nodes: {}, links: {}, casing: [], deco: [] };
  S.group = L.featureGroup().addTo(S.map);
  const renderer = L.canvas({ tolerance: 6 });
  for (const p of S.net.polygons) {
    if (p.xy.length > 2) S.layers.deco.push(L.polygon(p.xy.map(([x, y]) => ll(x, y)), { renderer, color: C.polygon, weight: 1, opacity: 0.6, fillOpacity: 0.05, interactive: false, role: "polygon" }).addTo(S.group));
  }
  for (const lk of S.net.links) {
    const a = nodes[lk.from], b = nodes[lk.to];
    if (!a || !b || a.x === null || b.x === null) continue;
    const pts = [[a.x, a.y], ...lk.vertices, [b.x, b.y]].map(([x, y]) => ll(x, y));
    S.layers.casing.push(L.polyline(pts, { renderer, color: C.casing, weight: lk.kind === "conduit" ? 6 : 5, opacity: 0.9, interactive: false }).addTo(S.group));
    const line = L.polyline(pts, { renderer, color: NULL_COLOR, weight: lk.kind === "conduit" ? 3 : 2.5, dashArray: lk.kind === "conduit" ? null : "4 3" });
    line.on("click", (e) => { L.DomEvent.stopPropagation(e); select("link", lk.id); });
    line.bindTooltip(() => tipText("link", lk.id), { sticky: true });
    line.addTo(S.group);
    S.layers.links[lk.id] = line;
  }
  for (const n of S.net.nodes) {
    if (n.x === null) continue;
    const big = n.kind === "storage" || n.kind === "outfall";
    const c = L.circleMarker(ll(n.x, n.y), {
      renderer, radius: (big ? 6 : 4) * (S.net.nodes.length > 500 ? 0.6 : 1), weight: n.kind === "outfall" ? 2 : 1, color: nodeStroke(n),
      fillColor: NULL_COLOR, fillOpacity: 1,
    });
    c.on("click", (e) => { L.DomEvent.stopPropagation(e); e.originalEvent.shiftKey ? profilePick(n.id) : select("node", n.id); });
    c.bindTooltip(() => tipText("node", n.id), { sticky: true });
    c.addTo(S.group);
    S.layers.nodes[n.id] = c;
  }
  const b = S.group.getBounds();
  if (S.net.surface_extent) {
    const [x0, y0, x1, y1] = S.net.surface_extent;
    b.extend(L.latLng(ll(x0, y0))); b.extend(L.latLng(ll(x1, y1)));
    S.layers.deco.push(L.rectangle([ll(x0, y0), ll(x1, y1)], { renderer, color: C.extent, weight: 1, dashArray: "4 4", fill: false, interactive: false, role: "extent" }).addTo(S.group));
  }
  S.map.invalidateSize();
  if (b.isValid()) S.map.fitBounds(b, { paddingTopLeft: [30, 90], paddingBottomRight: [220, 70] });
  else toast("This model has no [COORDINATES]: the map is empty, but plots and tables still work.");
}

function tipText(kind, id) {
  const v = (S.frame && S.frame[kind] && S.frame[kind].get(id));
  const varName = kind === "node" ? S.nodeVar : S.linkVar;
  const info = kind === "node" ? S.net.nodes.find((n) => n.id === id) : S.net.links.find((l) => l.id === id);
  const what = S.show === "diff" ? "B − A " : `${S.show} `;
  return `<b>${id}</b> <span class="muted">${info ? info.kind : kind}</span><br>${what}${S.when === "peak" ? "peak " : ""}${varName}: ${fmt(v)} ${unitOf(kind, varName)}`;
}

function colorFor(v, scale) {
  if (v === null || v === undefined || !scale) return NULL_COLOR;
  const ramp = scale.div ? DIV : SEQ;
  let f;
  if (scale.div) f = scale.max > 0 ? (v / scale.max + 1) / 2 : 0.5;
  else f = scale.max > scale.min ? (Math.abs(v) - scale.min) / (scale.max - scale.min) : 0;
  f = Math.max(0, Math.min(1, f));
  return ramp[Math.min(ramp.length - 1, Math.floor(f * ramp.length))];
}

function percentile(arr, p) {
  const a = arr.filter((v) => v !== null && Number.isFinite(v)).map(Math.abs).sort((x, y) => x - y);
  if (!a.length) return 0;
  return a[Math.min(a.length - 1, Math.floor(p * (a.length - 1)))];
}

// Colour scales are fixed per (run, variable, mode) so colours mean the same thing at every time.
async function computeScales() {
  await computeSurfaceScale();
  S.scale = { node: null, link: null };
  const pair = S.show === "diff";
  if ((pair && (!S.A || !S.B)) || (!pair && !S[S.show])) return;
  for (const kind of ["node", "link"]) {
    const v = kind === "node" ? S.nodeVar : S.linkVar;
    const how = kind === "link" ? "absmax" : "max";
    try {
      if (pair) {
        const r = await api("/api/frame?" + qs({ model: S.model, run: S.B, ref: S.A, kind, var: v, how }));
        // The peak differences bound most differences at a time; the 98th percentile keeps one outlier from washing out the map.
        const c = S.cmp[kind] && S.cmp[kind].var === v ? S.cmp[kind].rows.map((x) => x.max_abs_diff) : r.values;
        S.scale[kind] = { div: true, max: percentile(c, 0.98) || 1e-9 };
      } else {
        const r = await api("/api/frame?" + qs({ model: S.model, run: S[S.show], kind, var: v, how }));
        S.scale[kind] = { div: false, min: 0, max: percentile(r.values, 0.98) || 1e-9 };
      }
    } catch (e) { S.scale[kind] = null; }
  }
}

async function refreshMap() {
  if (S.frameBusy) { S.frameAgain = true; return; }
  S.frameBusy = true;
  try {
    do {
      S.frameAgain = false;
      await paintFrame();
    } while (S.frameAgain);
  } finally { S.frameBusy = false; }
}

async function paintFrame() {
  const pair = S.show === "diff";
  const run = pair ? S.B : S[S.show];
  S.frame = { node: new Map(), link: new Map() };
  if (run && (!pair || S.A)) {
    const t = S.times[S.ti];
    for (const kind of ["node", "link"]) {
      const v = kind === "node" ? S.nodeVar : S.linkVar;
      const how = S.when === "peak" ? (kind === "link" ? "absmax" : "max") : "value";
      try {
        const r = await api("/api/frame?" + qs({ model: S.model, run, ref: pair ? S.A : null, kind, var: v, t: S.when === "time" ? t : null, how }));
        r.ids.forEach((id, i) => S.frame[kind].set(id, r.values[i]));
      } catch (e) { /* this run lacks the variable: leave grey */ }
    }
  }
  for (const [id, m] of Object.entries(S.layers.nodes)) m.setStyle({ fillColor: colorFor(S.frame.node.get(id), S.scale.node) });
  for (const [id, l] of Object.entries(S.layers.links)) {
    const isSel = S.sel && S.sel.kind === "link" && S.sel.id === id;
    l.setStyle({ color: colorFor(S.frame.link.get(id), S.scale.link), weight: isSel ? 7 : (l.options.dashArray ? 2.5 : 3) });
  }
  if (S.sel && S.sel.kind === "node" && S.layers.nodes[S.sel.id]) S.layers.nodes[S.sel.id].setStyle({ color: C.sel, weight: 3 });
  await paintSurface();
  drawLegend();
}

function drawLegend() {
  const parts = [];
  const pair = S.show === "diff";
  const who = pair ? `B − A: ${runName(runById(S.B))} − ${runName(runById(S.A))}` : runName(runById(S[S.show])) || "no run selected";
  parts.push(`<div class="small muted">${who}</div>`);
  for (const kind of ["node", "link"]) {
    const sc = S.scale[kind], v = kind === "node" ? S.nodeVar : S.linkVar;
    const label = `${kind === "node" ? "Nodes" : "Links"}: ${S.when === "peak" ? "peak " : ""}${kind === "node" ? NODE_VARS[v] : LINK_VARS[v]}${kind === "link" && !pair ? " (magnitude)" : ""}`;
    if (!sc) { parts.push(`<div>${label}: <span class="muted">no data</span></div>`); continue; }
    const ramp = sc.div ? DIV : SEQ;
    const lo = sc.div ? -sc.max : sc.min, hi = sc.max;
    parts.push(`<div>${label} <span class="muted">${unitOf(kind, v)}</span></div><div class="bar" style="background:linear-gradient(to right,${ramp.join(",")})"></div><div class="ends small"><span>${fmt(lo, 3)}</span>${sc.div ? "<span>0</span>" : ""}<span>≥ ${fmt(hi, 3)}</span></div>`);
  }
  if (S.surf.field !== "none") {
    const sc = S.surf.scale, f = S.surf.field;
    if (!sc) parts.push(`<div>Surface: ${SURF_FIELDS[f]} <span class="muted">${S.surf.label || "no 2D results in this run"}</span></div>`);
    else {
      const ramp = sc.div ? DIV : SEQ;
      parts.push(`<div>Surface: ${S.when === "peak" ? "peak " : ""}${SURF_FIELDS[f]} <span class="muted">${SURF_UNITS[f]}${f === "depth" && !sc.div ? `, hidden below ${S.surf.dry} m` : ""}</span></div><div class="bar" style="background:linear-gradient(to right,${ramp.join(",")})"></div><div class="ends small"><span>${fmt(sc.div ? -sc.max : sc.min, 3)}</span>${sc.div ? "<span>0</span>" : ""}<span>≥ ${fmt(sc.max, 3)}</span></div>`);
    }
  }
  $("#legend").innerHTML = parts.join("");
}

// ---------------------------------------------------------------- runs
async function loadRuns(pickDefaults) {
  S.runs = S.model ? await api(`/api/models/${S.model}/runs`) : [];
  const ok = S.runs.filter((r) => r.status === "ok");
  const valid = (id) => ok.some((r) => r.id === id);
  if (pickDefaults || !valid(S.A) || !valid(S.B)) {
    const latest = {};
    for (const r of ok) if (!latest[r.engine]) latest[r.engine] = r.id; // runs come newest first
    S.plot = new Set(Object.values(latest));
    const pick = (...e) => e.map((k) => latest[k]).find(Boolean);
    S.A = valid(S.A) && !pickDefaults ? S.A : pick("swmm5", "openswmm", "inundate-swmm5", "inundate") || (ok[0] && ok[0].id) || null;
    S.B = valid(S.B) && !pickDefaults ? S.B : pick("inundate", "inundate-swmm5", "openswmm") || null;
    if (S.B === S.A) S.B = ok.find((r) => r.id !== S.A)?.id || null;
  }
  renderRuns();
  await runsChanged();
}

function renderRuns() {
  const tb = $("#runs-table tbody");
  tb.innerHTML = "";
  if (!S.runs.length) tb.innerHTML = `<tr><td colspan="7" class="muted small">No runs yet. Tick engines above and press Run.</td></tr>`;
  for (const r of S.runs) {
    const ok = r.status === "ok";
    const tr = document.createElement("tr");
    tr.className = [r.status === "error" ? "err" : "", S.A === r.id ? "is-a" : "", S.B === r.id ? "is-b" : ""].join(" ").trim();
    const cont = r.routing_continuity_pct ?? r.mass_error_pct;
    tr.innerHTML = `
      <td>${ok ? `<input type="checkbox" data-plot="${r.id}" ${S.plot.has(r.id) ? "checked" : ""}>` : ""}</td>
      <td class="eng" title="${r.id}\n${r.version || ""}${r.message ? "\n" + r.message : ""}"><div><span class="swatch" style="background:${runColor(r)}"></span> ${S.A === r.id ? '<span class="ab" title="Reference run">A</span>' : ""}${S.B === r.id ? '<span class="ab" title="Compared run">B</span>' : ""}${r.label}</div><div class="when">${(r.started || "").slice(5, 16)}${r.status !== "ok" ? " · " + r.status : ""}</div></td>
      <td>${ok ? `<input type="radio" name="runA" data-a="${r.id}" ${S.A === r.id ? "checked" : ""}>` : ""}</td>
      <td>${ok ? `<input type="radio" name="runB" data-b="${r.id}" ${S.B === r.id ? "checked" : ""}>` : ""}</td>
      <td class="num">${r.wall_s !== undefined ? small(r.wall_s, 2) + "&nbsp;s" : ""}</td>
      <td class="num">${cont !== undefined && cont !== null ? small(cont, 2) : ""}</td>
      <td class="acts"><button data-log="${r.id}" title="Log and report">Log</button> <button data-del="${r.id}" title="Delete run" aria-label="Delete run">✕</button></td>`;
    tb.appendChild(tr);
  }
}

async function runsChanged() {
  const base = runById(S.A) || runById(S.B) || S.runs.find((r) => r.status === "ok");
  S.times = [];
  if (base && base.status === "ok") {
    try {
      const r = await api("/api/series?" + qs({ model: S.model, kind: "node", id: S.net.nodes[0]?.id, var: "depth", runs: base.id }));
      S.times = r.series[0].times || [];
    } catch (e) { S.times = []; }
    if (!S.times.length && base.n_times) {
      const step = (base.t_end - base.t_start) / Math.max(1, base.n_times - 1);
      S.times = Array.from({ length: base.n_times }, (_, i) => base.t_start + i * step);
    }
  }
  const slider = $("#time");
  slider.max = Math.max(0, S.times.length - 1);
  S.ti = Math.min(S.ti, slider.max);
  if (S.ti === 0 && S.times.length) S.ti = Math.floor(S.times.length / 2);
  slider.value = S.ti;
  updateTimeLabel();
  await loadCompare();
  await computeScales();
  await refreshMap();
  await drawSeries();
  await drawProfile();
}

function updateTimeLabel() {
  const t = S.times[S.ti];
  if (t === undefined) { $("#time-label").textContent = "no results"; return; }
  let abs = "";
  if (S.net && S.net.start) {
    const d = new Date(Date.parse(S.net.start + "Z") + t * 1000);
    abs = ", " + d.toISOString().slice(0, 16).replace("T", " ");
  }
  $("#time-label").innerHTML = `${hms(t)} <span class="muted small">into the run${abs}</span>`;
}

// ---------------------------------------------------------------- comparison table
async function loadCompare() {
  S.cmp = { node: null, link: null };
  if (!S.A || !S.B) { renderTable(); return; }
  for (const kind of ["node", "link"]) {
    const v = kind === "node" ? S.nodeVar : S.linkVar;
    try {
      const r = await api("/api/compare?" + qs({ model: S.model, a: S.A, b: S.B, kind, var: v }));
      S.cmp[kind] = { ...r, var: v };
    } catch (e) { S.cmp[kind] = null; }
  }
  renderTable();
}

const COLS = [
  ["id", "Element"], ["peak_a", "Peak A"], ["peak_b", "Peak B"], ["d_peak", "Δ peak"], ["d_peak_pct", "Δ peak %"],
  ["d_t_peak", "Δ t peak (s)"], ["max_abs_diff", "max |B − A|"], ["rmse", "RMSE"], ["nse", "NSE"],
];

function renderTable() {
  const c = S.cmp[S.tblKind];
  const head = $("#cmp-table thead"), body = $("#cmp-table tbody");
  head.innerHTML = "<tr>" + COLS.map(([k, n]) => `<th data-k="${k}">${n}${S.sort.key === k ? (S.sort.dir < 0 ? " ▾" : " ▴") : ""}</th>`).join("") + "</tr>";
  body.innerHTML = "";
  if (!c || c.missing) {
    $("#tbl-summary").textContent = !S.A || !S.B ? "Pick runs A and B in the Runs list." : "One of the runs has no results for this variable.";
    return;
  }
  const s = c.summary, v = c.var, u = unitOf(S.tblKind, v);
  $("#tbl-summary").textContent = `${S.tblKind === "node" ? NODE_VARS[v] : LINK_VARS[v]} (${u}) · ${s.common} common elements` +
    (s.only_a.length ? ` · ${s.only_a.length} only in A` : "") + (s.only_b.length ? ` · ${s.only_b.length} only in B` : "") +
    ` · largest |B − A| ${fmt(s.max_abs_diff)} · median NSE ${fmt(s.median_nse, 3)} · worst NSE ${fmt(s.worst_nse, 3)}`;
  const f = $("#tbl-filter").value.trim().toLowerCase();
  const rows = c.rows.filter((r) => !f || r.id.toLowerCase().includes(f));
  const k = S.sort.key, d = S.sort.dir;
  rows.sort((a, b) => {
    let x = a[k], y = b[k];
    if (k === "id") return d * String(x).localeCompare(String(y), undefined, { numeric: true });
    if (k === "d_peak" || k === "d_peak_pct" || k === "d_t_peak") { x = x === null ? null : Math.abs(x); y = y === null ? null : Math.abs(y); }
    if (x === null) return 1; if (y === null) return -1;
    return d * (x - y);
  });
  const frag = document.createDocumentFragment();
  for (const r of rows.slice(0, 2000)) {
    const tr = document.createElement("tr");
    if (S.sel && S.sel.kind === S.tblKind && S.sel.id === r.id) tr.className = "sel";
    tr.dataset.id = r.id;
    tr.innerHTML = COLS.map(([k2]) => `<td>${k2 === "id" ? r.id : fmt(r[k2], k2 === "nse" ? 3 : 4)}</td>`).join("");
    frag.appendChild(tr);
  }
  body.appendChild(frag);
}

// ---------------------------------------------------------------- time series
function select(kind, id, zoom) {
  if (S.sel && S.sel.kind === "node" && S.layers.nodes[S.sel.id]) {
    const n = S.net.nodes.find((x) => x.id === S.sel.id);
    S.layers.nodes[S.sel.id].setStyle({ color: nodeStroke(n), weight: n && n.kind === "outfall" ? 2 : 1 });
  }
  S.sel = { kind, id };
  if (kind === "cell") {
    $("#sel-label").textContent = `2D cell ${id}` + (S.surf.label ? ` · mesh of ${S.surf.label}` : "");
    S.surf.layer && S.surf.layer.redraw();
    activateTab("ts"); drawSeries(); return;
  }
  const info = kind === "node" ? S.net.nodes.find((n) => n.id === id) : S.net.links.find((l) => l.id === id);
  $("#sel-label").textContent = `${kind} ${id}` + (info ? ` · ${info.kind}` + (kind === "node" ? ` · invert ${fmt(info.invert)}${info.max_depth ? ` · rim ${fmt(info.invert + info.max_depth)}` : ""}` : ` · ${info.from} → ${info.to}${info.length ? ` · ${fmt(info.length)} ${S.net.length_unit}` : ""}${info.shape ? ` · ${info.shape} ${fmt(info.height)}` : ""}`) : "");
  const layer = kind === "node" ? S.layers.nodes[id] : S.layers.links[id];
  if (layer && zoom) {
    if (kind === "node") S.map.setView(layer.getLatLng(), Math.max(S.map.getZoom(), S.proj ? 18 : S.map.getZoom() + 2));
    else S.map.fitBounds(layer.getBounds().pad(0.6));
  }
  if (kind === "node" && layer) layer.setStyle({ color: C.sel, weight: 3 });
  refreshMap();
  activateTab("ts");
  drawSeries();
  renderTable();
}

async function drawSeries() {
  const el = $("#ts-plot");
  if (!S.sel) {
    emptyPlot(el, "Click a node or link on the map, or a row in the A vs B table, to plot it here");
    return;
  }
  if (S.sel.kind === "cell") return drawCellSeries();
  const { kind, id } = S.sel;
  const v = kind === "node" ? S.nodeVar : S.linkVar;
  const ids = [...new Set([...S.plot, S.A, S.B].filter(Boolean))];
  if (!ids.length) return;
  const r = await api("/api/series?" + qs({ model: S.model, kind, id, var: v, runs: ids.join(",") }));
  const traces = [];
  const by = {};
  for (const s of r.series) {
    by[s.run] = s;
    if (!S.plot.has(s.run) || !s.values) continue;
    const run = runById(s.run);
    traces.push({ x: s.times.map((t) => t / 3600), y: s.values, name: runName(run) + (s.run === S.A ? " (A)" : s.run === S.B ? " (B)" : ""), mode: "lines", line: { color: runColor(run), width: 2, dash: s.run === S.A ? "solid" : undefined }, hovertemplate: "%{y:.4g}<extra>%{fullData.name}</extra>" });
  }
  const shapes = [];
  const t = S.times[S.ti];
  if (t !== undefined) shapes.push({ type: "line", x0: t / 3600, x1: t / 3600, yref: "paper", y0: 0, y1: 1, line: { color: C.cursor, width: 1, dash: "dot" } });
  const layout = {
    margin: { l: 60, r: 10, t: 24, b: 36 }, showlegend: true, legend: { orientation: "h", y: 1.12 },
    hovermode: "x unified", shapes,
    xaxis: { title: { text: "hours after start", font: { size: 11 } }, anchor: "y2" },
    yaxis: { title: { text: `${kind === "node" ? NODE_VARS[v] : LINK_VARS[v]} (${unitOf(kind, v)})`, font: { size: 11 } }, domain: [0.36, 1], zeroline: false },
  };
  // B - A on its own axis below (never a second y-scale on the same plot).
  const a = by[S.A], b = by[S.B];
  if (a && b && a.values && b.values) {
    const bt = b.times, bv = b.values;
    const interp = (tt) => {
      if (tt < bt[0] - 1e-6 || tt > bt[bt.length - 1] + 1e-6) return null;
      let j = bt.findIndex((x) => x >= tt - 1e-6);
      if (j <= 0) return bv[0];
      const w = (tt - bt[j - 1]) / (bt[j] - bt[j - 1]);
      return bv[j - 1] === null || bv[j] === null ? null : bv[j - 1] * (1 - w) + bv[j] * w;
    };
    const d = a.times.map((tt, i) => { const y = interp(tt); return y === null || a.values[i] === null ? null : y - a.values[i]; });
    traces.push({ x: a.times.map((tt) => tt / 3600), y: d, name: "B − A", xaxis: "x", yaxis: "y2", mode: "lines", line: { color: C.diffLine, width: 1.5 }, showlegend: false, hovertemplate: "B − A %{y:.4g}<extra></extra>" });
    layout.yaxis2 = { title: { text: "B − A", font: { size: 11 } }, domain: [0, 0.28], zeroline: true };
  } else {
    layout.yaxis.domain = [0, 1];
    layout.xaxis.anchor = "y";
  }
  plotReact(el, traces, layout, { responsive: true, displaylogo: false });
}

// ---------------------------------------------------------------- profile
function profilePick(id) {
  if (!$("#pf-from").value || ($("#pf-from").value && $("#pf-to").value)) { $("#pf-from").value = id; $("#pf-to").value = ""; toast(`Profile from ${id}: shift-click the end node`); }
  else { $("#pf-to").value = id; buildProfile(); }
}

function buildProfile() {
  const from = $("#pf-from").value.trim(), to = $("#pf-to").value.trim();
  if (!from || !to) return;
  // Shortest path by length over links in either direction (Dijkstra; networks are sparse).
  const adj = {};
  const nodes = Object.fromEntries(S.net.nodes.map((n) => [n.id, n]));
  const len = (lk) => lk.length || (nodes[lk.from].x !== null ? Math.hypot(nodes[lk.from].x - nodes[lk.to].x, nodes[lk.from].y - nodes[lk.to].y) : 1) || 1;
  for (const lk of S.net.links) {
    (adj[lk.from] = adj[lk.from] || []).push([lk.to, lk, len(lk)]);
    (adj[lk.to] = adj[lk.to] || []).push([lk.from, lk, len(lk)]);
  }
  const dist = { [from]: 0 }, prev = {}, done = new Set();
  const q = [[0, from]];
  while (q.length) {
    q.sort((x, y) => x[0] - y[0]);
    const [d, u] = q.shift();
    if (done.has(u)) continue;
    done.add(u);
    if (u === to) break;
    for (const [w, lk, l] of adj[u] || []) {
      if (dist[w] === undefined || d + l < dist[w]) { dist[w] = d + l; prev[w] = [u, lk]; q.push([d + l, w]); }
    }
  }
  if (dist[to] === undefined) { toast(`No path between ${from} and ${to}`); return; }
  const steps = [];
  for (let u = to; u !== from; u = prev[u][0]) steps.unshift({ node: u, up: prev[u][0], link: prev[u][1] });
  let ch = 0;
  const pts = [{ id: from, ch: 0 }];
  const segs = [];
  for (const s of steps) {
    const l = len(s.link);
    const fwd = s.link.from === s.up;
    segs.push({ link: s.link, ch0: ch, ch1: ch + l, inv0: fwd ? s.link.inv_up : s.link.inv_dn, inv1: fwd ? s.link.inv_dn : s.link.inv_up });
    ch += l;
    pts.push({ id: s.node, ch });
  }
  S.profile = { pts, segs, nodes };
  activateTab("profile");
  drawProfile();
}

async function drawProfile() {
  const el = $("#pf-plot");
  if (!S.profile) {
    emptyPlot(el, "Pick a start and end node, or shift-click two nodes on the map");
    return;
  }
  const { pts, segs, nodes } = S.profile;
  const traces = [];
  const xInv = [], yInv = [], xCrown = [], yCrown = [];
  for (const s of segs) {
    xInv.push(s.ch0, s.ch1, null); yInv.push(s.inv0, s.inv1, null);
    if (s.link.height) { xCrown.push(s.ch0, s.ch1, null); yCrown.push(s.inv0 + s.link.height, s.inv1 + s.link.height, null); }
  }
  const ground = pts.map((p) => { const n = nodes[p.id]; return n.max_depth ? n.invert + n.max_depth : null; });
  traces.push({ x: pts.map((p) => p.ch), y: ground, name: "Ground (rim)", mode: "lines+markers", line: { color: C.ground, width: 1.5 }, marker: { size: 4 }, connectgaps: true, hovertemplate: "rim %{y:.4g}<extra></extra>" });
  traces.push({ x: xCrown, y: yCrown, name: "Crown", mode: "lines", line: { color: C.crown, width: 1.5 }, hoverinfo: "skip" });
  traces.push({ x: xInv, y: yInv, name: "Invert", mode: "lines", line: { color: C.invert, width: 2 }, fill: "none", hoverinfo: "skip" });
  const runs = [...S.plot].filter((r) => runById(r));
  const t = S.times[S.ti];
  for (const id of runs) {
    const run = runById(id);
    try {
      const [now, peak] = await Promise.all([
        api("/api/frame?" + qs({ model: S.model, run: id, kind: "node", var: "head", t, how: "value" })),
        api("/api/frame?" + qs({ model: S.model, run: id, kind: "node", var: "head", how: "max" })),
      ]);
      const m = new Map(now.ids.map((k, i) => [k, now.values[i]]));
      const pk = new Map(peak.ids.map((k, i) => [k, peak.values[i]]));
      traces.push({ x: pts.map((p) => p.ch), y: pts.map((p) => m.get(p.id) ?? null), name: `HGL ${runName(run)}`, mode: "lines+markers", line: { color: runColor(run), width: 2 }, marker: { size: 5 }, text: pts.map((p) => p.id), hovertemplate: "%{text}: %{y:.4g}<extra>%{fullData.name}</extra>" });
      traces.push({ x: pts.map((p) => p.ch), y: pts.map((p) => pk.get(p.id) ?? null), name: `peak ${runName(run)}`, mode: "lines", line: { color: runColor(run), width: 1, dash: "dash" }, hovertemplate: "peak %{y:.4g}<extra>%{fullData.name}</extra>" });
    } catch (e) { /* run without head */ }
  }
  const L = S.net.length_unit;
  $("#pf-info").textContent = `${pts.length} nodes, ${fmt(pts[pts.length - 1].ch)} ${L} · HGL at t = ${t !== undefined ? hms(t) : "–"}, dashed = peak over the run`;
  plotReact(el, traces, {
    margin: { l: 60, r: 10, t: 10, b: 36 }, legend: { orientation: "v", x: 1.01, y: 1, font: { size: 11 } }, hovermode: "closest",
    xaxis: { title: { text: `distance (${L})`, font: { size: 11 } } },
    yaxis: { title: { text: `elevation (${L})`, font: { size: 11 } } },
  }, { responsive: true, displaylogo: false });
}

// ---------------------------------------------------------------- tabs, controls
function activateTab(name) {
  document.querySelectorAll(".tabs button[data-tab]").forEach((b) => b.classList.toggle("on", b.dataset.tab === name));
  document.querySelectorAll(".tab").forEach((t) => t.classList.toggle("on", t.id === "tab-" + name));
  window.dispatchEvent(new Event("resize"));
}

function segment(sel, onPick) {
  $(sel).addEventListener("click", (e) => {
    const b = e.target.closest("button"); if (!b) return;
    $(sel).querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b));
    onPick(b.dataset.v);
  });
}

async function pollJob(jid) {
  const j = await api("/api/jobs/" + jid);
  const done = j.done.map((d) => `${d.label}: ${d.status}${d.message ? " (" + d.message + ")" : ""}`).join(" · ");
  $("#job").textContent = j.status === "done" ? `Finished. ${done}` : `Running ${j.current || "…"} ${done ? "· " + done : ""}`;
  if (j.done.length !== (pollJob.seen || 0)) { pollJob.seen = j.done.length; await loadRuns(true); }
  if (j.status !== "done") setTimeout(() => pollJob(jid), 800);
  else { $("#run-btn").disabled = false; pollJob.seen = 0; }
}

function wire() {
  $("#model-select").addEventListener("change", (e) => e.target.value && openModel(e.target.value));
  $("#add-btn").addEventListener("click", async () => {
    const p = $("#add-path").value.trim().replace(/^"|"$/g, "");
    if (!p) return;
    try { const r = await api("/api/models", { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify({ path: p }) }); $("#add-path").value = ""; await loadModels(r.key); }
    catch (e) { toast(e.message); }
  });
  $("#upload").addEventListener("change", async (e) => {
    const f = e.target.files[0]; if (!f) return;
    try { const r = await api("/api/models/upload?" + qs({ name: f.name }), { method: "POST", body: await f.arrayBuffer() }); await loadModels(r.key); toast("Uploaded. Files the model names by relative path must sit beside it; adding by path avoids that."); }
    catch (err) { toast(err.message); }
    e.target.value = "";
  });
  $("#remove-model").addEventListener("click", async () => {
    if (!S.model) return;
    await api(`/api/models/${S.model}`, { method: "DELETE" });
    localStorage.removeItem("qaqc.model");
    location.reload();
  });
  $("#epsg-btn").addEventListener("click", async () => {
    if (!S.model) return;
    await api(`/api/models/${S.model}`, { method: "PATCH", headers: { "content-type": "application/json" }, body: JSON.stringify({ epsg: $("#epsg").value.trim() || null }) });
    S.models = await api("/api/models");
    await openModel(S.model);
  });
  $("#run-btn").addEventListener("click", async () => {
    if (!S.model) { toast("Add a model first"); return; }
    const engines = [...document.querySelectorAll("#engine-boxes input:checked")].map((i) => i.value);
    try {
      const r = await api(`/api/models/${S.model}/run`, { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify({ engines, inundate_args: $("#ind-args").value.trim() }) });
      $("#run-btn").disabled = true;
      pollJob.seen = 0;
      pollJob(r.job);
    } catch (e) { toast(e.message); }
  });
  $("#runs-table").addEventListener("click", async (e) => {
    const t = e.target;
    if (t.dataset.plot) { t.checked ? S.plot.add(t.dataset.plot) : S.plot.delete(t.dataset.plot); drawSeries(); drawProfile(); }
    else if (t.dataset.a) { S.A = t.dataset.a; renderRuns(); await runsChanged(); }
    else if (t.dataset.b) { S.B = t.dataset.b; renderRuns(); await runsChanged(); }
    else if (t.dataset.log) { $("#log").textContent = await api(`/api/runs/${S.model}/${t.dataset.log}/log`); activateTab("log"); }
    else if (t.dataset.del) {
      await api(`/api/runs/${S.model}/${t.dataset.del}`, { method: "DELETE" });
      S.plot.delete(t.dataset.del);
      await loadRuns(false);
    }
  });
  segment("#show-seg", async (v) => { S.show = v; await computeScales(); refreshMap(); });
  segment("#when-seg", (v) => { S.when = v; refreshMap(); });
  segment("#tbl-kind", (v) => { S.tblKind = v; renderTable(); });
  $("#surf-field").addEventListener("change", async (e) => { S.surf.field = e.target.value; await computeSurfaceScale(); refreshMap(); });
  $("#surf-dry").addEventListener("change", (e) => { S.surf.dry = Math.max(0, +e.target.value || 0); S.surf.layer && S.surf.layer.redraw(); drawLegend(); });
  $("#engine-boxes").addEventListener("change", (e) => { if (e.target.dataset) e.target.dataset.touched = "1"; });
  $("#cpl-btn").addEventListener("click", async () => {
    await api(`/api/models/${S.model}`, { method: "PATCH", headers: { "content-type": "application/json" }, body: JSON.stringify({ origin_x: $("#org-x").value.trim(), origin_y: $("#org-y").value.trim(), metres_per_unit: $("#mpu").value.trim() }) });
    S.models = await api("/api/models");
    toast("Saved. New Inundate runs use this transform for the surface.");
    await openModel(S.model);
  });
  $("#node-var").addEventListener("change", async (e) => { S.nodeVar = e.target.value; await loadCompare(); await computeScales(); refreshMap(); drawSeries(); });
  $("#link-var").addEventListener("change", async (e) => { S.linkVar = e.target.value; await loadCompare(); await computeScales(); refreshMap(); drawSeries(); });
  $("#time").addEventListener("input", (e) => { S.ti = +e.target.value; updateTimeLabel(); refreshMap(); throttledPlots(); });
  $("#play").addEventListener("click", () => {
    if (S.playing) { clearInterval(S.playing); S.playing = null; $("#play").textContent = "▶"; $("#play").setAttribute("aria-label", "Play"); return; }
    $("#play").textContent = "❚❚"; $("#play").setAttribute("aria-label", "Pause");
    S.playing = setInterval(() => {
      if (!S.times.length) return;
      if (S.frameBusy) return; // wait for the map to catch up
      S.ti = (S.ti + Math.max(1, Math.round(S.times.length / 300))) % S.times.length;
      $("#time").value = S.ti; updateTimeLabel(); refreshMap(); throttledPlots();
    }, 120);
  });
  document.querySelectorAll(".tabs button[data-tab]").forEach((b) => b.addEventListener("click", () => activateTab(b.dataset.tab)));
  $("#cmp-table thead").addEventListener("click", (e) => {
    const k = e.target.closest("th")?.dataset.k; if (!k) return;
    S.sort = { key: k, dir: S.sort.key === k ? -S.sort.dir : (k === "id" || k === "nse" ? 1 : -1) };
    renderTable();
  });
  $("#cmp-table tbody").addEventListener("click", (e) => { const tr = e.target.closest("tr"); if (tr && tr.dataset.id) { select(S.tblKind, tr.dataset.id, true); activateTab("table"); } });
  $("#tbl-filter").addEventListener("input", renderTable);
  $("#find").addEventListener("change", (e) => {
    const v = e.target.value; const [kind, ...rest] = v.split(":"); const id = rest.join(":");
    if ((kind === "node" || kind === "link") && id) select(kind, id, true);
    else if (S.layers.nodes[v]) select("node", v, true);
    else if (S.layers.links[v]) select("link", v, true);
    e.target.value = "";
  });
  $("#pf-go").addEventListener("click", buildProfile);
  $("#theme-btn").addEventListener("click", () => setTheme(document.documentElement.dataset.theme === "dark" ? "light" : "dark", true));
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", (e) => { if (!localStorage.getItem("qaqc.theme")) setTheme(e.matches ? "dark" : "light", false); });
  themeButton();
}

function themeButton() {
  const dark = document.documentElement.dataset.theme === "dark";
  $("#theme-btn").setAttribute("aria-label", dark ? "Switch to light theme" : "Switch to dark theme");
  $("#theme-btn").innerHTML = dark
    ? '<svg width="18" height="18" viewBox="0 0 24 24" stroke-width="2" aria-hidden="true"><circle cx="12" cy="12" r="4.5"/><path d="M12 2v2.5M12 19.5V22M2 12h2.5M19.5 12H22M4.9 4.9l1.8 1.8M17.3 17.3l1.8 1.8M4.9 19.1l1.8-1.8M17.3 6.7l1.8-1.8"/></svg>'
    : '<svg width="18" height="18" viewBox="0 0 24 24" stroke-width="2" aria-hidden="true"><path d="M21 13A9 9 0 1 1 11 3a7 7 0 0 0 10 10z"/></svg>';
}

// Switch theme and repaint everything drawn with theme colours (map, legend, runs, plots).
async function setTheme(t, remember) {
  document.documentElement.dataset.theme = t;
  if (remember) localStorage.setItem("qaqc.theme", t);
  readTheme();
  themeButton();
  document.querySelectorAll("#engine-boxes .swatch[data-engine]").forEach((sw) => (sw.style.background = ENGINE_COLORS[sw.dataset.engine] || ""));
  if (!S.net) return;
  for (const l of S.layers.casing || []) l.setStyle({ color: C.casing });
  for (const l of S.layers.deco || []) l.setStyle({ color: l.options.role === "extent" ? C.extent : C.polygon });
  for (const [id, m] of Object.entries(S.layers.nodes)) m.setStyle({ color: nodeStroke(S.net.nodes.find((n) => n.id === id)) });
  if (S.sel && S.sel.kind === "node" && S.layers.nodes[S.sel.id]) S.layers.nodes[S.sel.id].setStyle({ color: C.sel, weight: 3 });
  renderRuns();
  await refreshMap();
  drawSeries();
  drawProfile();
}

let plotTimer = null;
function throttledPlots() {
  if (plotTimer) return;
  plotTimer = setTimeout(() => {
    plotTimer = null;
    const el = $("#ts-plot");
    const t = S.times[S.ti];
    if (el.layout && t !== undefined) Plotly.relayout(el, { "shapes[0].x0": t / 3600, "shapes[0].x1": t / 3600 });
    if ($("#tab-profile").classList.contains("on")) drawProfile();
  }, 250);
}

init().catch((e) => toast("Failed to start: " + e.message, 10000));


// ---------------------------------------------------------------- 2D surface
// A canvas layer that fills each mesh face by its value. Faces are batched by colour so a
// 30,000-cell mesh redraws in a few milliseconds.
const SurfaceLayer = L.Layer.extend({
  onAdd(map) {
    this._map = map;
    if (!map.getPane("surface")) { const p = map.createPane("surface"); p.style.zIndex = 350; p.style.pointerEvents = "none"; }
    this._c = L.DomUtil.create("canvas", "surface-canvas", map.getPane("surface"));
    map.on("moveend zoomend resize", this.redraw, this);
    map.on("zoomstart", this._hide, this);
    this.redraw();
  },
  onRemove(map) { map.off("moveend zoomend resize", this.redraw, this); map.off("zoomstart", this._hide, this); this._c.remove(); },
  _hide() { this._c.style.display = "none"; },
  redraw() {
    const map = this._map; if (!map) return;
    const c = this._c, size = map.getSize(), dpr = window.devicePixelRatio || 1;
    c.style.display = "";
    L.DomUtil.setPosition(c, map.containerPointToLayerPoint([0, 0]));
    c.width = size.x * dpr; c.height = size.y * dpr; c.style.width = size.x + "px"; c.style.height = size.y + "px";
    const ctx = c.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, size.x, size.y);
    const m = S.surf.mesh, v = S.surf.values, sc = S.surf.scale;
    this.px = null;
    if (!m || !v || !sc || S.surf.field === "none") return;
    const n = m.nNodes, px = new Float32Array(n), py = new Float32Array(n);
    for (let i = 0; i < n; i++) { const p = map.latLngToContainerPoint(m.ll[i]); px[i] = p.x; py[i] = p.y; }
    this.px = px; this.py = py;
    const ramp = sc.div ? DIV : SEQ, buckets = ramp.map(() => []);
    const dry = S.surf.field === "depth" && !sc.div ? S.surf.dry : -Infinity;
    for (let f = 0; f < m.nFaces; f++) {
      const val = v[f];
      if (!Number.isFinite(val) || (sc.div ? Math.abs(val) < 1e-4 : val < dry)) continue;
      const k = colorIndex(val, sc, ramp.length);
      buckets[k].push(f);
    }
    ctx.globalAlpha = 0.72;
    for (let k = 0; k < ramp.length; k++) {
      if (!buckets[k].length) continue;
      ctx.fillStyle = ramp[k]; ctx.beginPath();
      for (const f of buckets[k]) {
        const b = f * 4; ctx.moveTo(px[m.faces[b]], py[m.faces[b]]);
        for (let j = 1; j < 4; j++) { const q = m.faces[b + j]; if (q >= 0) ctx.lineTo(px[q], py[q]); }
        ctx.closePath();
      }
      ctx.fill();
    }
    ctx.globalAlpha = 1;
    if (S.sel && S.sel.kind === "cell" && S.sel.id < m.nFaces) {
      const b = S.sel.id * 4; ctx.strokeStyle = C.sel; ctx.lineWidth = 2.5; ctx.beginPath();
      ctx.moveTo(px[m.faces[b]], py[m.faces[b]]);
      for (let j = 1; j < 4; j++) { const q = m.faces[b + j]; if (q >= 0) ctx.lineTo(px[q], py[q]); }
      ctx.closePath(); ctx.stroke();
    }
  },
});

function colorIndex(v, sc, n) {
  let f = sc.div ? (sc.max > 0 ? (v / sc.max + 1) / 2 : 0.5) : (sc.max > sc.min ? (v - sc.min) / (sc.max - sc.min) : 0);
  f = Math.max(0, Math.min(1, f));
  return Math.min(n - 1, Math.floor(f * n));
}

// Which run's surface the map shows: the shown run, or B with A as reference for B - A.
function surfaceRuns() {
  const has = (id) => { const r = runById(id); return r && r.surface ? r : null; };
  if (S.show === "diff") {
    const a = has(S.A), b = has(S.B);
    if (a && b && a.surface.faces === b.surface.faces) return { run: S.B, ref: S.A };
    return null;
  }
  return has(S[S.show]) ? { run: S[S.show], ref: null } : null;
}

async function loadMesh(run) {
  if (S.surf.meshRun === run && S.surf.mesh) return S.surf.mesh;
  const buf = await (await fetch("/api/surface/mesh?" + qs({ model: S.model, run }))).arrayBuffer();
  const bytes = new Uint8Array(buf);
  const nl = bytes.indexOf(10);
  const head = JSON.parse(new TextDecoder().decode(bytes.subarray(0, nl)));
  let o = nl + 1;
  const nx = new Float64Array(buf, o, head.n_nodes); o += 8 * head.n_nodes;
  const ny = new Float64Array(buf, o, head.n_nodes); o += 8 * head.n_nodes;
  const faces = new Int32Array(buf, o, head.n_faces * 4);
  const ll2 = new Array(head.n_nodes);
  for (let i = 0; i < head.n_nodes; i++) ll2[i] = L.latLng(ll(nx[i], ny[i]));
  S.surf.mesh = { nNodes: head.n_nodes, nFaces: head.n_faces, nx, ny, faces, ll: ll2, times: head.times, fields: head.fields };
  S.surf.meshRun = run;
  return S.surf.mesh;
}

async function surfaceValues(run, ref, how, t) {
  const r = await fetch("/api/surface/frame?" + qs({ model: S.model, run, ref, field: S.surf.field, how, t }));
  if (!r.ok) return null;
  return new Float32Array(await r.arrayBuffer());
}

async function computeSurfaceScale() {
  S.surf.scale = null;
  const sr = surfaceRuns();
  S.surf.label = sr ? (sr.ref ? `${runName(runById(sr.run))} − ${runName(runById(sr.ref))}` : runName(runById(sr.run))) : "";
  if (S.surf.field === "none" || !sr) return;
  try {
    await loadMesh(sr.run);
    const peak = await surfaceValues(sr.run, sr.ref, "max", null);
    if (!peak) return;
    const vals = [];
    for (const x of peak) if (Number.isFinite(x) && (sr.ref || S.surf.field !== "depth" || x >= S.surf.dry)) vals.push(x);
    if (sr.ref) S.surf.scale = { div: true, max: percentile(vals, 0.98) || 1e-6 };
    else {
      const lo = S.surf.field === "head" ? Math.min(...vals.slice(0, 200000)) : 0;
      S.surf.scale = { div: false, min: Number.isFinite(lo) ? lo : 0, max: percentile(vals, 0.98) || 1e-6 };
    }
  } catch (e) { S.surf.scale = null; }
}

async function paintSurface() {
  if (!S.surf.layer) return;
  const sr = surfaceRuns();
  if (S.surf.field === "none" || !sr) { S.surf.values = null; S.surf.layer.redraw(); return; }
  if (S.surf.meshRun !== sr.run) await computeSurfaceScale();
  const how = S.when === "peak" ? "max" : "value";
  S.surf.values = await surfaceValues(sr.run, sr.ref, how, how === "value" ? S.times[S.ti] : null);
  S.surf.layer.redraw();
}

function pickCell(e) {
  const lay = S.surf.layer, m = S.surf.mesh;
  if (!lay || !lay.px || !m || S.surf.field === "none") return;
  const p = S.map.latLngToContainerPoint(e.latlng);
  // The face whose centroid (on screen) is nearest the click, within 40 px.
  let best = -1, bd = 1600;
  for (let f = 0; f < m.nFaces; f++) {
    let sx = 0, sy = 0, k = 0;
    for (let j = 0; j < 4; j++) { const q = m.faces[f * 4 + j]; if (q >= 0) { sx += lay.px[q]; sy += lay.py[q]; k++; } }
    const dx = sx / k - p.x, dy = sy / k - p.y, d = dx * dx + dy * dy;
    if (d < bd) { bd = d; best = f; }
  }
  if (best >= 0) select("cell", best);
}

async function drawCellSeries() {
  const el = $("#ts-plot");
  const face = S.sel.id, field = S.surf.field === "none" ? "depth" : S.surf.field;
  const nf = S.surf.mesh ? S.surf.mesh.nFaces : null;
  const ids = [...new Set([...S.plot, S.A, S.B].filter(Boolean))].filter((id) => { const r = runById(id); return r && r.surface && r.surface.faces === nf; });
  const traces = [];
  const by = {};
  for (const id of ids) {
    try {
      const r = await api("/api/surface/series?" + qs({ model: S.model, run: id, face, field }));
      by[id] = r;
      if (!S.plot.has(id)) continue;
      const run = runById(id);
      traces.push({ x: r.times.map((t) => t / 3600), y: r.values, name: runName(run) + (id === S.A ? " (A)" : id === S.B ? " (B)" : ""), mode: "lines+markers", marker: { size: 4 }, line: { color: runColor(run), width: 2 }, hovertemplate: "%{y:.4g}<extra>%{fullData.name}</extra>" });
    } catch (e) { /* run without that field */ }
  }
  const t = S.times[S.ti];
  const layout = {
    margin: { l: 60, r: 10, t: 24, b: 36 }, showlegend: true, legend: { orientation: "h", y: 1.12 }, hovermode: "x unified",
    shapes: t !== undefined ? [{ type: "line", x0: t / 3600, x1: t / 3600, yref: "paper", y0: 0, y1: 1, line: { color: C.cursor, width: 1, dash: "dot" } }] : [],
    xaxis: { title: { text: "hours after start", font: { size: 11 } }, anchor: "y" },
    yaxis: { title: { text: `2D cell ${face}: ${SURF_FIELDS[field]} (${SURF_UNITS[field]})`, font: { size: 11 } } },
  };
  if (!traces.length) layout.annotations = [{ text: "No ticked run has this mesh", showarrow: false, xref: "paper", yref: "paper", x: 0.5, y: 0.5 }];
  plotReact(el, traces, layout, { responsive: true, displaylogo: false });
}
