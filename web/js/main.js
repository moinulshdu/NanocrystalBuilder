// Nanocrystal Builder 2.0.2, web app: the interface. Models are built in a background worker
// (worker.js -> core.js), drawn by viewer.js, and every control lives in a floating panel.
import * as core from "./core.js";
import { CIFS, ELEMENTS, COMMON_OX } from "./data.js";
import { Viewer } from "./viewer.js";
import * as ex from "./exports.js";
import * as sc from "./scatter.js";
import { linePlot, imagePlot } from "./plot.js";
import { PAGES, ABOUT } from "./help.js";

const $ = (id) => document.getElementById(id);
const VERSION = "2.0.2";
const BUILTIN = Object.fromEntries(CIFS);
const LS = { get(k, d) { try { const v = localStorage.getItem(k); return v === null ? d : JSON.parse(v); } catch { return d; } }, set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); } catch { /* private mode */ } } };

// ------------------------------------------------------------------ settings and state
const SHAPES = [
  ["tetra", "Tetrahedron (exact, zinc blende)"], ["pcube", "Perovskite nanocube (ABX3)"], ["sphere", "Sphere"], ["cube", "Cube, {100} faces"],
  ["octa", "Octahedron, {111} faces"], ["cubo", "Cuboctahedron, {100} + {111}"], ["prism", "Hexagonal prism / rod"], ["platelet", "Nanoplatelet (monolayers)"],
  ["dotrod", "Dot-in-rod (core in a rod)"], ["wulff", "Wulff shape (surface energies)"], ["facets", "Custom facets (h k l distance)"],
  ["icosa", "Icosahedron (metals)"], ["deca", "Decahedron (metals)"], ["supercell", "Unit cells (bulk structure)"]];
const NUMS = {   // key: [label, default, min, max, step, unit]
  tetra: [["N", "Atoms per edge N", 9, 2, 40, 1], ["t", "Corner truncation t", 0, 0, 20, 1, "layers"], ["e", "Edge truncation e", 0, 0, 20, 1, "layers"]],
  pcube: [["n", "Octahedra per edge", 4, 1, 30, 1]],
  sphere: [["diameter", "Diameter", 2.8, 0.4, 15, 0.1, "nm"]], cube: [["edge", "Edge length", 2.5, 0.4, 12, 0.1, "nm"]],
  octa: [["edge", "Edge length", 3.5, 0.4, 15, 0.1, "nm"]], cubo: [["width", "Width between {100} faces", 3, 0.4, 12, 0.1, "nm"], ["ratio", "{111} / {100} distance", 1, 0.58, 1.73, 0.01, ""]],
  prism: [["diameter", "Width (flat to flat)", 2, 0.4, 12, 0.1, "nm"], ["length", "Length", 4, 0.4, 40, 0.1, "nm"]],
  platelet: [["ml", "Thickness", 4.5, 0.5, 20, 0.5, "ML"], ["lx", "Length", 6, 0.5, 40, 0.5, "nm"], ["ly", "Width", 6, 0.5, 40, 0.5, "nm"]],
  dotrod: [["diameter", "Rod width", 4, 0.8, 15, 0.1, "nm"], ["length", "Rod length", 12, 1, 40, 0.5, "nm"], ["core", "Core diameter", 3, 0.4, 15, 0.1, "nm"], ["pos", "Core position", 33, 0, 100, 1, "%"]],
  wulff: [["size", "Size", 3, 0.4, 15, 0.1, "nm"]], facets: [], icosa: [["shells", "Shells", 3, 1, 15, 1]], deca: [["n", "Atoms per edge", 5, 2, 30, 1]],
  supercell: [["na", "Cells along a", 2, 1, 12, 1], ["nb", "Cells along b", 2, 1, 12, 1], ["nc", "Cells along c", 2, 1, 12, 1]] };
const CUT = new Set(["sphere", "cube", "octa", "cubo", "prism", "platelet", "wulff", "facets"]);
const DEFAULTS = {
  struct: "CdSe_zinc_blende.cif", shape: "tetra", p: {}, extra: { tsep: false, tc: [0, 0, 0, 0], term: "", minnb: 4, pterm: "AX", outer: "", rod: "CdS_wurtzite_COD_9011663.cif",
    wulff: "1 1 1  1.00\n1 0 0  1.15\n1 1 0  1.25", facets: "1 1 1  12\n-1 -1 -1  9\n1 0 0  13", sym: true, fname: "custom", centre: 0, prune: 2, boundary: true, neighbours: true },
  adv: { shellMat: "", shellT: 2, scale: 100, dfrom: "", dto: "", dfrac: 0, dwhere: "all", seed: 1, stackOn: false, stack: "", capOn: false, capCat: "Cl", capAn: "H",
    sliceOn: false, slicePlane: "1 0 0", slicePos: 0, sliceMode: "half", sliceT: 4, cutHkl: "1 1 1", cutD: 5, cutSide: "beyond" },
  disp: { style: "ball", atomScale: 0.33, bondRadius: 0.09, persp: 0, polyAlpha: 0.75, polyMin: 4, showCell: true, showAxes: true, showScale: false, highlight: false, bondColor: "split", bg: "#ffffff", theme: "light", alpha: 0.74 },
  elColors: {}, elRadii: {}, polyEls: null, table: {}, views: [],
  scat: { plot: "gr", kind: "xray", source: 0, lam: 1.5406, qmin: 1, qmax: 25, uiso: 0.005, qdamp: 0, rmax: 30, partial: false, lorch: false, from: "model", t1: 10, t2: 90, fwhm: 0.1, size: 0, pol: true, logy: false, hkl: true, dist: 200, dsize: 400, res: 1, zpow: 1.7 },
  series: { tet: true, n1: 8, n2: 11, tmax: 3, emax: 0, unequal: false, sph: true, d1: 2, d2: 3.6, dd: 0.4, more: false, mshape: "cube", v1: "", f1: 2, t1: 4, s1: 0.5, v2on: false, v2: "", f2: 4, t2: 10, s2: 2, adv: false },
};
const S = deepMerge(structuredClone(DEFAULTS), LS.get("ncb2_settings", {}));
let userCifs = LS.get("ncb2_user", {}), hidden = LS.get("ncb2_hidden", []);
let struct = null, structCache = new Map(), base = null, cluster = null, table = null, edits = [], modelOx = {}, modelOxSrc = "";
let selection = [], buildId = 0, latestShown = 0;
function deepMerge(a, b) { for (const [k, v] of Object.entries(b || {})) { if (v && typeof v === "object" && !Array.isArray(v) && a[k] && typeof a[k] === "object" && !Array.isArray(a[k])) deepMerge(a[k], v); else a[k] = v; } return a; }
const save = () => { LS.set("ncb2_settings", { ...S, edits: undefined }); };

// ------------------------------------------------------------------ worker
const worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
const pending = new Map();
let jobSeq = 0;
worker.onmessage = (ev) => { const m = ev.data, cb = pending.get(m.id); if (!cb) return; if (m.progress !== undefined) { cb.progress?.(m.progress); return; } pending.delete(m.id); m.ok ? cb.resolve(m) : cb.reject(new Error(m.error)); };
worker.onerror = (e) => toast("Background worker error: " + (e.message || e));
function ask(msg, progress) { const id = ++jobSeq; return new Promise((resolve, reject) => { pending.set(id, { resolve, reject, progress }); worker.postMessage({ ...msg, id }); }); }

// ------------------------------------------------------------------ structures
function allFiles() {
  const b = Object.keys(BUILTIN).filter((n) => !hidden.includes(n)).map((n) => [core.structLabel(n), n, false]);
  const u = Object.keys(userCifs).map((n) => [core.structLabel(n, true), n, true]);
  return b.concat(u).sort((x, y) => x[0].toLowerCase().localeCompare(y[0].toLowerCase()));
}
const cifText = (name) => BUILTIN[name] ?? userCifs[name];
function loadStruct(name) {
  if (!structCache.has(name)) structCache.set(name, core.readCif(cifText(name), name));
  return structCache.get(name);
}
function stackSeq() { return S.adv.stackOn && S.adv.stack ? S.adv.stack.toUpperCase().replace(/\s/g, "") : ""; }
function latStruct() { const seq = stackSeq(); if (!seq) return struct; try { return core.stackedStructure(struct, seq); } catch { return struct; } }

function selectStruct(name, rebuild = true) {
  if (!cifText(name)) name = "CdSe_zinc_blende.cif";
  try { struct = loadStruct(name); } catch (e) { toast("Cannot read this CIF: " + e.message); return; }
  if (S.struct !== name) edits = [];
  S.struct = name;
  for (const e of struct.elements) { if (!S.elColors[e]) S.elColors[e] = core.info(e)[1]; if (!S.elRadii[e]) S.elRadii[e] = core.info(e)[2]; }
  const roles = core.perovskiteRoles(struct);
  if (S.polyEls === null || !S.polyEls.some((e) => struct.elements.includes(e))) S.polyEls = defaultPolyEls();
  if (S.shape === "tetra" && !struct.zincblende()) S.shape = roles ? "pcube" : struct.system === "hexagonal" ? "prism" : "sphere";
  if (S.shape === "pcube" && !roles) S.shape = struct.zincblende() ? "tetra" : "sphere";
  if ((S.shape === "icosa" || S.shape === "deca") && struct.elements.length !== 1) S.shape = "sphere";
  if (!struct.elements.includes(S.extra.term)) S.extra.term = struct.elements[0];
  const cats = struct.elements.filter((e) => !core.isAnion(e, struct.oxidation));
  if (!struct.elements.includes(S.extra.outer)) S.extra.outer = (cats[0] || struct.elements[0]);
  if (!struct.elements.includes(S.adv.dfrom)) S.adv.dfrom = struct.elements[0];
  if (S.extra.centre >= struct.sites.length) S.extra.centre = 0;
  if (rebuild) requestBuild(true);
  refreshPanel();
}
function defaultPolyEls() {
  const r = core.perovskiteRoles(struct);
  if (r) return [r[1]];
  const cats = struct.elements.filter((e) => !core.isAnion(e, struct.oxidation));
  return cats.length && cats.length < struct.elements.length ? [cats[0]] : [struct.elements[0]];
}

// ------------------------------------------------------------------ building
function shapeParams(shape = S.shape, withAdv = true) {
  const p = {}, x = S.extra;
  for (const [k, , d] of NUMS[shape]) p[k] = +(S.p[shape]?.[k] ?? d);
  if (shape === "tetra") { p.t = x.tsep ? x.tc.map(Number) : p.t; p.term = x.term; p.min_nb = +x.minnb; }
  if (shape === "pcube") p.pterm = x.pterm;
  if (shape === "platelet") p.outer = x.outer;
  if (shape === "wulff") p.wulff = x.wulff;
  if (shape === "facets") { p.facets = x.facets; p.symmetry = x.sym; p.name = (x.fname || "custom").replace(/[^A-Za-z0-9.-]/g, "") || "custom"; }
  if (shape === "supercell") { p.boundary = x.boundary; p.neighbours = x.neighbours; }
  if (CUT.has(shape)) { p.centre = +x.centre; p.prune = +x.prune; }
  if (shape === "dotrod") p.prune = 2;
  if (withAdv && shape !== "supercell") Object.assign(p, advParams(shape));
  if (shape === "supercell" && Math.abs(S.adv.scale - 100) > 1e-9) p.scale = +S.adv.scale;
  return p;
}
function advParams(shape) {
  const a = S.adv, out = {};
  if (a.shellMat && +a.shellT > 0 && shape !== "dotrod") out.shell = +a.shellT;
  if (Math.abs(a.scale - 100) > 1e-9) out.scale = +a.scale;
  if (+a.dfrac > 0 && a.dto) out.dope = { from: a.dfrom, to: core.cleanSymbol(a.dto), frac: Math.min(+a.dfrac, 100) / 100, where: a.dwhere, seed: +a.seed || 1 };
  if (a.capOn && (a.capCat || a.capAn)) out.caps = { cation: a.capCat ? core.cleanSymbol(a.capCat) : "", anion: a.capAn ? core.cleanSymbol(a.capAn) : "" };
  return out;
}
let buildTimer = null;
function requestBuild(now = false) { clearTimeout(buildTimer); buildTimer = setTimeout(doBuild, now ? 0 : 140); }
async function doBuild() {
  if (!struct) return;
  const id = ++buildId, shape = S.shape, p = shapeParams();
  let otherName = "";
  if (shape === "dotrod") otherName = S.extra.rod; else if (p.shell) otherName = S.adv.shellMat;
  if (otherName && !cifText(otherName)) otherName = "";
  status("Building…");
  try {
    const m = await ask({ job: "build", cif: cifText(S.struct), name: S.struct, otherCif: otherName ? cifText(otherName) : "", otherName, stack: stackSeq(), shape, p, table: S.table });
    if (id !== buildId) return;
    const d = m.cluster; window.NCB_lastTimes = d.ms;
    const c = new core.Cluster(d.els, [], d.tag, d.cellLines, d.note, d.real);
    c.xyz = Array.from({ length: d.els.length }, (_, i) => [d.xyz[3 * i], d.xyz[3 * i + 1], d.xyz[3 * i + 2]]);
    Object.assign(c, { shell: d.shell, cap: d.cap, box: d.box, origin: d.origin, bondText: d.bondText, pairs: d.pairs, coord: d.coord, _longest: [c.realEls.length, d.longest] });
    table = new core.BondTable(d.table.user).setContext(d.table.elements, d.table.oxidation);
    modelOx = d.ox; modelOxSrc = d.oxSrc; base = c;
    showEdited(true);
    status("");
  } catch (e) {
    if (id !== buildId) return;
    status("Not built: " + e.message.split("\n")[0]);
    if (openPanel === "shape") { const mi = $("modelinfo"); if (mi) mi.textContent = "Not built.\n\n" + e.message; }
  }
}
function normalOf(hkl) { return core.hklNormal(latStruct(), hkl); }
function showEdited(fit = false) {
  if (!base) return;
  let c = base;
  if (edits.length) {
    try { const [cc, missing] = core.applyEdits(base, edits, normalOf, table); c = cc; if (missing) { edits = edits.filter((e) => e.type !== "atoms"); toast("Atoms deleted by hand were restored: the model changed."); return showEdited(fit); } }
    catch (e) { toast(e.message); edits.pop(); return showEdited(fit); }
  }
  cluster = c; selection = [];
  for (const e of c.elements) { if (!S.elColors[e]) S.elColors[e] = core.info(e)[1]; if (!S.elRadii[e]) S.elRadii[e] = core.info(e)[2]; }
  const first = !viewer.data;
  viewer.setModel(viewData(c), fit && (first || fitNext));
  fitNext = false;
  if (first) defaultView();
  applySlice(); updateTop(); updateMeasure();
  if (openPanel === "shape") { const mi = $("modelinfo"); if (mi) mi.textContent = `File name:\n${c.filename()}\n\n${c.stats(modelOx, modelOxSrc)}`; }
  if (openPanel === "advanced") { const el = $("editlabel"); if (el) el.textContent = editText(); }
  if (openPanel === "scatter") scatterChanged(true);
  save();
}
let fitNext = true;
function viewData(c) {
  const n = c.els.length, xyz = new Float64Array(n * 3);
  c.xyz.forEach((q, i) => xyz.set(q, 3 * i));
  const colors = {}, radii = {};
  for (const e of c.elements) { colors[e] = S.elColors[e] || core.info(e)[1]; radii[e] = +(S.elRadii[e] || core.info(e)[2]); }
  return { els: c.els, xyz, real: c.real, pairs: c.pairs, coord: c.coord, cellLines: c.cellLines, colors, radii };
}
function applySlice() {
  if (!cluster) return;
  const a = S.adv;
  if (!a.sliceOn) { viewer.setHidden(null); return; }
  let nv; try { nv = normalOf(core.parseHkl(a.slicePlane)); } catch (e) { status(e.message); return; }
  const mask = cluster.xyz.map((q) => { const d = core.dot(q, nv) - a.slicePos; return a.sliceMode === "half" ? d > 1e-3 : Math.abs(d) > a.sliceT / 2; });
  viewer.setHidden(mask);
}

// ------------------------------------------------------------------ viewer, top bar, measuring
const viewer = new Viewer($("view"), onPick, onViewChange);
function applyDisplay() {
  const d = S.disp;
  document.body.className = d.theme === "dark" ? "dark" : "light";
  document.documentElement.style.setProperty("--alpha", d.alpha);
  document.documentElement.style.setProperty("--bg", d.bg);
  document.querySelector('meta[name="theme-color"]').content = d.theme === "dark" ? "#181c24" : "#eef1f5";
  viewer.perspective = +d.persp;
  viewer.setOptions({ style: d.style, atomScale: +d.atomScale, bondRadius: +d.bondRadius, polyAlpha: +d.polyAlpha, polyMin: +d.polyMin, showCell: d.showCell,
    highlight: d.highlight, bondColor: d.bondColor, bg: d.bg, polyEls: S.polyEls || [] });
  if (cluster) viewer.setModel(viewData(cluster), false);
  applySlice();
  $("axes").classList.toggle("hidden", !d.showAxes);
  onViewChange();
}
function defaultView() { viewer.setAngles(35, 15); viewer.fit(); }
function onViewChange() {
  // axes a, b, c and the scale bar follow the view
  const L = latStruct()?.lattice, R = viewer.viewMatrix(), svg = $("axes");
  if (L && S.disp.showAxes && base && base.tag && !/^(icosa|deca)/.test(base.tag)) {
    const cols = ["#d72828", "#1e963c", "#2850dc"], names = ["a", "b", "c"], items = [];
    L.forEach((v, k) => { const u = core.unit(v), s = [0, 1, 2].map((r) => core.dot(R[r], u)); items.push([s[2], s, names[k], cols[k]]); });
    items.sort((p, q) => p[0] - q[0]);
    svg.innerHTML = items.map(([, s, n, c]) => `<line x1="0" y1="0" x2="${s[0] * 22}" y2="${-s[1] * 22}" stroke="${c}" stroke-width="2.4" stroke-linecap="round"/><text x="${s[0] * 30}" y="${-s[1] * 30 + 4}" fill="${c}" text-anchor="middle">${n}</text>`).join("");
    svg.classList.remove("hidden");
  } else svg.classList.add("hidden");
  const sb = $("scalebar");
  if (S.disp.showScale && cluster) {
    const ppa = viewer.pixelsPerA(), w = innerWidth, cands = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50];
    const nm = cands.filter((v) => v * 10 * ppa <= w * 0.28).pop() || 0.1;
    $("scaleline").style.width = `${nm * 10 * ppa}px`; $("scaletext").textContent = `${nm} nm${viewer.perspective > 0.01 ? " (at centre)" : ""}`;
    sb.classList.remove("hidden");
  } else sb.classList.add("hidden");
  if (selection.length) updateMeasure(true);
}
function status(t) { $("status").textContent = t; }
function updateTop() { if (!cluster) return; $("formula").textContent = cluster.formula(); $("atomcount").textContent = `${cluster.realEls.length} atoms`; }
function onPick(i, how) {
  if (i === -2) return;
  if (i < 0) { selection = []; }
  else if (selection.includes(i)) selection = selection.filter((x) => x !== i);
  else selection = how.long || how.shift || selection.length < 4 || deleteMode ? [...selection, i] : [i];
  viewer.setSelection(selection);
  updateMeasure();
}
let deleteMode = false;
function updateMeasure() {
  const m = $("measure"), chip = $("selchip"), c = cluster;
  if (!c || !selection.length) { m.classList.add("hidden"); chip.classList.add("hidden"); return; }
  const P = selection.map((i) => c.xyz[i]), deg = (x) => (x * 180) / Math.PI;
  let txt = "";
  if (selection.length === 1) { const i = selection[0], q = P[0]; txt = `${c.els[i]} #${i + 1}  (${q.map((v) => v.toFixed(3)).join(", ")}) Å · ${c.coord[i]} bonds · ${core.norm(q).toFixed(2)} Å from centre`; }
  else if (selection.length === 2) txt = `${c.els[selection[0]]}–${c.els[selection[1]]} distance: ${core.norm(core.sub(P[0], P[1])).toFixed(3)} Å`;
  else if (selection.length === 3) { const a = core.unit(core.sub(P[0], P[1])), b = core.unit(core.sub(P[2], P[1])); txt = `Angle ${selection.map((i) => c.els[i]).join("–")}: ${deg(Math.acos(Math.max(-1, Math.min(1, core.dot(a, b))))).toFixed(2)}°`; }
  else if (selection.length === 4) { const b1 = core.sub(P[1], P[0]), b2 = core.sub(P[2], P[1]), b3 = core.sub(P[3], P[2]), n1 = core.cross(b1, b2), n2 = core.cross(b2, b3), m1 = core.cross(n1, core.unit(b2)); txt = `Torsion angle: ${deg(Math.atan2(core.dot(m1, n2), core.dot(n1, n2))).toFixed(2)}°`; }
  else txt = `${selection.length} atoms selected`;
  m.textContent = txt; m.classList.remove("hidden");
  $("seltext").textContent = `${selection.length} selected`; chip.classList.remove("hidden");
}
function deleteSelected() {
  if (!cluster || !selection.length) return;
  edits.push({ type: "atoms", keys: selection.map((i) => cluster.xyz[i]) });
  selection = []; showEdited(false); toast("Deleted. Undo is in Advanced › Delete atoms.");
}
$("seldel").onclick = deleteSelected;
$("selclear").onclick = () => onPick(-1, {});
document.addEventListener("keydown", (e) => {
  if (e.target.matches("input, textarea, select")) return;
  if (e.key === "Delete" || e.key === "Backspace") deleteSelected();
  else if (e.key === "Escape") { onPick(-1, {}); }
  else if ((e.ctrlKey || e.metaKey) && e.key === "z") { edits.pop(); showEdited(); }
  else if (e.key === "f") viewer.fit();
});
document.querySelectorAll("#viewbtns button[data-view]").forEach((b) => b.onclick = () => {
  const v = b.dataset.view, L = latStruct()?.lattice;
  if (v === "fit") viewer.fit(); else if (v === "default") defaultView();
  else if (L) viewer.lookAlong(L["abc".indexOf(v)]);
});
// directions [u v w] and planes (h k l), as in the desktop app; plain numbers mean a plane
const VIEWS = ["[111]", "[110]", "[100]", "(100)", "(010)", "(001)", "(110)", "(101)", "(011)", "(111)", "a*", "b*", "c*"];
function viewDir(text) {
  const t = String(text).trim(), L = latStruct()?.lattice;
  if (!L) throw new Error("Build a model first.");
  const star = /^([abc])\*$/i.exec(t);
  if (star) return normalOf([0, 1, 2].map((k) => (k === "abc".indexOf(star[1].toLowerCase()) ? 1 : 0)));
  const n = core.parseHkl(t.replace(/[\[\]()]/g, " "));
  if (t.startsWith("[")) return core.add(core.add(core.mul(L[0], n[0]), core.mul(L[1], n[1])), core.mul(L[2], n[2]));
  return normalOf(n);
}
function viewName(text) {
  const t = String(text).trim();
  if (/^[abc]\*$/i.test(t)) return t.toLowerCase();
  const n = core.parseHkl(t.replace(/[\[\]()]/g, " ")), inner = n.some((v) => Math.abs(v) > 9 || !Number.isInteger(v)) ? n.join(" ") : n.join("");
  return t.startsWith("[") ? `[${inner}]` : `(${inner})`;
}
function fillViews() {
  const sel = $("viewsel"); sel.textContent = "";
  sel.append(h("option", { value: "" }, "More ▾"));
  const own = (S.views || []).filter((v) => !VIEWS.includes(v));
  const groups = [["Directions", VIEWS.filter((v) => v.startsWith("["))], ["Planes", VIEWS.filter((v) => v.startsWith("("))], ["Reciprocal axes", VIEWS.filter((v) => v.endsWith("*"))], ["Your own", own]];
  for (const [label, list] of groups) if (list.length) { const g = h("optgroup", { label }); for (const v of list) g.append(h("option", { value: v }, v)); sel.append(g); }
  sel.append(h("option", { value: "own" }, "Type your own…"));
  if (own.length) sel.append(h("option", { value: "clear" }, "Forget my own entries"));
}
function lookAt(text) {
  try {
    viewer.lookAlong(viewDir(text));
    const name = viewName(text);
    if (!VIEWS.includes(name) && !(S.views || []).includes(name)) { S.views = [...(S.views || []), name].slice(-12); save(); fillViews(); }
    return true;
  } catch (e) { toast(e.message); return false; }
}
$("viewsel").onchange = () => {
  const sel = $("viewsel"), v = sel.value; sel.value = "";
  if (v === "own") { $("viewown").classList.remove("hidden"); sel.classList.add("hidden"); $("viewtxt").focus(); }
  else if (v === "clear") { S.views = []; save(); fillViews(); }
  else if (v) lookAt(v);
};
const closeOwn = () => { $("viewown").classList.add("hidden"); $("viewsel").classList.remove("hidden"); };
$("viewgo").onclick = () => { if (lookAt($("viewtxt").value)) closeOwn(); };
$("viewtxt").addEventListener("keydown", (e) => { if (e.key === "Enter") $("viewgo").click(); else if (e.key === "Escape") closeOwn(); });
fillViews();

// ------------------------------------------------------------------ small widgets
function h(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) { if (k === "class") e.className = v; else if (k.startsWith("on")) e.addEventListener(k.slice(2), v); else if (k === "html") e.innerHTML = v; else if (v !== undefined && v !== null && v !== false) e.setAttribute(k, v === true ? "" : v); }
  for (const k of kids.flat()) if (k !== null && k !== undefined && k !== false) e.append(k instanceof Node ? k : document.createTextNode(k));
  return e;
}
const sec = (t) => h("div", { class: "sec" }, t);
const note = (t) => h("div", { class: "note" }, t);
const row = (label, ...ctl) => h("div", { class: "row" }, h("label", {}, label), ...ctl);
function stepper(obj, key, min, max, step, onchange, unit = "") {
  const inp = h("input", { type: "text", inputmode: "decimal", value: obj[key] });
  const set = (v) => { v = Math.min(max, Math.max(min, +(+v).toFixed(6))); if (!Number.isFinite(v)) return; obj[key] = v; inp.value = v; onchange(); };
  inp.addEventListener("change", () => set(inp.value));
  inp.addEventListener("keydown", (e) => { if (e.key === "Enter") inp.blur(); });
  return [h("span", { class: "step" }, h("button", { onclick: () => set(+obj[key] - step), "aria-label": "less" }, "−"), inp, h("button", { onclick: () => set(+obj[key] + step), "aria-label": "more" }, "+")), unit ? h("span", { class: "unit" }, unit) : null];
}
function slider(obj, key, min, max, step, oninput, digits = 2, peekable = true) {
  const val = h("span", { class: "val" }, (+obj[key]).toFixed(digits));
  const r = h("input", { type: "range", min, max, step, value: obj[key] });
  const paint = () => r.style.setProperty("--p", `${((r.value - min) / (max - min)) * 100}%`);
  paint();
  let raf = 0;
  r.addEventListener("input", () => { obj[key] = +r.value; val.textContent = (+r.value).toFixed(digits); paint(); cancelAnimationFrame(raf); raf = requestAnimationFrame(oninput); });
  const peek = (on) => { const p = $("panel"), rw = r.closest(".row"); p.classList.toggle("peek", on); rw?.classList.toggle("active", on); rw?.parentElement?.classList.toggle("peekkeep", on); };
  // the see-through slider changes the panel itself, so the panel stays in full view while it moves
  if (peekable) r.addEventListener("pointerdown", () => peek(true));
  for (const ev of ["pointerup", "pointercancel", "change", "blur"]) r.addEventListener(ev, () => { peek(false); save(); });
  return [r, val];
}
function toggle(obj, key, onchange) { const i = h("input", { type: "checkbox" }); i.checked = !!obj[key]; i.onchange = () => { obj[key] = i.checked; onchange(); }; return h("label", { class: "switch" }, i, h("span")); }
function select(obj, key, options, onchange, attrs = {}) {
  const s = h("select", attrs); for (const [v, t] of options) s.append(h("option", { value: v }, t));
  s.value = String(obj[key]); if (s.selectedIndex < 0 && options.length) { s.selectedIndex = 0; obj[key] = options[0][0]; }
  s.onchange = () => { obj[key] = typeof obj[key] === "number" ? +s.value : s.value; onchange(); }; return s;
}
function text(obj, key, onchange, attrs = {}) { const i = h("input", { type: "text", value: obj[key] ?? "", ...attrs }); i.addEventListener("change", () => { obj[key] = i.value; onchange(); }); i.addEventListener("keydown", (e) => { if (e.key === "Enter") i.blur(); }); return i; }
function toast(t, ms = 2600) { const e = $("toast"); e.textContent = t; e.classList.remove("hidden"); clearTimeout(toast.t); toast.t = setTimeout(() => e.classList.add("hidden"), ms); }
const SANDBOX = (() => { try { return window.self !== window.top; } catch { return true; } })();
function download(name, data, type = "text/plain") {
  if (SANDBOX) toast("Downloads may be blocked in this preview; they work in the published web app.", 4000); const blob = data instanceof Blob ? data : new Blob([data], { type }); const a = h("a", { href: URL.createObjectURL(blob), download: name }); document.body.append(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 2000); }
const rebuildNow = () => { save(); requestBuild(); };

// ------------------------------------------------------------------ the floating panel
let openPanel = null;
const TITLES = { structure: "Structure", shape: "Shape", display: "Display", advanced: "Advanced", series: "Series", scatter: "Scattering and PDF", save: "Save and Share", help: "Help" };
function setPanel(name) {
  openPanel = openPanel === name ? null : name;
  document.querySelectorAll("#dock button").forEach((b) => b.classList.toggle("on", b.dataset.panel === openPanel));
  $("panel").classList.toggle("hidden", !openPanel);
  refreshPanel();
  setTimeout(placeModel, 260);
}
document.querySelectorAll("#dock button").forEach((b) => (b.onclick = () => setPanel(b.dataset.panel)));
$("pmin").onclick = () => setPanel(openPanel);
(function sheetDrag() {
  const p = $("panel"), hd = $("phandle"); let y0 = null, h0 = 0;
  hd.addEventListener("pointerdown", (e) => { hd.setPointerCapture(e.pointerId); y0 = e.clientY; h0 = p.getBoundingClientRect().height; p.style.transition = "none"; });
  hd.addEventListener("pointermove", (e) => { if (y0 === null) return; p.style.height = `${Math.max(60, h0 + (y0 - e.clientY))}px`; });
  hd.addEventListener("pointerup", (e) => {
    if (y0 === null) return; const hh = h0 + (y0 - e.clientY), vh = innerHeight; y0 = null; p.style.transition = ""; p.style.height = "";
    p.classList.remove("full", "small");
    if (hh < vh * 0.14) setPanel(openPanel); else if (hh < vh * 0.36) p.classList.add("small"); else if (hh > vh * 0.66) p.classList.add("full");
    setTimeout(placeModel, 250);
  });
})();
function placeModel() {
  // the model is centred in the area the panel leaves free (bottom sheet: above it; side card: beside it)
  const p = $("panel"), dock = $("dock").getBoundingClientRect();
  let dx = 0, dy = 0, sc = 1;
  const top = 50;                                              // the top bar
  if (openPanel) {
    const r = p.getBoundingClientRect();
    if (r.width < innerWidth * 0.7) { dx = r.right / 2; sc = Math.min(1, (innerWidth - r.right) / innerWidth + 0.15); }
    else { dy = (r.top + top - innerHeight) / 2; sc = Math.min(1, (r.top - top) / Math.min(innerWidth, innerHeight)); }
  } else if (dock.width > dock.height) { dy = -(innerHeight - dock.top) / 2 + top / 2; sc = Math.min(1, (dock.top - top) / Math.min(innerWidth, innerHeight)); }
  viewer.setOffset(dx, dy, Math.max(0.3, sc));
}
new ResizeObserver(placeModel).observe($("panel"));
addEventListener("resize", placeModel);
function refreshPanel() {
  placeModel();
  if (!openPanel) return;
  $("ptitle").textContent = TITLES[openPanel];
  const body = $("pbody"), top = body.scrollTop; body.innerHTML = "";
  ({ structure: panelStructure, shape: panelShape, display: panelDisplay, advanced: panelAdvanced, series: panelSeries, scatter: panelScatter, save: panelSave, help: panelHelp })[openPanel](body);
  body.scrollTop = top;
}

// ---- Structure
function panelStructure(b) {
  const list = h("div", { class: "list" });
  for (const [label, name] of allFiles()) list.append(h("div", { class: name === S.struct ? "on" : "", onclick: () => selectStruct(name) }, label));
  b.append(list);
  b.append(h("div", { class: "btns" },
    h("button", { class: "btn", onclick: addCif }, "Add CIF…"),
    h("button", { class: "btn", onclick: removeStruct }, "Remove"),
    hidden.length ? h("button", { class: "btn", onclick: () => { hidden = []; LS.set("ncb2_hidden", hidden); refreshPanel(); } }, "Restore built-in") : null,
    h("button", { class: "btn", onclick: () => { S.shape = "supercell"; S.p.supercell = { na: 1, nb: 1, nc: 1 }; fitNext = true; rebuildNow(); } }, "Show unit cell")));
  b.append(note("Remove only takes a file off this list. Your own CIF files stay on this device and are never uploaded."));
  b.append(sec("What the file says"));
  if (struct) {
    b.append(h("pre", { class: "info" }, struct.summary(core.tableFor(struct, S.table))));
    if (struct.citation) b.append(h("p", { class: "note" }, "Source: " + struct.citation));
    if (struct.codId) { const url = core.codUrl(struct.codId); b.append(h("p", { class: "note" }, `Crystallography Open Database entry ${struct.codId}. To cite this structure, use this link: `, h("a", { href: url, target: "_blank", rel: "noopener" }, url))); }
  }
  b.append(sec("New structure from a prototype"));
  protoForm(b);
}
function addCif() {
  const fi = $("fileinput"); fi.accept = ".cif,text/plain,chemical/x-cif"; fi.value = "";
  fi.onchange = async () => {
    const f = fi.files[0]; if (!f) return;
    const txt = await f.text();
    try { core.readCif(txt, f.name); } catch (e) { toast("Cannot read this CIF: " + e.message, 5000); return; }
    userCifs[f.name] = txt; LS.set("ncb2_user", userCifs); structCache.delete(f.name); fitNext = true; selectStruct(f.name);
  };
  fi.click();
}
function removeStruct() {
  const files = allFiles(); if (files.length <= 1) return toast("The list must keep at least one structure.");
  const name = S.struct;
  if (removeStruct.armed !== name) { removeStruct.armed = name; toast("Tap Remove again to take it off the list."); setTimeout(() => (removeStruct.armed = null), 4000); return; }
  removeStruct.armed = null;
  if (BUILTIN[name]) { hidden.push(name); LS.set("ncb2_hidden", hidden); } else { delete userCifs[name]; LS.set("ncb2_user", userCifs); }
  selectStruct(allFiles()[0][1]);
}
const PROTO = { fcc: ["fcc metal", ["Metal"]], bcc: ["bcc metal", ["Metal"]], hcp: ["hcp metal", ["Metal"]], diamond: ["Diamond", ["Element"]], zb: ["Zinc blende", ["Cation", "Anion"]],
  wz: ["Wurtzite", ["Cation", "Anion"]], rs: ["Rock salt", ["Cation", "Anion"]], cscl: ["CsCl type", ["Cation", "Anion"]], fluorite: ["Fluorite (AX2)", ["Cation", "Anion"]], perovskite: ["Cubic perovskite (ABX3)", ["A cation", "B cation", "Anion"]] };
const proto = { kind: "zb", e0: "Cd", e1: "Se", e2: "Br", a: 6.077, c: 7.01, u: 0.375 };
function protoForm(b) {
  const box = h("div");
  const draw = () => {
    box.innerHTML = "";
    const [, roles] = PROTO[proto.kind];
    box.append(row("Prototype", select(proto, "kind", Object.entries(PROTO).map(([k, v]) => [k, v[0]]), draw)));
    roles.forEach((r, k) => box.append(row(r, text(proto, "e" + k, () => {}, { size: 4 }))));
    box.append(row("a", ...stepper(proto, "a", 1, 30, 0.01, () => {}, "Å")));
    if (proto.kind === "wz" || proto.kind === "hcp") box.append(row("c", ...stepper(proto, "c", 1, 40, 0.01, () => {}, "Å")));
    if (proto.kind === "wz") box.append(row("u (anion z)", ...stepper(proto, "u", 0.3, 0.45, 0.001, () => {})));
    box.append(h("div", { class: "btns" }, h("button", { class: "btn primary", onclick: makeProto }, "Make and open")));
    box.append(note("Type lattice constants from a paper or handbook. The new structure is added to the list as your own file."));
  };
  draw(); b.append(box);
}
function makeProto() {
  const k = proto.kind, roles = PROTO[k][1], els = roles.map((_, i) => core.cleanSymbol(proto["e" + i]));
  if (els.some((e) => !ELEMENTS[e])) return toast("Check the element symbols.");
  const a = +proto.a, c = +proto.c, u = +proto.u, hexa = k === "wz" || k === "hcp";
  const fcc = ["x,y,z", "x,y+1/2,z+1/2", "x+1/2,y,z+1/2", "x+1/2,y+1/2,z"];
  const sites = { fcc: [[0, [0, 0, 0]]], bcc: [[0, [0, 0, 0]]], hcp: [[0, [1 / 3, 2 / 3, 0.25]]], diamond: [[0, [0, 0, 0]], [0, [0.25, 0.25, 0.25]]], zb: [[0, [0, 0, 0]], [1, [0.25, 0.25, 0.25]]],
    wz: [[0, [1 / 3, 2 / 3, 0]], [1, [1 / 3, 2 / 3, u]]], rs: [[0, [0, 0, 0]], [1, [0.5, 0, 0]]], cscl: [[0, [0, 0, 0]], [1, [0.5, 0.5, 0.5]]], fluorite: [[0, [0, 0, 0]], [1, [0.25, 0.25, 0.25]]],
    perovskite: [[0, [0, 0, 0]], [1, [0.5, 0.5, 0.5]], [2, [0.5, 0.5, 0]]] }[k];
  // all atoms of the conventional cell, P1 (simple and always correct)
  const cent = { fcc: fcc, bcc: ["x,y,z", "x+1/2,y+1/2,z+1/2"], diamond: fcc, zb: fcc, rs: fcc, fluorite: fcc }[k];
  const pts = [];
  const add1 = (el, f) => { const g = f.map((v) => ((v % 1) + 1) % 1); if (!pts.some(([e2, q]) => e2 === el && q.every((v, i) => Math.min(Math.abs(v - g[i]), 1 - Math.abs(v - g[i])) < 1e-4))) pts.push([el, g]); };
  for (const [ei, f] of sites) {
    let list = [f];
    if (k === "fluorite" && ei === 1) list = [[0.25, 0.25, 0.25], [0.75, 0.75, 0.75], [0.25, 0.75, 0.75], [0.75, 0.25, 0.25], [0.75, 0.25, 0.75], [0.25, 0.75, 0.25], [0.75, 0.75, 0.25], [0.25, 0.25, 0.75]];
    if (k === "perovskite" && ei === 2) list = [[0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]];
    if (k === "hcp") list = [[1 / 3, 2 / 3, 0.25], [2 / 3, 1 / 3, 0.75]];
    if (k === "wz") list = [f, [2 / 3, 1 / 3, f[2] + 0.5]];
    for (const g of list) for (const t of cent || ["x,y,z"]) { const sh = core.parseSymop(t)[1]; add1(els[ei], g.map((v, i) => v + sh[i])); }
  }
  const name = `${els.join("")}_${k}_${a}.cif`;
  const lines = [`# Made with Nanocrystal Builder (web) from the ${PROTO[k][0]} prototype. Check the lattice constants against the literature.`,
    `data_${els.join("")}_${k}`, `_chemical_name_common '${els.join("")} ${PROTO[k][0]}'`, `_cell_length_a ${a}`, `_cell_length_b ${a}`, `_cell_length_c ${hexa ? c : a}`,
    "_cell_angle_alpha 90", "_cell_angle_beta 90", `_cell_angle_gamma ${hexa ? 120 : 90}`, "_space_group_name_H-M_alt 'P 1'", "loop_", "_space_group_symop_operation_xyz", "'x, y, z'",
    "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy",
    ...pts.map(([e, f], i) => `${e}${i + 1} ${e} ${f.map((v) => v.toFixed(6)).join(" ")} 1`)];
  userCifs[name] = lines.join("\n") + "\n"; LS.set("ncb2_user", userCifs); structCache.delete(name); fitNext = true; selectStruct(name);
  toast("Made " + core.structLabel(name));
}

// ---- Shape
function panelShape(b) {
  const avail = SHAPES.filter(([k]) => !(k === "tetra" && !struct.zincblende()) && !(k === "pcube" && !core.perovskiteRoles(struct)) && !((k === "icosa" || k === "deca") && struct.elements.length !== 1));
  b.append(row("Shape", select(S, "shape", avail, () => { fitNext = true; rebuildNow(); refreshPanel(); }, { style: "max-width:70%" })));
  const sh = S.shape, P = (S.p[sh] = S.p[sh] || {}), x = S.extra;
  for (const [k, label, d, mn, mx, st, unit] of NUMS[sh]) {
    if (sh === "tetra" && k === "t" && x.tsep) continue;
    if (P[k] === undefined) P[k] = d;
    b.append(row(label, ...stepper(P, k, mn, mx, st, rebuildNow, unit)));
  }
  if (sh === "tetra") {
    b.append(row("Truncate each corner separately", toggle(x, "tsep", () => { rebuildNow(); refreshPanel(); })));
    if (x.tsep) x.tc.forEach((_, i) => b.append(row(`  corner t${i + 1}`, ...stepper(x.tc, i, 0, 20, 1, rebuildNow, "layers"))));
    b.append(row("Surface atoms", select(x, "term", struct.elements.map((e) => [e, e]), rebuildNow)));
    b.append(row("Inner atoms need", select(x, "minnb", [[4, "4 bonds (as in the script)"], [3, "3 bonds"], [2, "2 bonds"], [1, "1 bond"]], rebuildNow)));
    const a = struct.cell[0], N = +(P.N ?? 9);
    b.append(note(`Edge of the untruncated tetrahedron: ${(((N - 1) * a) / Math.SQRT2 / 10).toFixed(2)} nm between corner atoms.`));
  }
  if (sh === "pcube") { const [A, B, X] = core.perovskiteRoles(struct); b.append(row("Surface layer", select(x, "pterm", [["AX", `${A}${X} surface (AX)`], ["BX2", `${B}${X}2 surface (BX2)`]], rebuildNow))); }
  if (sh === "platelet") { b.append(row("Outer layers", select(x, "outer", struct.elements.map((e) => [e, e]), rebuildNow))); b.append(note(`Layers counted along ${struct.system === "cubic" ? "[001]" : "c"}; one monolayer = ${core.layerSpacing(struct).toFixed(3)} Å. A half number puts the chosen element on both faces.`)); }
  if (sh === "dotrod") { b.append(row("Rod material", select(x, "rod", allFiles().filter(([, n]) => n !== S.struct).map(([l, n]) => [n, l]), rebuildNow))); b.append(note("The core is the structure picked on the Structure panel; the particle sits on the rod's lattice. 0 % = core at one end, 50 % = middle.")); }
  if (sh === "wulff" || sh === "facets") {
    const ta = h("textarea", { rows: 4 }); ta.value = sh === "wulff" ? x.wulff : x.facets;
    ta.onchange = () => { if (sh === "wulff") x.wulff = ta.value; else x.facets = ta.value; rebuildNow(); };
    b.append(note(sh === "wulff" ? "One family per line: h k l surface energy (only ratios matter)." : "One facet per line: h k l distance from the centre (Å)."), ta);
    if (sh === "facets") { b.append(row("Add symmetry-equivalent facets", toggle(x, "sym", rebuildNow))); b.append(row("Name for the file", text(x, "fname", rebuildNow, { size: 10 }))); }
  }
  if (sh === "supercell") { b.append(row("Atoms on the far cell faces", toggle(x, "boundary", rebuildNow))); b.append(row("Bonded atoms just outside", toggle(x, "neighbours", rebuildNow))); }
  if (CUT.has(sh)) {
    b.append(sec("Cut from the bulk crystal"));
    b.append(row("Centre on", select(x, "centre", struct.sites.map((s, i) => [i, `${s[1]} atom (${s[0]})`]), rebuildNow)));
    b.append(row("Remove atoms with fewer than", ...stepper(x, "prune", 0, 4, 1, rebuildNow, "bonds")));
  }
  b.append(sec("Bonds"));
  bondTable(b);
  b.append(sec("This model"));
  b.append(h("pre", { class: "info", id: "modelinfo" }, cluster ? `File name:\n${cluster.filename()}\n\n${cluster.stats(modelOx, modelOxSrc)}` : ""));
  b.append(h("div", { class: "btns" }, h("button", { class: "btn primary", onclick: () => downloadModel(".xyz") }, "Save XYZ"), h("button", { class: "btn", onclick: showAnalysis }, "Analyse model")));
  b.append(h("pre", { class: "info", id: "analysis" }));
}
function bondTable(b) {
  const els = [...new Set([...(struct?.elements || []), ...(cluster?.elements || [])])], t = core.tableFor(struct, S.table).setContext(els, { ...modelOx, ...struct.oxidation });
  const box = h("div");
  els.forEach((a, i) => els.slice(i).forEach((c) => {
    const [on, lo, hi] = t.rule(a, c), r = { on, lo, hi };
    const upd = () => { S.table[`${a < c ? a : c}-${a < c ? c : a}`] = [r.on, +r.lo, +r.hi]; rebuildNow(); };
    box.append(h("div", { class: "row" }, h("label", {}, `${a}–${c}`), toggle(r, "on", upd), h("span", { class: "unit" }, "≤"), ...stepper(r, "hi", 0.5, 8, 0.05, upd, "Å")));
  }));
  b.append(box, h("div", { class: "btns" }, h("button", { class: "btn", onclick: () => { S.table = {}; rebuildNow(); refreshPanel(); } }, "Default bond rules")));
  b.append(note("Default: cation–anion pairs only, up to 1.25 × the sum of the covalent radii. Bonds never move atoms."));
}
function showAnalysis() {
  if (!cluster) return;
  const c = cluster, real = c.real.map((r, i) => (r ? i : -1)).filter((i) => i >= 0), n = real.length, els = real.map((i) => c.els[i]);
  const ctr = [0, 1, 2].map((k) => real.reduce((s, i) => s + c.xyz[i][k], 0) / n), rg = Math.sqrt(real.reduce((s, i) => s + core.norm(core.sub(c.xyz[i], ctr)) ** 2, 0) / n);
  const L = [`${c.formula()}   (${n} atoms)`, "", "Size", `  Longest atom-to-atom distance: ${(c.longest() / 10).toFixed(2)} nm`, `  Radius of gyration: ${(rg / 10).toFixed(3)} nm`];
  const st = latStruct();
  if (!c.cap.some(Boolean)) L.push(`  Diameter of a sphere with the same volume: ${(((6 * n * st.volume) / st.els.length / Math.PI) ** (1 / 3) / 10).toFixed(2)} nm`);
  const ref = {}; const [rep] = st.bondReport(table);
  st.sites.forEach((s, k) => { const m = /CN (\d+)/.exec(rep[k] || ""); if (m) ref[s[1]] = Math.max(ref[s[1]] || 0, +m[1]); });
  L.push("", "Surface (fewer bonds than in the bulk crystal)");
  let tot = 0, miss = 0;
  for (const e of [...new Set(els)]) {
    if (!ref[e]) continue;
    const idx = real.filter((i) => c.els[i] === e && !c.cap[i]), under = idx.filter((i) => c.coord[i] < ref[e]), m = under.reduce((s, i) => s + ref[e] - c.coord[i], 0);
    tot += under.length; miss += m;
    L.push(`  ${e.padEnd(3)} ${under.length} of ${idx.length} on the surface (${((100 * under.length) / Math.max(1, idx.length)).toFixed(1)} %), bulk CN ${ref[e]}, ${m} missing bonds`);
  }
  L.push(`  All: ${tot} surface atoms, ${miss} missing bonds`, "", "Bond lengths (Å)");
  const groups = new Map();
  for (let k = 0; k < c.pairs.length; k += 2) { const a = c.pairs[k], b = c.pairs[k + 1], key = [c.els[a], c.els[b]].sort().join("–"), d = core.norm(core.sub(c.xyz[a], c.xyz[b])); if (!groups.has(key)) groups.set(key, []); groups.get(key).push(d); }
  for (const [k, ds] of groups) L.push(`  ${k.padEnd(7)} ${ds.length} bonds   min ${Math.min(...ds).toFixed(3)}   mean ${(ds.reduce((s, v) => s + v, 0) / ds.length).toFixed(3)}   max ${Math.max(...ds).toFixed(3)}`);
  $("analysis").textContent = L.join("\n");
}

// ---- Display
function panelDisplay(b) {
  const d = S.disp, up = () => { applyDisplay(); save(); };
  b.append(row("Style", select(d, "style", [["ball", "Ball and stick"], ["space", "Space filling"], ["stick", "Sticks"], ["wire", "Wireframe"], ["poly", "Polyhedra"]], up)));
  const sl = h("div");
  sl.append(row("Atom size", ...slider(d, "atomScale", 0.1, 1, 0.01, up)), row("Bond thickness", ...slider(d, "bondRadius", 0.03, 0.3, 0.01, up)),
    row("Perspective", ...slider(d, "persp", 0, 1, 0.01, up)), row("Polyhedra opacity", ...slider(d, "polyAlpha", 0.2, 1, 0.01, up)));
  b.append(sl);
  const bc = { v: d.bondColor === "split" };
  b.append(row("Two-colour bonds", toggle(bc, "v", () => { d.bondColor = bc.v ? "split" : "grey"; up(); })));
  b.append(row("Unit-cell edges", toggle(d, "showCell", up)), row("Axes a b c", toggle(d, "showAxes", up)), row("Scale bar", toggle(d, "showScale", up)), row("Colour by number of bonds", toggle(d, "highlight", up)));
  b.append(sec("Polyhedra around"));
  const chips = h("div", { class: "chips" });
  for (const e of cluster?.elements || struct.elements) {
    const i = h("input", { type: "checkbox" }); i.checked = (S.polyEls || []).includes(e);
    i.onchange = () => { S.polyEls = i.checked ? [...new Set([...(S.polyEls || []), e])] : (S.polyEls || []).filter((x) => x !== e); if (i.checked) d.style = "poly"; up(); refreshPanel(); };
    chips.append(h("label", {}, i, e));
  }
  b.append(chips, row("Polyhedra need at least", ...stepper(d, "polyMin", 3, 8, 1, up, "ligands")));
  b.append(sec("Elements"));
  for (const e of cluster?.elements || struct.elements) {
    const col = S.elColors[e] || core.info(e)[1], ci = h("input", { type: "color", value: "#" + col.map((v) => Math.round(v).toString(16).padStart(2, "0")).join("") });
    ci.oninput = () => { const v = ci.value; S.elColors[e] = [1, 3, 5].map((k) => parseInt(v.slice(k, k + 2), 16)); up(); };
    const r = { v: S.elRadii[e] || core.info(e)[2] };
    b.append(h("div", { class: "elrow" }, h("b", {}, e), ci, h("span", { class: "note" }, "radius"), h("span", {}, ...stepper(r, "v", 0.2, 3, 0.05, () => { S.elRadii[e] = r.v; up(); }, "Å"))));
  }
  b.append(h("div", { class: "btns" }, h("button", { class: "btn", onclick: () => { S.elColors = {}; S.elRadii = {}; up(); refreshPanel(); } }, "Standard colours and sizes")));
  b.append(sec("Look"));
  b.append(row("Panels", select(d, "theme", [["light", "Light"], ["dark", "Dark"]], up)), row("See-through panels", ...slider(d, "alpha", 0.35, 0.95, 0.01, up, 2, false)));
  const bg = h("input", { type: "color", value: d.bg }); bg.oninput = () => { d.bg = bg.value; up(); };
  b.append(row("Background", bg));
  b.append(note("Colours, sizes and styles change only the picture, never the saved files."));
}

// ---- Advanced
function editText() { const n = edits.filter((e) => e.type === "atoms").reduce((s, e) => s + e.keys.length, 0), p = edits.filter((e) => e.type === "plane").length; return !edits.length ? "No atoms deleted." : `${n} atoms deleted by hand, ${p} plane cut(s).`; }
function panelAdvanced(b) {
  const a = S.adv, files = allFiles().filter(([, n]) => n !== S.struct);
  b.append(sec("Core / shell"));
  b.append(row("Shell material", select(a, "shellMat", [["", "None"], ...files.map(([l, n]) => [n, l])], rebuildNow, { style: "max-width:60%" })), row("Shell thickness", ...stepper(a, "shellT", 0, 20, ["tetra", "pcube"].includes(S.shape) ? 1 : 0.1, rebuildNow, ["tetra", "pcube"].includes(S.shape) ? "layers" : "nm")));
  b.append(note("The shell grows on every face of the shape, on the core's lattice (coherent). The shell's CIF gives only its elements."));
  b.append(sec("Slice through (view only)"));
  const sl = () => { applySlice(); save(); };
  b.append(row("Slice the model", toggle(a, "sliceOn", sl)), row("Plane h k l", text(a, "slicePlane", sl, { size: 7 })));
  const posBox = h("div"); posBox.append(row("Position from centre", ...slider(a, "slicePos", -60, 60, 0.5, sl, 1)), row("Slab thickness", ...slider(a, "sliceT", 0.5, 30, 0.5, sl, 1))); b.append(posBox);
  b.append(row("Show", select(a, "sliceMode", [["half", "Back half"], ["slab", "Thin slab"]], sl)));
  b.append(h("div", { class: "btns" }, h("button", { class: "btn", onclick: () => { try { viewer.lookAlong(normalOf(core.parseHkl(a.slicePlane))); } catch (e) { toast(e.message); } } }, "Look at the cut")));
  b.append(sec("Lattice"), row("Scale all distances to", ...stepper(a, "scale", 80, 120, 0.1, rebuildNow, "%")));
  b.append(sec("Doping / alloying"));
  b.append(row("Replace", select(a, "dfrom", (cluster?.elements || struct.elements).map((e) => [e, e]), rebuildNow)), row("by element", text(a, "dto", rebuildNow, { size: 4 })),
    row("Amount", ...stepper(a, "dfrac", 0, 100, 0.5, rebuildNow, "%")), row("Where", select(a, "dwhere", [["all", "Anywhere"], ["surface", "Surface only"], ["interior", "Inside only"], ["core", "Core only"], ["shell", "Shell only"]], rebuildNow)),
    row("Random seed", ...stepper(a, "seed", 1, 9999, 1, rebuildNow)));
  b.append(sec("Stacking faults and polytypes"));
  b.append(row("Use a stacking sequence", toggle(a, "stackOn", () => { fitNext = true; rebuildNow(); })));
  const pre = { v: "" };
  b.append(row("Preset", select(pre, "v", core.PRESETS.map(([n, s]) => [s, n]), () => { a.stack = pre.v; a.stackOn = !!pre.v; rebuildNow(); refreshPanel(); })));
  b.append(row("Sequence", text(a, "stack", () => { a.stackOn = true; rebuildNow(); }, { size: 14 })));
  b.append(note("Double layers along [111] (zinc blende) or c (wurtzite): ABC = zinc blende, AB = wurtzite. The sequence repeats; ideal tetrahedra."));
  b.append(sec("Capping atoms"));
  b.append(row("Cap every dangling bond", toggle(a, "capOn", rebuildNow)), row("On cations", text(a, "capCat", rebuildNow, { size: 4 })), row("On anions", text(a, "capAn", rebuildNow, { size: 4 })));
  b.append(sec("Delete atoms (changes the saved model)"));
  b.append(note("Tap atoms to select them (or long-press), then press Delete in the bar at the top. Plane cuts remove everything beyond or behind a plane."));
  b.append(row("Plane h k l", text(a, "cutHkl", () => {}, { size: 7 })), row("Distance from centre", ...stepper(a, "cutD", -200, 200, 0.5, () => {}, "Å")),
    row("Remove atoms", select(a, "cutSide", [["beyond", "beyond the plane"], ["behind", "behind it"]], () => {})));
  b.append(h("div", { class: "btns" },
    h("button", { class: "btn primary", onclick: () => { try { edits.push({ type: "plane", hkl: core.parseHkl(a.cutHkl), d: +a.cutD, side: a.cutSide }); showEdited(); } catch (e) { toast(e.message); } } }, "Cut"),
    h("button", { class: "btn", onclick: () => { edits.pop(); showEdited(); } }, "Undo"),
    h("button", { class: "btn", onclick: () => { edits = []; showEdited(); } }, "Restore all")));
  b.append(h("div", { class: "note", id: "editlabel" }, editText()));
  b.append(h("div", { class: "btns" }, h("button", { class: "btn", onclick: () => { Object.assign(S.adv, structuredClone(DEFAULTS.adv)); edits = []; rebuildNow(); refreshPanel(); } }, "Clear all modifications")));
}

// ---- Series
const SERIES_VARY = { cube: [["edge", "Edge length (nm)"]], octa: [["edge", "Edge length (nm)"]], cubo: [["width", "Width (nm)"], ["ratio", "{111}/{100} distance"]],
  prism: [["diameter", "Width (nm)"], ["length", "Length (nm)"]], platelet: [["ml", "Thickness (ML)"], ["lx", "Length (nm)"], ["ly", "Width (nm)"]], wulff: [["size", "Size (nm)"]],
  pcube: [["n", "Octahedra per edge"]], dotrod: [["core", "Core diameter (nm)"], ["length", "Rod length (nm)"], ["diameter", "Rod width (nm)"], ["pos", "Core position (%)"]],
  icosa: [["shells", "Shells"]], deca: [["n", "Atoms per edge"]] };
function vals(a, b, s, whole) { const out = []; if (!(s > 0) || b < a) return [a]; for (let k = 0; k <= Math.round((b - a) / s + 1e-9); k++) out.push(whole ? Math.round(a + k * s) : +(a + k * s).toFixed(4)); return out; }
function seriesJobs() {
  const s = S.series, jobs = [];
  if (s.tet && struct.zincblende()) for (let N = s.n1; N <= s.n2; N++) {
    const top = Math.min(s.tmax, core.tetraValidRange(N));
    const ts = []; if (s.unequal) { for (let a = top; a >= 0; a--) for (let b = a; b >= 0; b--) for (let c = b; c >= 0; c--) for (let d = c; d >= 0; d--) ts.push([a, b, c, d]); } else for (let t = 0; t <= top; t++) ts.push(t);
    for (const t of ts) for (let e = 0; e <= s.emax; e++) jobs.push(["tetra", { N, t, e, term: S.extra.term, min_nb: +S.extra.minnb }]);
  }
  if (s.sph) for (const d of vals(+s.d1, +s.d2, +s.dd)) jobs.push(["sphere", { diameter: d, centre: 0, prune: +S.extra.prune }]);
  if (s.more && SERIES_VARY[s.mshape]) {
    const basep = shapeParams(s.mshape, false), opts = SERIES_VARY[s.mshape], whole = (k) => ["n", "shells"].includes(k);
    const v1 = opts.find((o) => o[0] === s.v1) || opts[0], v2 = opts.find((o) => o[0] === s.v2) || opts[Math.min(1, opts.length - 1)];
    for (const x of vals(+s.f1, +s.t1, +s.s1, whole(v1[0]))) for (const y of s.v2on && v2[0] !== v1[0] ? vals(+s.f2, +s.t2, +s.s2, whole(v2[0])) : [null]) {
      const p = { ...basep, [v1[0]]: x }; if (y !== null) p[v2[0]] = y; jobs.push([s.mshape, p]);
    }
  }
  return s.adv ? jobs.map(([k, p]) => [k, { ...p, ...advParams(k) }]) : jobs;
}
function panelSeries(b) {
  const s = S.series, cnt = h("div", { class: "note", style: "font-weight:600" }), upd = () => { save(); cnt.textContent = `${seriesJobs().length} models with these settings (up to 200 per download)`; };
  b.append(note("Write many models at once: one .xyz per model and models_summary.csv, in one zip file."));
  b.append(sec("Tetrahedra (zinc blende)"), row("Include", toggle(s, "tet", upd)), row("Atoms per edge N from", ...stepper(s, "n1", 2, 40, 1, upd)), row("to", ...stepper(s, "n2", 2, 40, 1, upd)),
    row("Corner truncation 0 to", ...stepper(s, "tmax", 0, 20, 1, upd)), row("Edge truncation 0 to", ...stepper(s, "emax", 0, 20, 1, upd)), row("Corners truncated differently too", toggle(s, "unequal", upd)));
  b.append(sec("Spheres"), row("Include", toggle(s, "sph", upd)), row("Diameter from", ...stepper(s, "d1", 0.4, 15, 0.1, upd, "nm")), row("to", ...stepper(s, "d2", 0.4, 15, 0.1, upd, "nm")), row("step", ...stepper(s, "dd", 0.05, 5, 0.05, upd, "nm")));
  b.append(sec("More shapes"), row("Include", toggle(s, "more", upd)));
  const opts = SERIES_VARY[s.mshape] || [];
  b.append(row("Shape", select(s, "mshape", SHAPES.filter(([k]) => SERIES_VARY[k]), () => { s.v1 = ""; s.v2 = ""; upd(); refreshPanel(); })));
  if (opts.length) {
    if (!opts.some((o) => o[0] === s.v1)) s.v1 = opts[0][0];
    b.append(row("Vary", select(s, "v1", opts, upd)), row("from", ...stepper(s, "f1", 0, 100, 0.1, upd)), row("to", ...stepper(s, "t1", 0, 100, 0.1, upd)), row("step", ...stepper(s, "s1", 0.01, 50, 0.1, upd)));
    if (opts.length > 1) {
      if (!opts.some((o) => o[0] === s.v2)) s.v2 = opts[1][0];
      b.append(row("Also vary a second number", toggle(s, "v2on", upd)), row("Vary", select(s, "v2", opts, upd)), row("from", ...stepper(s, "f2", 0, 100, 0.1, upd)), row("to", ...stepper(s, "t2", 0, 100, 0.1, upd)), row("step", ...stepper(s, "s2", 0.01, 50, 0.1, upd)));
    }
    b.append(note("Every other number comes from the Shape panel."));
  }
  b.append(row("Apply the Advanced panel to every model", toggle(s, "adv", upd)));
  const prog = h("progress", { max: 1, value: 0 }), log = h("pre", { class: "info" });
  b.append(cnt, h("div", { class: "btns" }, h("button", { class: "btn primary", onclick: () => runSeries(prog, log) }, "Build and download zip")), prog, log);
  upd();
}
async function runSeries(prog, log) {
  const jobs = seriesJobs();
  if (!jobs.length) return toast("Nothing to write with these settings.");
  if (jobs.length > 200) return toast(`${jobs.length} models: please narrow the ranges (at most 200 per download).`, 4000);
  const files = [], rows = [], seen = new Map(), skipped = [];
  for (const [k, [shape, p]] of jobs.entries()) {
    prog.value = k / jobs.length; log.textContent = `Building ${k + 1} of ${jobs.length}…`;
    const other = shape === "dotrod" ? S.extra.rod : p.shell ? S.adv.shellMat : "";
    try {
      const m = await ask({ job: "build", cif: cifText(S.struct), name: S.struct, otherCif: other ? cifText(other) : "", otherName: other, stack: S.series.adv ? stackSeq() : "", shape, p, table: S.table });
      const d = m.cluster, n = d.els.length, real = d.real;
      const pts = []; for (let i = 0; i < n; i++) if (real[i]) pts.push([d.xyz[3 * i], d.xyz[3 * i + 1], d.xyz[3 * i + 2]]);
      const ctr = [0, 1, 2].map((q) => pts.reduce((s, v) => s + v[q], 0) / pts.length), fp = d.filename.split("_").pop() + "|" + pts.map((v) => core.norm(core.sub(v, ctr)).toFixed(2)).sort().join(",");
      if (seen.has(fp)) { skipped.push(`${shape} ${JSON.stringify(p)}: same atoms as ${seen.get(fp)}`); continue; }
      seen.set(fp, d.filename);
      const c = new core.Cluster(d.els, pts.length === n ? pts : Array.from({ length: n }, (_, i) => [d.xyz[3 * i], d.xyz[3 * i + 1], d.xyz[3 * i + 2]]), d.tag, [], "", real);
      files.push([d.filename, c.toXYZ()]);
      const els = c.realEls, ox = d.ox, q = Object.keys(ox).length && els.every((e) => e in ox) ? els.reduce((s, e) => s + ox[e], 0) : "";
      rows.push([d.filename, shape, els.length, Object.fromEntries([...new Set(els)].map((e) => [e, els.filter((x) => x === e).length])), d.longest.toFixed(2), q === "" ? "" : (q >= 0 ? "+" : "") + +q.toFixed(3)]);
    } catch (e) { skipped.push(`${shape} ${JSON.stringify(p)}: ${e.message.split("\n")[0]}`); }
  }
  const allEls = [...new Set(rows.flatMap((r) => Object.keys(r[3])))];
  const csv = [["file", "shape", "atoms", ...allEls.map((e) => "n_" + e), "longest_distance_A", "formal_charge"].join(","), ...rows.map((r) => [r[0], r[1], r[2], ...allEls.map((e) => r[3][e] || 0), r[4], r[5]].join(","))].join("\n") + "\n";
  files.push(["models_summary.csv", csv]);
  download(`${(S.struct || "series").replace(/\.cif$/, "")}_series.zip`, ex.zip(files));
  prog.value = 1;
  log.textContent = `${rows.length} models written.` + (skipped.length ? `\n\nLeft out (${skipped.length}):\n` + skipped.join("\n") : "");
}

// ---- Scattering
const PLOTS = [["iq", "I(Q) – scattered intensity"], ["sq", "S(Q) – structure function"], ["fq", "F(Q) – reduced structure function"], ["gr", "G(r) – pair distribution function"],
  ["xrd", "Powder pattern – intensity vs 2θ"], ["xrdq", "Powder pattern – intensity vs Q"], ["det", "2D detector image"], ["proj", "Projection image (HAADF-like)"]];
let scatTimer = null, scatResult = null, pdKey = null, plotAxes = null;
function panelScatter(b) {
  const p = S.scat, upd = () => { save(); scatterChanged(); };
  b.append(row("Plot", select(p, "plot", PLOTS, () => { save(); refreshPanel(); scatterChanged(true); }, { style: "max-width:68%" })));
  const cv = h("canvas", { class: "plot", id: "plot" }), ro = h("div", { class: "readout", id: "readout" }), prog = h("progress", { id: "sprog", max: 1, value: 0 });
  cv.addEventListener("pointermove", (e) => plotReadout(e)); cv.addEventListener("pointerleave", () => (ro.textContent = ""));
  b.append(cv, ro, prog, h("div", { class: "btns" }, h("button", { class: "btn", onclick: saveScatterData }, "Save data"), h("button", { class: "btn", onclick: saveScatterPicture }, "Save picture"),
    h("button", { class: "btn", onclick: () => { $("panel").classList.toggle("full"); setTimeout(drawScatter, 250); } }, "Bigger / smaller")));
  const k = p.plot;
  if (k !== "proj") {
    b.append(sec("Radiation"), row("Kind", select(p, "kind", [["xray", "X-rays"], ["neutron", "Neutrons"]], upd)),
      row("Source", select(p, "source", sc.SOURCES.map(([n], i) => [i, n]), () => { const l = sc.SOURCES[p.source][1]; if (l) { p.lam = l; p.pol = p.source < 3; } upd(); refreshPanel(); }, { style: "max-width:60%" })));
    if (!sc.SOURCES[p.source][1]) b.append(row("Wavelength", ...stepper(p, "lam", 0.05, 5, 0.001, upd, "Å")));
    b.append(note(`λ = ${p.lam} Å = ${(sc.KEV_A / p.lam).toFixed(2)} keV; largest Q reachable ${((4 * Math.PI) / p.lam).toFixed(1)} 1/Å.`));
    b.append(sec("Total scattering"), row("Qmin", ...stepper(p, "qmin", 0, 10, 0.1, upd, "1/Å")), row("Qmax", ...stepper(p, "qmax", 2, 50, 0.5, upd, "1/Å")),
      row("Uiso (all atoms)", ...stepper(p, "uiso", 0, 0.1, 0.001, upd, "Å²")), row("Qdamp", ...stepper(p, "qdamp", 0, 0.2, 0.005, upd, "1/Å")), row("r up to", ...stepper(p, "rmax", 5, 100, 1, upd, "Å")),
      row("Show partials", toggle(p, "partial", upd)), row("Lorch window", toggle(p, "lorch", upd)));
  }
  if (["xrd", "xrdq", "det"].includes(k)) b.append(sec("Powder pattern"), row("Calculate from", select(p, "from", [["model", "This model (Debye)"], ["bulk", "Bulk crystal (Bragg)"], ["both", "Both"]], upd)),
    row("2θ from", ...stepper(p, "t1", 1, 170, 1, upd, "°")), row("2θ to", ...stepper(p, "t2", 2, 175, 1, upd, "°")), row("Instrument FWHM (bulk)", ...stepper(p, "fwhm", 0.01, 2, 0.01, upd, "°")),
    row("Crystal size (bulk, 0 = large)", ...stepper(p, "size", 0, 500, 1, upd, "nm")), row("Polarization (lab tube)", toggle(p, "pol", upd)), row("Logarithmic intensity", toggle(p, "logy", upd)), row("Label bulk peaks (h k l)", toggle(p, "hkl", upd)));
  if (k === "det") b.append(sec("Detector"), row("Sample–detector distance", ...stepper(p, "dist", 20, 2000, 10, upd, "mm")), row("Detector width", ...stepper(p, "dsize", 20, 1000, 10, upd, "mm")));
  if (k === "proj") b.append(sec("Projection"), row("Resolution (probe size)", ...stepper(p, "res", 0.2, 5, 0.1, upd, "Å")), row("Contrast ∝ Z to the power", ...stepper(p, "zpow", 0.5, 3, 0.1, upd)), note("Along the current view of the model; incoherent HAADF-like contrast, not a multislice simulation."));
  b.append(note("All curves are simulated from the model; nothing is fitted. Equations and references: Help › Equations (Scattering and PDF)."));
  if (scatResult && scatResult.plot === k) setTimeout(drawScatter, 0); else scatterChanged(true);
}
function scatterChanged(now = false) { clearTimeout(scatTimer); scatTimer = setTimeout(runScatter, now ? 30 : 300); }
async function runScatter() {
  if (!cluster || openPanel !== "scatter") return;
  const p = { ...S.scat }, k = p.plot, c = cluster, prog = $("sprog");
  const real = c.real.map((r, i) => (r ? i : -1)).filter((i) => i >= 0), els = real.map((i) => c.els[i]), xyz = new Float64Array(real.length * 3);
  real.forEach((i, j) => xyz.set(c.xyz[i], 3 * j));
  const key = c.filename() + "|" + real.length + "|" + c.xyz.length + "|" + (c.xyz[0] || []).join(",");
  try {
    if (k !== "proj" && !(["xrd", "xrdq", "det"].includes(k) && p.from === "bulk") && pdKey !== key) {
      status(`Pair distances of ${els.length} atoms…`);
      await ask({ job: "pairs", key, els, xyz }, (f) => { if (prog) prog.value = f; });
      pdKey = key;
    }
    const st = latStruct();
    const m = await ask({ job: "scatter", plot: k, p, els, xyz, R: viewer.viewMatrix(), struct: { lattice: st.lattice, frac: st.frac, els: st.els, volume: st.volume } });
    scatResult = { plot: k, p, r: m.result }; status(""); if (prog) prog.value = 1; drawScatter();
  } catch (e) { status("Not calculated: " + e.message); }
}
function drawScatter(canvas = $("plot"), scale = null) {
  if (!scatResult || !canvas) return null;
  const { plot: k, p, r } = scatResult, name = cluster?.filename() || "", rad = p.kind === "xray" ? "X-ray" : "neutron";
  if (["iq", "sq", "fq"].includes(k)) {
    const y = { iq: r.I, sq: r.S, fq: r.F }[k], ser = [{ x: r.Q, y, label: p.partial ? "total" : "", width: 1.8 }];
    if (p.partial && k !== "iq") (k === "fq" ? r.F_partial : r.S_partial).forEach((yy, i) => ser.push({ x: r.Q, y: yy, label: r.labels[i], width: 1.2 }));
    plotAxes = linePlot(canvas, ser, { xlabel: "Q (1/Å)", ylabel: { iq: "I(Q) per atom", sq: "S(Q)", fq: "F(Q) (1/Å)" }[k], title: name, logy: k === "iq", note: `${rad}, Uiso ${p.uiso}` }, scale);
  } else if (k === "gr") {
    const ser = [{ x: r.r, y: r.G[0], label: p.partial ? "total" : "", width: 1.8 }];
    if (p.partial) r.G.slice(1).forEach((g, i) => ser.push({ x: r.r, y: g, label: r.labels[i], width: 1.2 }));
    plotAxes = linePlot(canvas, ser, { xlabel: "r (Å)", ylabel: "G(r) (1/Å²)", title: name, note: `${rad}, Q ${p.qmin}–${p.qmax}, Uiso ${p.uiso}, Qdamp ${p.qdamp}` }, scale);
  } else if (k === "xrd" || k === "xrdq") {
    const x = k === "xrd" ? r.Q.map((q) => sc.tthFromQ(q, p.lam)) : r.Q, ser = [];
    for (const [key, lab, col] of [["model", "this model (Debye)", "#1d4ed8"], ["bulk", "bulk crystal (Bragg)", "#e4572e"]]) if (r[key]) {
      const y = r[key].map((v, i) => v * (p.pol && p.kind === "xray" ? sc.polarization(sc.tthFromQ(r.Q[i], p.lam)) : 1)), top = Math.max(...y);
      ser.push({ x, y: y.map((v) => (v / top) * 100), label: lab, color: col });
    }
    const marks = r.peaks && p.hkl ? [...r.peaks].sort((a, b) => b[1] / b[0] ** 2 - a[1] / a[0] ** 2).slice(0, 10).map(([q, , hkl]) => [k === "xrd" ? sc.tthFromQ(q, p.lam) : q, hkl.map((v) => (v < 0 ? "-" + -v : v)).join("")]) : [];
    plotAxes = linePlot(canvas, ser, { xlabel: k === "xrd" ? `2θ (degrees), λ = ${p.lam} Å` : "Q (1/Å)", ylabel: "Intensity (strongest = 100)", title: name, logy: p.logy, marks, note: rad }, scale);
  } else if (k === "det") {
    plotAxes = { det: imagePlot(canvas, r.img, r.w, r.h, { log: true, title: name, caption: `Distance ${p.dist} mm, width ${p.dsize} mm: Q up to ${r.edge.toFixed(1)} 1/Å at the edge, ${r.corner.toFixed(1)} at the corner` }, scale), p };
  } else if (k === "proj") {
    const wnm = (r.w * r.pixel) / 10, nm = [0.2, 0.5, 1, 2, 5, 10, 20].filter((v) => v <= wnm / 4).pop() || 0.2;
    plotAxes = null; imagePlot(canvas, r.img, r.w, r.h, { gray: true, title: name, caption: `Along the current view; resolution ${p.res} Å; contrast ∝ Z^${p.zpow}`, scalebar: [(nm * 10) / r.pixel, `${nm} nm`] }, scale);
  }
  return canvas;
}
function plotReadout(e) {
  const ro = $("readout"), cv = $("plot"); if (!plotAxes || !cv) return;
  const rect = cv.getBoundingClientRect(), x = e.clientX - rect.left, y = e.clientY - rect.top;
  if (plotAxes.det) {
    const [x0, y0, pw, ph] = plotAxes.det.img, p = plotAxes.p;
    if (x < x0 || x > x0 + pw || y < y0 || y > y0 + ph) { ro.textContent = ""; return; }
    const X = ((x - x0) / pw) * p.dsize - p.dsize / 2, Y = p.dsize / 2 - ((y - y0) / ph) * p.dsize, tth = (Math.atan2(Math.hypot(X, Y), p.dist) * 180) / Math.PI, q = sc.qFromTth(tth, p.lam);
    ro.textContent = `2θ = ${tth.toFixed(2)}°   Q = ${q.toFixed(3)} 1/Å   d = ${((2 * Math.PI) / q).toFixed(4)} Å`; return;
  }
  const { box, xlim, ylim, logy } = plotAxes;
  if (x < box[0] || x > box[2] || y < box[1] || y > box[3]) { ro.textContent = ""; return; }
  const xv = xlim[0] + ((x - box[0]) / (box[2] - box[0])) * (xlim[1] - xlim[0]), yv = ylim[0] + ((box[3] - y) / (box[3] - box[1])) * (ylim[1] - ylim[0]);
  ro.textContent = `x = ${xv.toPrecision(4)}   y = ${(logy ? 10 ** yv : yv).toPrecision(4)}`;
}
function saveScatterData() {
  if (!scatResult) return;
  const { plot: k, p, r } = scatResult, c = cluster, stem = c.filename("") + "_" + k;
  const head = [`Simulated with Nanocrystal Builder ${VERSION} (web; no experimental data)`, `model: ${c.filename()}  (${c.realEls.length} atoms)`, `radiation: ${p.kind}, wavelength ${p.lam} A`, `Uiso ${p.uiso} A^2 for every atom`];
  let cols;
  if (["iq", "sq", "fq"].includes(k)) { cols = [["Q_1/A", r.Q], [k, { iq: r.I, sq: r.S, fq: r.F }[k]]]; if (p.partial && k !== "iq") (k === "fq" ? r.F_partial : r.S_partial).forEach((y, i) => cols.push([k + "_" + r.labels[i].replace("–", "-"), y])); }
  else if (k === "gr") { head.push(`Qmin ${p.qmin} 1/A, Qmax ${p.qmax} 1/A, Qdamp ${p.qdamp} 1/A, Lorch ${p.lorch ? "yes" : "no"}`, "G(r) = (2/pi) int F(Q) sin(Qr) dQ; F(Q) from the Debye equation"); cols = [["r_A", r.r], ["G_1/A2", r.G[0]]]; if (p.partial) r.G.slice(1).forEach((g, i) => cols.push(["G_" + r.labels[i].replace("–", "-"), g])); }
  else if (k === "xrd" || k === "xrdq") { cols = [[k === "xrd" ? "2theta_deg" : "Q_1/A", k === "xrd" ? r.Q.map((q) => sc.tthFromQ(q, p.lam)) : r.Q]]; if (r.model) cols.push(["model", r.model]); if (r.bulk) cols.push(["bulk", r.bulk]); if (r.peaks) { head.push("bulk Bragg peaks (Q 1/A, 2theta deg, h k l, multiplicity):"); r.peaks.slice(0, 60).forEach(([q, , hkl, m]) => head.push(`  ${q.toFixed(4)}  ${sc.tthFromQ(q, p.lam).toFixed(3)}  ${hkl.join(" ")}  ${m}`)); } }
  else { const W = r.w, txt = Array.from({ length: r.h }, (_, y) => Array.from(r.img.slice(y * W, y * W + W), (v) => (Number.isFinite(v) ? v.toPrecision(5) : "nan")).join(",")).join("\n"); download(stem + ".csv", txt); return; }
  const ext = k === "gr" ? ".gr" : k.startsWith("xrd") ? ".xy" : ".csv", sep = ext === ".csv" ? "," : " ";
  const body = Array.from({ length: cols[0][1].length }, (_, i) => cols.map(([, v]) => (+v[i]).toPrecision(6)).join(sep)).join("\n");
  download(stem + ext, head.map((l) => "# " + l).join("\n") + "\n" + (ext === ".csv" ? cols.map((c) => c[0]).join(",") : "# " + cols.map((c) => c[0]).join(" ")) + "\n" + body + "\n");
}
function saveScatterPicture() {
  const cv = h("canvas", { class: "plot", style: "width:1200px;height:800px;position:fixed;left:-99999px" }); document.body.append(cv);
  drawScatter(cv, 1.5); cv.toBlob((blob) => { download(cluster.filename("") + "_" + scatResult.plot + ".png", blob); cv.remove(); });
}

// ---- Save and share
const pic = { size: 2400, transparent: false, fmt: ".pdb" };
function panelSave(b) {
  b.append(sec("Model file"), row("File type", select(pic, "fmt", ex.FORMATS.map(([n, e]) => [e, n]), () => {}, { style: "max-width:64%" })));
  b.append(h("div", { class: "btns" }, h("button", { class: "btn primary", onclick: () => downloadModel(".xyz") }, "Save XYZ"), h("button", { class: "btn", onclick: () => downloadModel(pic.fmt) }, "Save as chosen type")));
  b.append(note("Gaussian, ORCA and CP2K files get the net formal charge of the model; their method and basis set are placeholders."));
  b.append(sec("Picture"), row("Longest side", select(pic, "size", [[1200, "1200 pixels"], [2400, "2400 pixels"], [4000, "4000 pixels"]], () => {})), row("Transparent background", toggle(pic, "transparent", () => {})));
  b.append(h("div", { class: "btns" }, h("button", { class: "btn primary", onclick: () => { const url = viewer.snapshot(+pic.size, pic.transparent); fetch(url).then((r) => r.blob()).then((bl) => download(cluster.filename("") + ".png", bl)); } }, "Save PNG")));
  b.append(sec("Share"), note("A web address with this model and view. It opens the same model on any device. Your own CIF files are not part of it (they stay on this device)."));
  b.append(h("div", { class: "btns" }, h("button", { class: "btn", onclick: shareLink }, "Copy share link")));
  b.append(sec("Session"), h("div", { class: "btns" }, h("button", { class: "btn", onclick: saveSession }, "Save session"), h("button", { class: "btn", onclick: openSession }, "Open session")));
  b.append(note("A session keeps every setting, deletions, the view and your own CIF file, in one .json file."));
  b.append(sec("Install"), note("Add this app to your home screen to start it like an app and use it offline: iPhone/iPad: Share › Add to Home Screen. Android: ⋮ › Install app. Computer: the install icon in the address bar."));
}
function formalCharge(c) { const els = c.realEls; return Object.keys(modelOx).length && els.every((e) => e in modelOx) ? els.reduce((s, e) => s + modelOx[e], 0) : 0; }
function downloadModel(ext) { if (!cluster) return; try { download(cluster.filename(ext), ex.write(cluster, ext, formalCharge(cluster))); } catch (e) { toast(e.message); } }
function stateForLink() { return { v: 2, s: S.struct, sh: S.shape, p: S.p[S.shape] || {}, x: S.extra, a: S.adv, d: { style: S.disp.style }, q: viewer.quaternion(), z: viewer.zoom, e: edits }; }
function b64(s) { return btoa(unescape(encodeURIComponent(s))).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, ""); }
function unb64(s) { return decodeURIComponent(escape(atob(s.replace(/-/g, "+").replace(/_/g, "/")))); }
function shareLink() {
  if (!BUILTIN[S.struct]) return toast("Share links work for the built-in structures; send a session file for your own CIF.", 4500);
  const url = location.href.split("#")[0] + "#m=" + b64(JSON.stringify(stateForLink()));
  (navigator.share && !SANDBOX ? navigator.share({ title: "Nanocrystal Builder model", url }).catch(() => {}) : navigator.clipboard.writeText(url).then(() => toast("Link copied.")).catch(() => toast("Could not copy the link here.")));
}
function applyLink(st) {
  if (!st || !cifText(st.s)) return;
  S.struct = st.s; S.shape = st.sh; S.p[st.sh] = st.p; Object.assign(S.extra, st.x || {}); Object.assign(S.adv, st.a || {}); if (st.d) Object.assign(S.disp, st.d); edits = st.e || [];
  pendingView = st;
}
let pendingView = null;
function saveSession() { const st = { ...stateForLink(), all: S, cif: BUILTIN[S.struct] ? null : userCifs[S.struct] }; download("session_" + (cluster?.tag || "model") + ".json", JSON.stringify(st, null, 1), "application/json"); }
function openSession() {
  const fi = $("fileinput"); fi.accept = ".json,application/json"; fi.value = "";
  fi.onchange = async () => {
    try { const st = JSON.parse(await fi.files[0].text()); if (st.cif) { userCifs[st.s] = st.cif; LS.set("ncb2_user", userCifs); } if (st.all) deepMerge(S, st.all); applyLink(st); fitNext = false; applyDisplay(); selectStruct(S.struct); toast("Session opened."); }
    catch (e) { toast("Cannot open this session: " + e.message); }
  };
  fi.click();
}

// ---- Help
const help = { page: 0 };
function panelHelp(b) {
  b.append(row("Page", select(help, "page", PAGES.map(([t], i) => [i, t]).concat([[PAGES.length, "About"]]), refreshPanel)));
  const box = h("div", { class: "help" });
  if (help.page >= PAGES.length) {
    box.innerHTML = `<h3>Nanocrystal Builder ${VERSION}</h3><p>${ABOUT.date}. Idea, design and direction: <b>${ABOUT.author}</b> (<a href="mailto:${ABOUT.email}">${ABOUT.email}</a>).</p><p>${ABOUT.ai}</p><p>${ABOUT.ack}</p><p>Privacy: everything runs on this device; nothing is uploaded.</p><p>Uses three.js (MIT licence). Structures from the Crystallography Open Database (CC0).</p>`;
  } else {
    const esc = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;"), html = []; let list = false, pre = [];
    const flush = () => { if (pre.length) { html.push(`<pre>${esc(pre.join("\n"))}</pre>`); pre = []; } if (list) { html.push("</ul>"); list = false; } };
    for (const line of PAGES[help.page][1].split("\n")) {
      if (line.startsWith("    ")) { if (list) { html.push("</ul>"); list = false; } pre.push(line.slice(4)); continue; }
      if (pre.length) { html.push(`<pre>${esc(pre.join("\n"))}</pre>`); pre = []; }
      if (line.startsWith("## ")) { flush(); html.push(`<h3>${esc(line.slice(3))}</h3>`); }
      else if (/^\s*- /.test(line)) { if (!list) { html.push("<ul>"); list = true; } html.push(`<li>${esc(line.replace(/^\s*- /, ""))}</li>`); }
      else if (line.trim()) { flush(); html.push(`<p>${esc(line)}</p>`); } else flush();
    }
    flush(); box.innerHTML = html.join("");
  }
  b.append(box);
}

// ------------------------------------------------------------------ start
(function start() {
  if (location.hash.startsWith("#m=")) { try { applyLink(JSON.parse(unb64(location.hash.slice(3)))); } catch { toast("This share link could not be read."); } history.replaceState(null, "", location.pathname + location.search); }
  applyDisplay();
  selectStruct(S.struct, false);
  requestBuild(true);
  if (pendingView) { const st = pendingView; setTimeout(() => { if (st.q) viewer.setQuaternion(st.q); if (st.z) { viewer.zoom = st.z; viewer.request(); } }, 600); }
  if ("serviceWorker" in navigator && location.protocol.startsWith("http")) navigator.serviceWorker.register("sw.js").catch(() => {});
  window.NCB = { S, core, viewer, get cluster() { return cluster; }, setPanel, runScatter, get scatResult() { return scatResult; }, seriesJobs, selectStruct, doBuild, shapeParams, get edits() { return edits; } };   // for tests
})();
