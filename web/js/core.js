// Nanocrystal Builder (web): CIF reader, bond table and every model builder.
// A line-by-line port of the desktop app's Python (cif.py, bonds.py, builder.py, shapes.py);
// tests/web_golden.* check that both give the same atoms.
import { ELEMENTS, COVALENT, ANIONS, COMMON_OX, FACTOR, MIN_DIST } from "./data.js";

export const MAX_ATOMS = 50000;
export class BuildError extends Error {}

// ------------------------------------------------------------------ small linear algebra
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const norm = (a) => Math.sqrt(dot(a, a));
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const unit = (a) => { const n = norm(a) || 1; return [a[0] / n, a[1] / n, a[2] / n]; };
export function inv3(m) {
  const [a, b, c] = m[0], [d, e, f] = m[1], [g, h, i] = m[2];
  const A = e * i - f * h, B = -(d * i - f * g), C = d * h - e * g;
  const det = a * A + b * B + c * C;
  if (Math.abs(det) < 1e-14) throw new BuildError("Singular matrix.");
  return [[A / det, -(b * i - c * h) / det, (b * f - c * e) / det],
          [B / det, (a * i - c * g) / det, -(a * f - c * d) / det],
          [C / det, -(a * h - b * g) / det, (a * e - b * d) / det]];
}
export const det3 = (m) => dot(m[0], cross(m[1], m[2]));
export const matVec = (M, v) => [dot(M[0], v), dot(M[1], v), dot(M[2], v)];          // M v
export const vecMat = (v, M) => [v[0] * M[0][0] + v[1] * M[1][0] + v[2] * M[2][0],    // v M (row vector)
  v[0] * M[0][1] + v[1] * M[1][1] + v[2] * M[2][1], v[0] * M[0][2] + v[1] * M[1][2] + v[2] * M[2][2]];
export const transpose = (M) => [[M[0][0], M[1][0], M[2][0]], [M[0][1], M[1][1], M[2][1]], [M[0][2], M[1][2], M[2][2]]];
const mod1 = (x) => ((x % 1) + 1) % 1;
const r2 = (x) => Math.round(x * 100) / 100;
const keyOf = (p) => `${r2(p[0])},${r2(p[1])},${r2(p[2])}`;

// ------------------------------------------------------------------ elements
export function cleanSymbol(text) {
  let letters = "";
  for (const ch of String(text).trim()) { if (/[A-Za-z]/.test(ch)) letters += ch; else break; }
  letters = letters.slice(0, 2);
  letters = letters.charAt(0).toUpperCase() + letters.slice(1).toLowerCase();
  if (ELEMENTS[letters]) return letters;
  if (ELEMENTS[letters.charAt(0)]) return letters.charAt(0);
  return letters || "X";
}
export const info = (el) => ELEMENTS[el] || [0, [200, 120, 200], 1.0];
export function isAnion(el, ox) { if (ox && el in ox) return ox[el] < 0; return ANIONS.includes(el); }

// ------------------------------------------------------------------ CIF
const TOKEN = /\s*(?:'((?:[^']|'(?=\S))*)'(?=\s|$)|"((?:[^"]|"(?=\S))*)"(?=\s|$)|(#.*)|(\S+))/y;
function tokens(text) {
  const out = [], lines = text.split(/\r?\n/);
  let i = 0;
  while (i < lines.length) {
    const line = lines[i];
    if (line.startsWith(";")) {
      const buf = [line.slice(1)];
      i++;
      while (i < lines.length && !lines[i].startsWith(";")) { buf.push(lines[i]); i++; }
      out.push(["q", buf.map((s) => s.trim()).join(" ").trim()]);
      i++;
      continue;
    }
    TOKEN.lastIndex = 0;
    let m;
    while ((m = TOKEN.exec(line)) && m[0].length) {
      if (m[3] !== undefined) break;
      if (m[4] !== undefined) out.push(["w", m[4]]);
      else out.push(["q", m[1] !== undefined ? m[1] : m[2]]);
      if (TOKEN.lastIndex >= line.length) break;
    }
    i++;
  }
  return out;
}
const isTag = (t) => t[0] === "w" && t[1].startsWith("_");
const isBreak = (t) => t[0] === "w" && (t[1].startsWith("_") || t[1].toLowerCase() === "loop_" || t[1].toLowerCase().startsWith("data_"));
export function parseBlocks(text) {
  const toks = tokens(text), blocks = [];
  let cur = null, i = 0;
  while (i < toks.length) {
    const [kind, t] = toks[i], low = t.toLowerCase();
    if (kind === "w" && low.startsWith("data_")) { cur = {}; blocks.push([t.slice(5), cur]); i++; }
    else if (cur === null) i++;
    else if (kind === "w" && low === "loop_") {
      i++;
      const tags = [];
      while (i < toks.length && isTag(toks[i])) { tags.push(toks[i][1].toLowerCase()); i++; }
      const vals = [];
      while (i < toks.length && !isBreak(toks[i])) { vals.push(toks[i][1]); i++; }
      if (tags.length) {
        const n = Math.floor(vals.length / tags.length);
        tags.forEach((tag, k) => { cur[tag] = Array.from({ length: n }, (_, r) => vals[r * tags.length + k]); });
      }
    } else if (isTag(toks[i])) {
      if (i + 1 < toks.length && !isBreak(toks[i + 1])) { cur[low] = toks[i + 1][1]; i += 2; } else i++;
    } else i++;
  }
  return blocks;
}
function num(s, def = null) {
  if (Array.isArray(s)) s = s.length ? s[0] : null;
  if (s === null || s === undefined) return def;
  s = String(s).split("(")[0].trim();
  if ([".", "?", ""].includes(s)) return def;
  const v = Number(s);
  if (!Number.isNaN(v)) return v;
  if (s.includes("/")) { const [a, b] = s.split("/"); return Number(a) / Number(b); }
  return def;
}
const TERM = /([+-]?)(\d*\.?\d*(?:\/\d+)?)\*?([xyz]?)/g;
export function parseSymop(text) {
  const parts = text.toLowerCase().replace(/\s/g, "").split(",");
  if (parts.length !== 3) throw new BuildError(`Cannot read symmetry operation: ${text}`);
  const R = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], t = [0, 0, 0];
  parts.forEach((comp, r) => {
    for (const m of comp.matchAll(TERM)) {
      if (!m[0]) continue;
      const sign = m[1] === "-" ? -1 : 1, nm = m[2], v = m[3];
      let val = 1;
      if (nm) { if (nm.includes("/")) { const [a, b] = nm.split("/"); val = Number(a) / Number(b); } else val = Number(nm); }
      if (v) R[r]["xyz".indexOf(v)] += sign * val; else if (nm) t[r] += sign * val;
    }
  });
  return [R, t];
}
export const COD_RE = /COD(?:[_ -]?ID)?[_ -]?(\d{7})/i;
export const codIdFromName = (name) => { const m = COD_RE.exec(String(name).replace(/\.[^.]*$/, "")); return m ? m[1] : ""; };
export const codUrl = (id) => `https://www.crystallography.net/cod/${id}.html`;
export function structLabel(name, yours = false) {
  const stem = name.replace(/\.[^.]*$/, ""), cod = codIdFromName(name);
  let n = stem.replace(new RegExp(COD_RE.source, "i"), "").replace(/_/g, " ");
  n = n.replace("zincblende", "zinc blende").replace("orthorombic", "orthorhombic").split(/\s+/).filter(Boolean).join(" ");
  return (n || stem) + (cod ? `  (COD ${cod})` : "") + (yours ? "  (yours)" : "");
}

export function stdLattice(a, b, c, al, be, ga) {
  const [ra, rb, rg] = [al, be, ga].map((x) => (x * Math.PI) / 180);
  const cx = c * Math.cos(rb), cy = (c * (Math.cos(ra) - Math.cos(rb) * Math.cos(rg))) / Math.sin(rg);
  const cz = Math.sqrt(Math.max(c * c - cx * cx - cy * cy, 0));
  return [[a, 0, 0], [b * Math.cos(rg), b * Math.sin(rg), 0], [cx, cy, cz]];
}

export class Structure {
  constructor(name, cell, sites, symops, spacegroup = "", oxidation = {}, warnings = [], source = "") {
    this.name = name; this.cell = cell; this.sites = sites; this.symops = symops;
    this.spacegroup = spacegroup; this.oxidation = oxidation; this.warnings = warnings; this.source = source;
    this.codId = ""; this.citation = ""; this.stacking = "";
    this.lattice = stdLattice(...cell);
    this.inv = inv3(this.lattice);
    this.volume = Math.abs(det3(this.lattice));
    this._expand();
  }
  _expand() {
    const frac = [], els = [], siteOf = [];
    this.sites.forEach(([_l, el, f], si) => {
      const mine = [];
      for (const [R, t] of this.symops) {
        const p = matVec(R, f).map((x, k) => mod1(x + t[k])).map((x) => (x > 1 - 2e-3 ? 0 : x));
        if (!mine.some((q) => p.every((x, k) => { const d = Math.abs(x - q[k]); return Math.min(d, 1 - d) < 2e-3; }))) mine.push(p);
      }
      for (const p of mine) { frac.push(p); els.push(el); siteOf.push(si); }
    });
    this.frac = frac; this.els = els; this.siteOf = siteOf;
  }
  get elements() { return [...new Set(this.els)]; }
  get system() {
    const [a, b, c, al, be, ga] = this.cell;
    const eq = (x, y) => Math.abs(x - y) < 1e-3 * Math.max(x, y), r90 = (x) => Math.abs(x - 90) < 0.05;
    if (r90(al) && r90(be) && r90(ga)) { if (eq(a, b) && eq(b, c)) return "cubic"; if (eq(a, b)) return "tetragonal"; return "orthorhombic"; }
    if (r90(al) && r90(be) && Math.abs(ga - 120) < 0.05 && eq(a, b)) return "hexagonal";
    return "other";
  }
  formula() { return this.elements.map((e) => `${e}${this.els.filter((x) => x === e).length}`).join(" "); }
  cart(f) { return vecMat(f, this.lattice); }
  bondLength() {
    if (!this.frac.length) return 2.5;
    let best = Infinity, anyd = Infinity;
    const pc = this.frac.map((f) => this.cart(f));
    for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) for (let k = -1; k <= 1; k++)
      this.frac.forEach((f, b) => {
        const q = this.cart([f[0] + i, f[1] + j, f[2] + k]);
        pc.forEach((p, a) => {
          const d = norm(sub(p, q));
          if (d > 0.3) { if (this.els[a] !== this.els[b]) best = Math.min(best, d); anyd = Math.min(anyd, d); }
        });
      });
    return Number.isFinite(best) ? best : (Number.isFinite(anyd) ? anyd : 2.5);
  }
  zincblende() {
    if (this.system !== "cubic" || this.els.length !== 8 || this.elements.length !== 2) return null;
    const fcc = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]];
    const same = (p, q) => p.every((x, k) => { const d = mod1(x - q[k]); return Math.min(d, 1 - d) < 5e-3; });
    const [ea, eb] = this.elements;
    const A = this.frac.filter((_, i) => this.els[i] === ea), B = this.frac.filter((_, i) => this.els[i] === eb);
    if (A.length !== 4 || B.length !== 4) return null;
    for (const s of [A, B]) if (!fcc.every((t) => s.some((q) => same(add(s[0], t), q)))) return null;
    for (const sign of [1, -1]) if (B.some((q) => same(A[0].map((x) => x + sign * 0.25), q))) return { [ea]: sign, [eb]: -sign };
    return null;
  }
  wurtziteIdealZ() {
    if (this.system !== "hexagonal" || this.sites.length !== 2 || this.els.length !== 4) return null;
    const [[, , f1], [l2, , f2]] = this.sites;
    if (Math.abs(f1[0] - f2[0]) > 1e-3 || Math.abs(f1[1] - f2[1]) > 1e-3) return null;
    const a = this.cell[0], c = this.cell[2], u = 0.25 + (a / c) ** 2 / 3;
    return [l2, mod1(f1[2] + u), f2[2]];
  }
  bondReport(table) {
    const lines = [], notes = [];
    const multi = new Set(this.elements.filter((e) => this.sites.filter((s) => s[1] === e).length > 1));
    for (const [label, el, f] of this.sites) {
      const { els, xyz, sites } = bulk(this, this.cart(f), Math.max(table.maxCutoff(this.elements), 1.0) + 0.2, true);
      const found = [];
      els.forEach((e2, k) => {
        const d = norm(xyz[k]);
        const [on, lo, hi] = table.rule(el, e2);
        if (on && lo <= d && d <= hi && d > 0.1) found.push([parseFloat((d + 1e-9).toFixed(3)), multi.has(e2) ? this.sites[sites[k]][0] : e2, e2]);
      });
      if (!found.length) { lines.push(`  ${label.padEnd(5)} no bonds`); continue; }
      found.sort((a, b) => a[0] - b[0] || (a[1] < b[1] ? -1 : 1));
      const groups = new Map();
      for (const [d, name] of found) groups.set(`${name}|${d}`, (groups.get(`${name}|${d}`) || 0) + 1);
      const txt = [...groups].map(([k, n]) => { const [name, d] = k.split("|"); return `${n}×${name} ${Number(d).toFixed(3)}`; }).join(", ");
      lines.push(`  ${label.padEnd(5)} CN ${found.length}: ${txt} Å`);
      const partners = new Set(found.map((x) => x[1]));
      if (partners.size === 1 && found.length <= 6) {
        const ds = found.map((x) => x[0]);
        if (Math.max(...ds) > 1.05 * Math.min(...ds)) notes.push(`the ${el}–${found[0][2]} bonds around ${label} are uneven (${Math.min(...ds).toFixed(3)} to ${Math.max(...ds).toFixed(3)} Å).`);
      }
    }
    const w = this.wurtziteIdealZ();
    if (w && notes.length) notes.push(`for four equal bonds with this c/a, ${w[0]} would sit at z = ${w[1].toFixed(4)} (the file has ${w[2].toFixed(4)}).`);
    return [lines, notes];
  }
  summary(table) {
    const [a, b, c, al, be, ga] = this.cell;
    const L = [this.name, `Space group: ${this.spacegroup || "not given"}   (${this.system})`,
      `a = ${a.toFixed(4)}   b = ${b.toFixed(4)}   c = ${c.toFixed(4)} Å`,
      `α = ${al.toFixed(2)}   β = ${be.toFixed(2)}   γ = ${ga.toFixed(2)}°`, `Cell volume: ${this.volume.toFixed(2)} Å³`,
      `Cell contents: ${this.formula()}  (${this.els.length} atoms)`, `Shortest bond: ${this.bondLength().toFixed(3)} Å`, "Sites:"];
    for (const [label, el, f, occ] of this.sites) L.push(`  ${label.padEnd(5)} ${el.padEnd(3)} ${f.map((x) => x.toFixed(4).padStart(7)).join(" ")}  occ ${occ.toFixed(2)}`);
    let notes = [];
    if (table) { const [bl, n] = this.bondReport(table); notes = n; L.push("Bonds around each site:", ...bl); }
    if (this.zincblende()) L.push("Zinc-blende type: exact tetrahedra available.");
    for (const w of [...this.warnings, ...notes]) L.push("Note: " + w);
    return L.join("\n");
  }
}

function one(block, tag) {
  let v = block[tag];
  if (Array.isArray(v)) v = v.length ? v[0] : null;
  if (v === null || v === undefined || ["?", "."].includes(String(v).trim())) return "";
  return String(v).split(/\s+/).join(" ");
}
function citationText(block) {
  let names = block["_publ_author_name"] || [];
  if (!Array.isArray(names)) names = [names];
  names = names.map((n) => n.split(/\s+/).join(" ")).filter((n) => !["?", "."].includes(n.trim()));
  const who = names.length > 3 ? names[0] + " et al." : names.join("; ");
  const year = one(block, "_journal_year"), journal = one(block, "_journal_name_full");
  const vol = one(block, "_journal_volume"), page = one(block, "_journal_page_first");
  const title = one(block, "_publ_section_title"), doi = one(block, "_journal_paper_doi");
  if (!who && !journal) return "";
  const parts = [who + (year ? ` (${year})` : "")];
  if (title) parts.push(title.replace(/\.$/, ""));
  if (journal) parts.push(journal + (vol ? " " + vol : "") + (page ? ", " + page : ""));
  if (doi) parts.push("doi:" + doi);
  return parts.filter(Boolean).join(". ") + ".";
}
export function structureFromBlock(name, block, source = "") {
  const warnings = [];
  const cell = ["a", "b", "c"].map((x) => num(block["_cell_length_" + x])).concat(["alpha", "beta", "gamma"].map((x) => num(block["_cell_angle_" + x], 90)));
  if (cell.slice(0, 3).some((v) => v === null)) throw new BuildError("The unit cell lengths are missing.");
  const xs = block["_atom_site_fract_x"];
  if (!Array.isArray(xs) || !xs.length) throw new BuildError("No atom sites with fractional coordinates were found.");
  const n = xs.length;
  const labels = block["_atom_site_label"] || Array.from({ length: n }, (_, i) => `X${i + 1}`);
  const types = block["_atom_site_type_symbol"] || labels;
  const occs = block["_atom_site_occupancy"] || Array(n).fill("1");
  const sites = [];
  for (let i = 0; i < n; i++) {
    const f = ["x", "y", "z"].map((ax) => num(block["_atom_site_fract_" + ax][i], 0));
    const occ = num(occs[i], 1);
    if (occ < 0.999) warnings.push(`site ${labels[i]} has occupancy ${occ.toFixed(2)}; it is treated as fully occupied.`);
    sites.push([labels[i], cleanSymbol(types[i]), f, occ]);
  }
  let ops = block["_space_group_symop_operation_xyz"] || block["_symmetry_equiv_pos_as_xyz"];
  if (typeof ops === "string") ops = [ops];
  let symops;
  if (ops && ops.length) symops = ops.map(parseSymop);
  else { symops = [[[[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0, 0, 0]]]; warnings.push("no symmetry operations in the file; the listed atoms are used as they are (P1)."); }
  let sg = block["_space_group_name_h-m_alt"] || block["_symmetry_space_group_name_h-m"] || block["_space_group_name_h-m"] || "";
  if (Array.isArray(sg)) sg = sg[0];
  const oxidation = {};
  const ts = block["_atom_type_symbol"], ox = block["_atom_type_oxidation_number"];
  if (Array.isArray(ts) && Array.isArray(ox)) ts.forEach((t, k) => { const v = num(ox[k]); if (v !== null) oxidation[cleanSymbol(t)] = v; });
  let common = null;
  for (const tag of ["_chemical_name_common", "_chemical_name_mineral", "_chemical_formula_structural", "_chemical_formula_sum"]) {
    let v = block[tag];
    if (Array.isArray(v)) v = v[0];
    if (v && !["?", "."].includes(String(v).trim())) { common = String(v).split(/\s+/).join(" "); break; }
  }
  const stype = block["_chemical_name_structure_type"];
  if (typeof stype === "string" && stype.includes("6H")) warnings.push(`this is a 6H polytype cell (${stype}), not the common 2H wurtzite cell.`);
  const st = new Structure(common || name, cell, sites, symops, sg, oxidation, warnings, source);
  const code = block["_cod_database_code"];
  if (typeof code === "string" && /^\d+$/.test(code.trim())) st.codId = code.trim();
  st.citation = citationText(block);
  return st;
}
export function readCif(text, fileName = "") {
  const out = [], errors = [];
  for (const [name, block] of parseBlocks(text)) {
    try { out.push(structureFromBlock(name, block, fileName)); } catch (e) { errors.push(e.message); }
  }
  if (!out.length) throw new BuildError(errors[0] || "No data block was found in this file.");
  const fromName = codIdFromName(fileName);
  if (fromName) out[0].codId = fromName;
  if (out.length > 1) out[0].warnings.push(`the file holds ${out.length} structures; the first one is used.`);
  return out[0];
}

// ------------------------------------------------------------------ oxidation states
export function assumedOxidation(elements, given, counts) {
  const els = [...elements];
  if (given && els.every((e) => e in given)) return [Object.fromEntries(els.map((e) => [e, given[e]])), "file"];
  if (!els.some((e) => ANIONS.includes(e)) || els.some((e) => !(e in COMMON_OX))) return [{}, ""];
  const n = Object.fromEntries(els.map((e) => [e, counts ? counts.filter((x) => x === e).length : 1]));
  const combos = (k) => k === els.length ? [[]] : COMMON_OX[els[k]].flatMap((q) => combos(k + 1).map((r) => [q, ...r]));
  for (const combo of combos(0)) if (Math.abs(combo.reduce((s, q, i) => s + q * n[els[i]], 0)) < 1e-9) return [Object.fromEntries(els.map((e, i) => [e, combo[i]])), "assumed"];
  for (const e of els) {
    const rest = els.filter((x) => x !== e).reduce((s, x) => s + COMMON_OX[x][0] * n[x], 0);
    const avg = n[e] ? -rest / n[e] : null;
    if (avg !== null && Math.min(...COMMON_OX[e]) - 1e-9 <= avg && avg <= Math.max(...COMMON_OX[e]) + 1e-9) {
      const out = Object.fromEntries(els.map((x) => [x, COMMON_OX[x][0]])); out[e] = avg; return [out, "assumed"];
    }
  }
  return [Object.fromEntries(els.map((e) => [e, COMMON_OX[e][0]])), "assumed"];
}

// ------------------------------------------------------------------ bond table
const pairKey = (a, b) => (a < b ? `${a}-${b}` : `${b}-${a}`);
function pyRound2(x) { return Math.round(x * 100 + 1e-9 * Math.sign(x)) / 100; }
export function defaultRule(a, b, elements, ox) {
  const rmax = pyRound2(FACTOR * ((COVALENT[a] ?? 1.5) + (COVALENT[b] ?? 1.5)));
  const kinds = new Set(elements.map((e) => isAnion(e, ox)));
  const on = kinds.size === 2 ? isAnion(a, ox) !== isAnion(b, ox) : true;
  return [on, MIN_DIST, rmax];
}
export class BondTable {
  constructor(user = {}) { this.user = {}; for (const [k, v] of Object.entries(user || {})) this.user[pairKey(...k.split("-"))] = [!!v[0], +v[1], +v[2]]; this.elements = []; this.oxidation = {}; }
  setContext(elements, ox = {}) { this.elements = [...elements]; this.oxidation = { ...ox }; return this; }
  rule(a, b) {
    const k = pairKey(a, b);
    if (k in this.user) return [...this.user[k]];
    const els = this.elements.includes(a) && this.elements.includes(b) ? this.elements : [...new Set([a, b, ...this.elements])].sort();
    return defaultRule(a, b, els, this.oxidation);
  }
  setRule(a, b, on, lo, hi) { this.user[pairKey(a, b)] = [!!on, +lo, +hi]; }
  reset() { this.user = {}; }
  maxCutoff(els) { let m = 0; for (const a of els) for (const b of els) { const [on, , hi] = this.rule(a, b); if (on) m = Math.max(m, hi); } return m; }
  summary(els) { const out = []; els.forEach((a, i) => els.slice(i).forEach((b) => { const [on, , hi] = this.rule(a, b); if (on) out.push(`${a}–${b} ≤ ${hi.toFixed(2)} Å`); })); return out.join(",  ") || "no bonds"; }
  toJSON() { return { ...this.user }; }
  clone() { const t = new BondTable(this.user); t.setContext(this.elements, this.oxidation); return t; }
}
export function tableFor(struct, user) { return new BondTable(user).setContext(struct.elements, struct.oxidation); }

/** Bonded pairs (i<j) as Int32Array [i0,j0,i1,j1,...]; cell list, O(N). xyz: array of [x,y,z]. */
export function findPairs(xyz, els, table) {
  const n = xyz.length;
  if (n < 2) return new Int32Array(0);
  const species = [...new Set(els)], code = els.map((e) => species.indexOf(e)), ns = species.length;
  const LO = new Float64Array(ns * ns), HI = new Float64Array(ns * ns);
  let cut = 0;
  for (let a = 0; a < ns; a++) for (let b = 0; b < ns; b++) {
    const [on, lo, hi] = table.rule(species[a], species[b]);
    LO[a * ns + b] = lo; HI[a * ns + b] = on ? hi : 0; if (on) cut = Math.max(cut, hi);
  }
  if (cut <= 0) return new Int32Array(0);
  const cell = Math.max(cut, 1.0);
  let mn = [Infinity, Infinity, Infinity];
  for (const p of xyz) for (let k = 0; k < 3; k++) mn[k] = Math.min(mn[k], p[k]);
  const key = new Int32Array(n * 3); const dims = [0, 0, 0];
  for (let i = 0; i < n; i++) for (let k = 0; k < 3; k++) { const v = Math.floor((xyz[i][k] - mn[k]) / cell) + 1; key[i * 3 + k] = v; dims[k] = Math.max(dims[k], v + 2); }
  const lin = (x, y, z) => (x * dims[1] + y) * dims[2] + z;
  const boxes = new Map();
  for (let i = 0; i < n; i++) { const L = lin(key[i * 3], key[i * 3 + 1], key[i * 3 + 2]); let b = boxes.get(L); if (!b) boxes.set(L, (b = [])); b.push(i); }
  const out = [];
  for (let i = 0; i < n; i++) {
    const x = key[i * 3], y = key[i * 3 + 1], z = key[i * 3 + 2], p = xyz[i], ci = code[i];
    for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
      const b = boxes.get(lin(x + dx, y + dy, z + dz));
      if (!b) continue;
      for (const j of b) {
        if (j <= i) continue;
        const q = xyz[j], ex = p[0] - q[0], ey = p[1] - q[1], ez = p[2] - q[2];
        const d = Math.sqrt(ex * ex + ey * ey + ez * ez), k = ci * ns + code[j], hi = HI[k];
        if (hi > 0 && d >= LO[k] && d <= hi && d > 0.1) out.push(i, j);
      }
    }
  }
  return Int32Array.from(out);
}
export function coordination(n, pairs) { const c = new Int32Array(n); for (let k = 0; k < pairs.length; k++) c[pairs[k]]++; return c; }

// ------------------------------------------------------------------ the model
export class Cluster {
  constructor(els, xyz, tag, cellLines = [], note = "", real = null) {
    this.els = [...els]; this.xyz = xyz.map((p) => [...p]); this.tag = tag; this.cellLines = cellLines; this.note = note;
    this.real = real ? [...real] : Array(els.length).fill(true);
    this.shell = Array(els.length).fill(false); this.cap = Array(els.length).fill(false);
    this.pairs = new Int32Array(0); this.coord = new Int32Array(els.length); this.box = null; this.bondText = ""; this.origin = [0, 0, 0];
  }
  subset(keep) {
    const f = (a) => a.filter((_, i) => keep[i]);
    this.els = f(this.els); this.xyz = f(this.xyz); this.real = f(this.real); this.shell = f(this.shell); this.cap = f(this.cap);
  }
  reorder(idx) { for (const k of ["els", "xyz", "real", "shell", "cap"]) this[k] = idx.map((i) => this[k][i]); }
  get realEls() { return this.els.filter((_, i) => this.real[i]); }
  get realXyz() { return this.xyz.filter((_, i) => this.real[i]); }
  get elements() { return [...new Set(this.els)]; }
  get realElements() { return [...new Set(this.realEls)]; }
  formula() { const r = this.realEls; return this.realElements.map((e) => `${e}${r.filter((x) => x === e).length}`).join(""); }
  filename(ext = ".xyz") { return `${this.tag}_${this.formula()}${ext}`; }
  longest() {
    const p = this.realXyz, n = p.length;
    if (n < 2) return 0;
    if (this._longest && this._longest[0] === n) return this._longest[1];
    const c = [0, 1, 2].map((k) => p.reduce((s, q) => s + q[k], 0) / n);
    const dist = p.map((q) => norm(sub(q, c))), rmax = Math.max(...dist);
    const cand = new Set();
    for (let k = 0; k < 120; k++) {
      const z = 1 - (2 * (k + 0.5)) / 120, r = Math.sqrt(1 - z * z), th = Math.PI * (1 + Math.sqrt(5)) * (k + 0.5);
      const d = [r * Math.cos(th), r * Math.sin(th), z];
      let bi = 0, bv = -Infinity, si = 0, sv = Infinity;
      p.forEach((q, i) => { const v = dot(sub(q, c), d); if (v > bv) { bv = v; bi = i; } if (v < sv) { sv = v; si = i; } });
      cand.add(bi); cand.add(si);
    }
    const C = [...cand];
    let best = 0;
    for (const i of C) for (const j of C) best = Math.max(best, norm(sub(p[i], p[j])));
    const far = [];
    dist.forEach((d, i) => { if (d >= best - rmax - 1e-9) far.push(i); });
    for (let a = 0; a < far.length; a++) { const pa = p[far[a]]; for (let b = a + 1; b < far.length; b++) { const pb = p[far[b]], ex = pa[0] - pb[0], ey = pa[1] - pb[1], ez = pa[2] - pb[2], d2 = ex * ex + ey * ey + ez * ez; if (d2 > best * best) best = Math.sqrt(d2); } }
    this._longest = [n, best];
    return best;
  }
  setBonds(table) {
    this.pairs = findPairs(this.xyz, this.els, table);
    this.coord = coordination(this.els.length, this.pairs);
    this.bondText = table.summary(this.elements);
  }
  stats(ox = null, src = "") {
    const els = this.realElements, r = this.realEls, n = r.length;
    const L = [`${this.formula()}   (${n} atoms)`];
    const ghosts = this.real.filter((x) => !x).length;
    if (ghosts) L[0] += `  + ${ghosts} shown around the cell`;
    if (els.length === 2) { const a = r.filter((x) => x === els[0]).length, b = r.filter((x) => x === els[1]).length; if (b) L.push(`${els[0]} : ${els[1]} = ${(a / b).toFixed(3)}`); }
    const lg = this.longest();
    L.push(`Longest distance: ${lg.toFixed(2)} Å  (${(lg / 10).toFixed(2)} nm)`);
    let O = ox, S = src || "file";
    if (!(O && els.every((e) => e in O))) [O, S] = assumedOxidation(els, ox, r);
    if (O && els.every((e) => e in O) && Object.values(O).some((v) => v < 0)) {
      const q = r.reduce((s, e) => s + O[e], 0);
      L.push(`Net formal charge: ${q >= 0 ? "+" : ""}${+q.toFixed(3)}   (${S} oxidation states: ${els.map((e) => `${e} ${O[e] > 0 ? "+" : ""}${+O[e].toFixed(3)}`).join(", ")})`);
    }
    const ce = this.els.filter((_, i) => this.real[i] && this.cap[i]);
    if (ce.length) L.push("Capping atoms: " + [...new Set(ce)].map((e) => `${ce.filter((x) => x === e).length} ${e}`).join(", "));
    const sh = this.shell.filter((s, i) => s && this.real[i]).length;
    if (this.shell.some((s) => s)) L.push(`Shell atoms: ${sh}   core atoms: ${n - sh}`);
    L.push(`Bonds: ${this.pairs.length / 2}   (${this.bondText})`);
    for (const e of els) {
      const cn = [];
      this.els.forEach((x, i) => { if (x === e && this.real[i]) cn.push(this.coord[i]); });
      const ks = [...new Set(cn)].sort((a, b) => b - a);
      L.push(`${e} coordination: ${ks.map((k) => `${cn.filter((v) => v === k).length}×CN${k}`).join(", ")}`);
    }
    if (this.note) L.push(this.note);
    return L.join("\n");
  }
  toXYZ() {
    const p = this.realXyz, els = this.realEls, n = p.length;
    const c = [0, 1, 2].map((k) => (n ? p.reduce((s, q) => s + q[k], 0) / n : 0));
    const f = (v) => v.toFixed(6).padStart(12);
    return `${n}\n${this.formula()} ${this.tag}\n` + els.map((e, i) => `${e} ${f(p[i][0] - c[0])} ${f(p[i][1] - c[1])} ${f(p[i][2] - c[2])}`).join("\n") + "\n";
  }
}

// ------------------------------------------------------------------ crystal blocks
export function bulk(struct, centre, radius, withSite = false) {
  const L = struct.lattice, inv = struct.inv;
  const est = (4.19 * radius ** 3 / struct.volume) * struct.els.length;
  if (est > MAX_ATOMS * 2.5) throw new BuildError(`This would need about ${Math.round(est)} atoms, which is too large. Choose a smaller size.`);
  const cf = vecMat(centre, inv);
  const rng = [0, 1, 2].map((ax) => {
    const col = [inv[0][ax], inv[1][ax], inv[2][ax]], spacing = 1 / norm(col);
    const n = Math.ceil(radius / spacing) + 1, base = Math.floor(cf[ax]);
    return [base - n, base + n];
  });
  const els = [], xyz = [], sites = [], R2 = (radius + 1e-6) ** 2;
  struct.frac.forEach((f, a) => {
    for (let i = rng[0][0]; i <= rng[0][1]; i++) for (let j = rng[1][0]; j <= rng[1][1]; j++) for (let k = rng[2][0]; k <= rng[2][1]; k++) {
      const p = sub(vecMat([f[0] + i, f[1] + j, f[2] + k], L), centre);
      if (dot(p, p) <= R2) { xyz.push(p); els.push(struct.els[a]); sites.push(struct.siteOf[a]); }
    }
  });
  return withSite ? { els, xyz, sites } : { els, xyz };
}
export function bulkBox(struct, centre, axes, half) {
  const L = struct.lattice, inv = struct.inv;
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const sx of [-1, 1]) for (const sy of [-1, 1]) for (const sz of [-1, 1]) {
    const p = add(centre, add(add(mul(axes[0], sx * half[0]), mul(axes[1], sy * half[1])), mul(axes[2], sz * half[2])));
    const f = vecMat(p, inv);
    for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], f[k]); hi[k] = Math.max(hi[k], f[k]); }
  }
  const a = lo.map((v) => Math.floor(v) - 1), b = hi.map((v) => Math.ceil(v) + 1);
  if ((b[0] - a[0] + 1) * (b[1] - a[1] + 1) * (b[2] - a[2] + 1) * struct.els.length > MAX_ATOMS * 40) throw new BuildError("This shape is too large. Choose a smaller size.");
  const els = [], xyz = [], loc = [];
  struct.frac.forEach((f, s) => {
    for (let i = a[0]; i <= b[0]; i++) for (let j = a[1]; j <= b[1]; j++) for (let k = a[2]; k <= b[2]; k++) {
      const p = sub(vecMat([f[0] + i, f[1] + j, f[2] + k], L), centre);
      const q = [dot(p, axes[0]), dot(p, axes[1]), dot(p, axes[2])];
      if (Math.abs(q[0]) <= half[0] + 1e-6 && Math.abs(q[1]) <= half[1] + 1e-6 && Math.abs(q[2]) <= half[2] + 1e-6) { xyz.push(p); els.push(struct.els[s]); loc.push(q); }
    }
  });
  return { els, xyz, loc };
}
export function centreCart(struct, centre) {
  if (typeof centre === "number") { const c = centre >= 0 && centre < struct.sites.length ? centre : 0; return struct.cart(struct.sites[c][2]); }
  return struct.cart(centre);
}
const centreLabel = (struct, c) => (typeof c === "number" ? (c === 0 ? "" : `_c${struct.sites[c][1]}`) : `_c${c.map((v) => +v.toPrecision(3)).join("-")}`);
export const hklNormal = (struct, hkl) => unit(matVec(struct.inv, hkl));
export function equivalentHkl(struct, hkl) {
  const out = [];
  for (const [R] of struct.symops) {
    let Ri; try { Ri = inv3(R); } catch { continue; }
    const g = vecMat(hkl, Ri).map((v) => Math.round(v * 1e6) / 1e6 + 0);
    if (!out.some((o) => o.every((v, k) => Math.abs(v - g[k]) < 1e-4))) out.push(g);
  }
  return out;
}
let SPHERE_DIRS = null;
function bounded(normals) {
  if (!SPHERE_DIRS) SPHERE_DIRS = Array.from({ length: 3000 }, (_, k) => { const phi = Math.acos(1 - (2 * (k + 0.5)) / 3000), th = Math.PI * (1 + Math.sqrt(5)) * (k + 0.5); return [Math.cos(th) * Math.sin(phi), Math.sin(th) * Math.sin(phi), Math.cos(phi)]; });
  return SPHERE_DIRS.every((d) => normals.some((n) => dot(d, n) > 1e-6));
}
function polyVertices(normals, dists) {
  const verts = [], n = normals.length;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) {
    const A = [normals[i], normals[j], normals[k]];
    if (Math.abs(det3(A)) < 1e-8) continue;
    const v = matVec(inv3(A), [dists[i], dists[j], dists[k]]);
    if (normals.every((nn, m) => dot(nn, v) <= dists[m] + 1e-6)) verts.push(v);
  }
  return verts;
}
export function cutPlanes(struct, centre, normals, dists, tol = 1e-4) {
  if (normals.length < 4 || !bounded(normals)) throw new BuildError("These facets do not enclose a volume. Add more facets (or tick 'add symmetry-equivalent facets').");
  if (dists.some((d) => d <= 0)) throw new BuildError("Facet distances must be larger than zero.");
  const verts = polyVertices(normals, dists);
  if (verts.length < 4) throw new BuildError("These facets do not enclose a volume.");
  const radius = Math.max(...verts.map(norm));
  const b = bulk(struct, centre, radius), els = [], xyz = [];
  b.xyz.forEach((p, i) => { if (normals.every((n, m) => dot(p, n) <= dists[m] + tol)) { els.push(b.els[i]); xyz.push(p); } });
  return { els, xyz };
}
export function parseFacets(text) {
  const out = [];
  for (const raw of String(text).replace(/;/g, "\n").split("\n")) {
    const line = raw.split("#")[0].replace(/[,()]/g, " ").trim();
    if (!line) continue;
    const parts = line.split(/\s+/);
    if (parts.length !== 4) throw new BuildError(`Each line needs four numbers: h k l and a distance or energy.\nProblem line: ${raw.trim()}`);
    const v = parts.map(Number);
    if (v.some((x) => Number.isNaN(x))) throw new BuildError(`Cannot read this line: ${raw.trim()}`);
    if (v[0] === 0 && v[1] === 0 && v[2] === 0) throw new BuildError("(0 0 0) is not a valid facet.");
    out.push([[v[0], v[1], v[2]], v[3]]);
  }
  if (!out.length) throw new BuildError("Type at least one line: h k l distance.");
  return out;
}
export function fmt(x) { const s = (+x).toFixed(2).replace(/0+$/, "").replace(/\.$/, ""); return s.includes(".") ? s : s + ".0"; }
const nfmt = (x) => (+x).toFixed(2).replace(/0+$/, "").replace(/\.$/, "");
function checkSize(n) {
  if (n > MAX_ATOMS) throw new BuildError(`This model would have ${n} atoms (limit ${MAX_ATOMS}). Choose a smaller size.`);
  if (n === 0) throw new BuildError("No atoms fall inside this shape. Choose a larger size.");
}

// ------------------------------------------------------------------ tetrahedron
export const tetraValidRange = (N) => Math.max(0, Math.floor((3 * (N - 1)) / 4));
function tetraPoints(struct, N, t, e, term, minNb) {
  const zb = struct.zincblende();
  if (!zb) throw new BuildError("Exact tetrahedra need a zinc-blende type structure (cubic, two elements). Choose a zinc blende CIF, or use a facet-cut shape.");
  const [ea, eb] = struct.elements;
  term = term || ea;
  const other = term === ea ? eb : ea, sign = zb[term], a = struct.cell[0];
  const E = [[0, 0.5 * a, 0.5 * a], [0.5 * a, 0, 0.5 * a], [0.5 * a, 0.5 * a, 0]];
  if (N < 2) throw new BuildError("The edge length must be at least 2 atoms.");
  const M = N - 1, lim = t.map((x) => M - x), pset = new Set(), P = [];
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) for (let k = 0; k < N; k++) {
    const l = M - i - j - k;
    if (l < 0) continue;
    const b = [i, j, k, l];
    if (b.some((v, q) => v > lim[q])) continue;
    let bad = false;
    if (e > 0) for (let u = 0; u < 4 && !bad; u++) for (let v = u + 1; v < 4; v++) if (b[u] + b[v] > M - e) { bad = true; break; }
    if (bad) continue;
    pset.add(`${i},${j},${k}`); P.push([i, j, k]);
  }
  if (!P.length) throw new BuildError("This truncation removes every atom. Use a smaller truncation depth.");
  const Q = [];
  for (let i = -1; i < N; i++) for (let j = -1; j < N; j++) for (let k = -1; k < N; k++) {
    const nb = [[i, j, k], [i + 1, j, k], [i, j + 1, k], [i, j, k + 1]];
    if (nb.filter((q) => pset.has(q.join(","))).length >= minNb) Q.push([i, j, k]);
  }
  const toC = (ijk) => vecMat(ijk, E);
  const xyz = P.map(toC).concat(Q.map((q) => add(toC(q), [0.25 * a, 0.25 * a, 0.25 * a]))).map((p) => mul(p, sign));
  const els = Array(P.length).fill(term).concat(Array(Q.length).fill(other));
  return { els, xyz, step: mul(add(add(E[0], E[1]), E[2]), sign) };
}
export function buildTetra(struct, N, t = 0, e = 0, term = null, minNb = 4, shell = 0) {
  const tu = Array.isArray(t) ? t.map(Number) : [t, t, t, t].map(Number);
  const ea = struct.elements[0];
  term = term || ea; N = +N; e = +e; const s = +shell;
  let els, xyz, isShell;
  if (s > 0) {
    const tout = tu.map((x) => (x > 0 ? x + 2 * s : 0)), eout = e > 0 ? e + s : 0;
    const out = tetraPoints(struct, N + 4 * s, tout, eout, term, minNb), core = tetraPoints(struct, N, tu, e, term, minNb);
    const ck = new Set(core.xyz.map((p) => keyOf(add(p, mul(out.step, s)))));
    els = out.els; xyz = out.xyz; isShell = xyz.map((p) => !ck.has(keyOf(p)));
  } else { ({ els, xyz } = tetraPoints(struct, N, tu, e, term, minNb)); isShell = Array(els.length).fill(false); }
  let tag;
  if (tu.every((x) => x === 0) && e === 0) tag = `tetra_N${N}`;
  else if (new Set(tu).size === 1) tag = `trunc_N${N}_t${tu[0]}`;
  else tag = `trunc_N${N}_t${tu.join("-")}`;
  if (e) tag += `_e${e}`;
  if (term !== ea) tag += `_${term}term`;
  if (minNb !== 4) tag += `_m${minNb}`;
  const idx = els.map((_, i) => i).sort((a, b) => (els[a] !== ea) - (els[b] !== ea) || a - b);
  const c = new Cluster(idx.map((i) => els[i]), idx.map((i) => xyz[i]), tag);
  c.shell = idx.map((i) => isShell[i]);
  return c;
}

// ------------------------------------------------------------------ shapes cut from the bulk
export function plateAxes(struct) {
  const n = hklNormal(struct, [0, 0, 1]), a = unit(struct.lattice[0]);
  const u = unit(sub(a, mul(n, dot(a, n))));
  return [u, cross(n, u), n];
}
export const layerSpacing = (struct) => dot(struct.lattice[2], plateAxes(struct)[2]) / 2;
function platelet(struct, p, c) {
  const ml = +p.ml;
  if (ml < 0.5 || Math.abs(ml * 2 - Math.round(ml * 2)) > 1e-6) throw new BuildError("The thickness must be a whole or half number of monolayers (0.5, 1, 1.5, ...).");
  const np = Math.round(2 * ml), lx = +p.lx * 10, ly = +p.ly * 10;
  if (lx <= 0 || ly <= 0) throw new BuildError("The lateral sizes must be larger than zero.");
  const axes = plateAxes(struct), d = layerSpacing(struct), mc = Math.max(...struct.cell.slice(0, 3));
  const col = bulkBox(struct, c, axes, [mc, mc, (np + 4) * d]);
  const h = col.loc.map((q) => r2(q[2]));
  const planes = [...new Set(h)].sort((a, b) => a - b);
  const comp = new Map(planes.map((z) => [z, new Set()]));
  h.forEach((z, i) => comp.get(z).add(col.els[i]));
  const cations = struct.elements.filter((e) => !isAnion(e, struct.oxidation));
  const outer = p.outer || (cations.length ? cations : struct.elements)[0];
  let best = null;
  for (let i = 0; i + np <= planes.length; i++) {
    const w0 = planes[i], w1 = planes[i + np - 1];
    if (np % 2 === 1 && !comp.get(w0).has(outer)) continue;
    if (np % 2 === 0 && !comp.get(w0).has(outer) && !comp.get(w1).has(outer)) continue;
    const mid = Math.abs(w0 + w1);
    if (!best || mid < best[0] - 1e-6) best = [mid, w0, w1];
  }
  if (!best) throw new BuildError(`Could not find ${np} atomic layers for this structure.`);
  const [, h0, h1] = best, ht = (h1 - h0) / 2 + 0.05, mid = (h0 + h1) / 2;
  const b = bulkBox(struct, add(c, mul(axes[2], mid)), axes, [lx / 2, ly / 2, ht]);
  return { els: b.els, xyz: b.xyz.map((q) => add(q, mul(axes[2], mid))), tag: `platelet_${nfmt(ml)}ML_${nfmt(p.lx)}x${nfmt(p.ly)}nm` };
}
export function rodAxis(struct) { return struct.system === "cubic" ? unit([1, 1, 1]) : unit(struct.lattice[2]); }
function cut(struct, shape, p, c, grow = 0) {
  const fam = (hkl) => equivalentHkl(struct, hkl).map((g) => hklNormal(struct, g));
  const six = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
  const eight = []; for (const a of [1, -1]) for (const b of [1, -1]) for (const d of [1, -1]) eight.push([a, b, d]);
  let r;
  if (shape === "sphere") {
    const R = (+p.diameter * 10) / 2 + grow;
    if (R <= 0) throw new BuildError("The diameter must be larger than zero.");
    r = bulk(struct, c, R); r.tag = `sphere_D${fmt(p.diameter)}nm`;
  } else if (shape === "cube") {
    const h = (+p.edge * 10) / 2 + grow;
    r = cutPlanes(struct, c, six.map((v) => hklNormal(struct, v)), Array(6).fill(h)); r.tag = `cube_L${fmt(p.edge)}nm`;
  } else if (shape === "octa") {
    const d = (+p.edge * 10) / Math.sqrt(6) + grow;
    r = cutPlanes(struct, c, eight.map((v) => hklNormal(struct, v)), Array(8).fill(d)); r.tag = `octa_L${fmt(p.edge)}nm`;
  } else if (shape === "cubo") {
    const h = (+p.width * 10) / 2, ratio = +p.ratio;
    r = cutPlanes(struct, c, six.concat(eight).map((v) => hklNormal(struct, v)), Array(6).fill(h + grow).concat(Array(8).fill(h * ratio + grow)));
    r.tag = `cubo_W${fmt(p.width)}nm_r${fmt(ratio)}`;
  } else if (shape === "prism") {
    const rr = (+p.diameter * 10) / 2 + grow, half = (+p.length * 10) / 2 + grow;
    let axis, v0;
    if (struct.system === "cubic") { axis = unit([1, 1, 1]); v0 = unit([1, -1, 0]); }
    else { axis = unit(struct.lattice[2]); v0 = hklNormal(struct, [1, 0, 0]); v0 = unit(sub(v0, mul(axis, dot(v0, axis)))); }
    const w = cross(axis, v0), n = [];
    for (let k = 0; k < 6; k++) { const ang = (k * 60 * Math.PI) / 180; n.push(add(mul(v0, Math.cos(ang)), mul(w, Math.sin(ang)))); }
    n.push(axis, mul(axis, -1));
    r = cutPlanes(struct, c, n, Array(6).fill(rr).concat([half, half])); r.tag = `prism_D${fmt(p.diameter)}nm_L${fmt(p.length)}nm`;
  } else if (shape === "facets") {
    const normals = [], dists = [];
    for (const [hkl, d] of parseFacets(p.facets)) for (const nn of p.symmetry !== false ? fam(hkl) : [hklNormal(struct, hkl)]) { normals.push(nn); dists.push(d + grow); }
    r = cutPlanes(struct, c, normals, dists); r.tag = `facets_${p.name || "custom"}`;
  } else if (shape === "platelet") {
    if (grow > 0) throw new BuildError("Core/shell is not available for platelets; use a sphere, rod or facet shape.");
    r = platelet(struct, p, c);
  } else if (shape === "wulff") {
    const fams = parseFacets(p.wulff);
    if (fams.some(([, g]) => g <= 0)) throw new BuildError("Each line needs a real plane and an energy larger than zero.");
    const gmin = Math.min(...fams.map((f) => f[1])), half = (+p.size * 10) / 2;
    if (half <= 0) throw new BuildError("The size must be larger than zero.");
    const normals = [], dists = [];
    for (const [hkl, g] of fams) for (const h of equivalentHkl(struct, hkl)) { normals.push(hklNormal(struct, h)); dists.push((half * g) / gmin + grow); }
    r = cutPlanes(struct, c, normals, dists); r.tag = `wulff_${nfmt(p.size)}nm`;
  } else throw new BuildError(`Unknown shape: ${shape}`);
  return r;
}
export function buildCut(struct, shape, p, centre = 0, shell = 0) {
  const c = centreCart(struct, centre);
  const r = cut(struct, shape, p, c, shell);
  let isShell = Array(r.els.length).fill(false);
  if (shell > 0) { const core = new Set(cut(struct, shape, p, c).xyz.map(keyOf)); isShell = r.xyz.map((q) => !core.has(keyOf(q))); }
  checkSize(r.els.length);
  const order = Object.fromEntries(struct.elements.map((e, k) => [e, k]));
  const idx = r.els.map((_, i) => i).sort((a, b) => order[r.els[a]] - order[r.els[b]] || a - b);
  const cl = new Cluster(idx.map((i) => r.els[i]), idx.map((i) => r.xyz[i]), r.tag + centreLabel(struct, centre));
  cl.shell = idx.map((i) => isShell[i]);
  return cl;
}

// ------------------------------------------------------------------ perovskite cube
export function perovskiteRoles(struct) {
  const els = struct.elements;
  if (els.length !== 3) return null;
  const cnt = Object.fromEntries(els.map((e) => [e, struct.els.filter((x) => x === e).length]));
  const m = Math.min(...Object.values(cnt));
  const xs = els.filter((e) => cnt[e] === 3 * m), rest = els.filter((e) => cnt[e] === m);
  if (xs.length !== 1 || rest.length !== 2) return null;
  const X = xs[0], near = {};
  for (const e of rest) {
    const b = bulk(struct, struct.cart(struct.frac[struct.els.indexOf(e)]), 5.5);
    const d = b.xyz.filter((_, i) => b.els[i] === X).map(norm);
    near[e] = d.length ? Math.min(...d) : 99;
  }
  const B = rest.reduce((a, b) => (near[b] < near[a] ? b : a));
  return [rest.find((e) => e !== B), B, X];
}
function solve3(H, v) { return matVec(inv3(H), v); }
export function buildPcube(struct, n, term = "AX", shell = 0) {
  const roles = perovskiteRoles(struct);
  if (!roles) throw new BuildError("Perovskite cubes need an ABX3 perovskite structure (three elements, 1:1:3).");
  const [A, B, X] = roles;
  n = +n; const s = +shell;
  if (n < 1) throw new BuildError("The cube needs at least 1 octahedron per edge.");
  const nt = n + 2 * s, c0 = struct.cart(struct.frac[struct.els.indexOf(B)]);
  const b9 = bulk(struct, c0, 9.0);
  const bb = b9.xyz.filter((q, i) => b9.els[i] === B && norm(q) > 0.5), d = bb.map(norm), dmin = Math.min(...d);
  const near = bb.filter((_, i) => d[i] < dmin * 1.25), v1 = near[0];
  const rest = near.filter((v) => Math.abs(dot(v, v1)) < 0.5 * norm(v) * norm(v1));
  if (rest.length < 2) throw new BuildError("Could not find the pseudo-cubic B–B directions of this structure.");
  const v2 = rest[0], v3 = rest.filter((v) => Math.abs(dot(v, v2)) < 0.5 * norm(v) * norm(v2))[0];
  const H = [[v1[0] / 2, v2[0] / 2, v3[0] / 2], [v1[1] / 2, v2[1] / 2, v3[1] / 2], [v1[2] / 2, v2[2] / 2, v3[2] / 2]];
  const Hsum = [H[0][0] + H[0][1] + H[0][2], H[1][0] + H[1][1] + H[1][2], H[2][0] + H[2][1] + H[2][2]];
  const centre = nt % 2 === 0 ? add(c0, Hsum) : c0;
  const radius = ((nt + 2) * dmin * Math.sqrt(3)) / 2 + 2;
  const blk = bulk(struct, centre, radius);
  const Hi = inv3(H);
  const q = blk.xyz.map((p) => matVec(Hi, p).map((v) => Math.round(v)));
  const m = q.map((v) => Math.max(...v.map(Math.abs)));
  const lim = (e, nn) => (e === B ? nn - 1 : e === X ? nn : term === "AX" ? nn : nn - 2);
  const keep = blk.els.map((e, i) => m[i] <= lim(e, nt));
  const els = blk.els.filter((_, i) => keep[i]), xyz = blk.xyz.filter((_, i) => keep[i]), mm = m.filter((_, i) => keep[i]);
  const isShell = els.map((e, i) => s > 0 && mm[i] > lim(e, n));
  checkSize(els.length);
  const order = Object.fromEntries(struct.elements.map((e, k) => [e, k]));
  const idx = els.map((_, i) => i).sort((a, b) => order[els[a]] - order[els[b]] || a - b);
  const cl = new Cluster(idx.map((i) => els[i]), idx.map((i) => xyz[i]), `pcube_n${n}_${term === "AX" ? A + X : B + X + "2"}term`);
  cl.shell = idx.map((i) => isShell[i]);
  return cl;
}

// ------------------------------------------------------------------ unit cells
export function buildSupercell(struct, na, nb, nc, table, boundary = true, neighbours = true) {
  na = +na; nb = +nb; nc = +nc;
  if (Math.min(na, nb, nc) < 1) throw new BuildError("The number of cells must be at least 1.");
  if (struct.els.length * na * nb * nc > MAX_ATOMS) throw new BuildError("This supercell is too large.");
  const L = struct.lattice, n = [na, nb, nc], tol = 1e-3, els = [], xyz = [], kind = [];
  for (let i = -1; i <= na; i++) for (let j = -1; j <= nb; j++) for (let k = -1; k <= nc; k++)
    struct.frac.forEach((f, a) => {
      const g = [f[0] + i, f[1] + j, f[2] + k];
      let kd = 2;
      if (g.every((v, q) => v >= -tol && v < n[q] - tol)) kd = 0; else if (g.every((v, q) => v >= -tol && v <= n[q] + tol)) kd = 1;
      els.push(struct.els[a]); xyz.push(vecMat(g, L)); kind.push(kd);
    });
  const show = kind.map((k) => k === 0 || (boundary && k === 1));
  if (neighbours) {
    const pairs = findPairs(xyz, els, table), inner = [...show];
    for (let p = 0; p < pairs.length; p += 2) { const a = pairs[p], b = pairs[p + 1]; if (inner[a] && kind[b] !== 0) show[b] = true; if (inner[b] && kind[a] !== 0) show[a] = true; }
  }
  const lines = [];
  for (let ax = 0; ax < 3; ax++) {
    const o1 = (ax + 1) % 3, o2 = (ax + 2) % 3;
    for (let u = 0; u <= n[o1]; u++) for (let v = 0; v <= n[o2]; v++) { const st = add(mul(L[o1], u), mul(L[o2], v)); lines.push([st, add(st, mul(L[ax], n[ax]))]); }
  }
  const order = Object.fromEntries(struct.elements.map((e, k) => [e, k]));
  const idx = els.map((_, i) => i).sort((a, b) => (kind[a] !== 0) - (kind[b] !== 0) || order[els[a]] - order[els[b]] || a - b).filter((i) => show[i]);
  const c = new Cluster(idx.map((i) => els[i]), idx.map((i) => xyz[i]), `cell_${na}x${nb}x${nc}`, lines, "", idx.map((i) => kind[i] === 0));
  c.box = L.map((v, k) => mul(v, n[k]));
  return c;
}

// ------------------------------------------------------------------ twinned metal clusters
function metal(struct, what) {
  if (struct.elements.length !== 1) throw new BuildError(`${what} are made for one-element metals such as Au, Ag, Pt, Pd or Cu.`);
  return [struct.elements[0], struct.bondLength()];
}
function uniq(pts) { const seen = new Set(), out = []; for (const p of pts) { const k = keyOf(p); if (!seen.has(k)) { seen.add(k); out.push(p); } } return out; }
export function icosahedron(struct, shells) {
  const [el, d] = metal(struct, "Icosahedra"), k = +shells;
  if (k < 1 || k > 15) throw new BuildError("Choose 1 to 15 shells.");
  const g = (1 + Math.sqrt(5)) / 2, V = [];
  for (const s1 of [-1, 1]) for (const s2 of [-1, 1]) V.push([0, s1, s2 * g], [s1, s2 * g, 0], [s2 * g, 0, s1]);
  const Vh = V.map((v) => mul(v, 0.5)), faces = [];
  for (let i = 0; i < 12; i++) for (let j = i + 1; j < 12; j++) for (let l = j + 1; l < 12; l++)
    if ([[i, j], [j, l], [i, l]].every(([a, b]) => Math.abs(norm(sub(Vh[a], Vh[b])) - 1) < 1e-6)) faces.push([i, j, l]);
  const pts = [[0, 0, 0]];
  for (let s = 1; s <= k; s++) for (const [i, j, l] of faces) {
    const A = mul(Vh[i], s), B = mul(Vh[j], s), C = mul(Vh[l], s);
    for (let a = 0; a <= s; a++) for (let b = 0; b <= s - a; b++) pts.push(add(A, add(mul(sub(B, A), a / s), mul(sub(C, A), b / s))));
  }
  const xyz = uniq(pts.map((p) => mul(p, d)));
  return new Cluster(Array(xyz.length).fill(el), xyz, `icosa_${k}shells`);
}
export function decahedron(struct, n) {
  const [el, d] = metal(struct, "Decahedra");
  n = +n;
  if (n < 2 || n > 30) throw new BuildError("Choose 2 to 30 atoms per edge.");
  const m = n - 1, h = (m * d) / 2, R = (m * d) / (2 * Math.sin((36 * Math.PI) / 180));
  const top = [0, 0, h], bot = [0, 0, -h], eq = [0, 72, 144, 216, 288].map((t) => [R * Math.cos((t * Math.PI) / 180), R * Math.sin((t * Math.PI) / 180), 0]);
  const pts = [];
  for (let q = 0; q < 5; q++) {
    const P = [top, bot, eq[q], eq[(q + 1) % 5]];
    for (let i = 0; i < n; i++) for (let j = 0; j < n - i; j++) for (let k = 0; k < n - i - j; k++) {
      const l = m - i - j - k;
      pts.push(mul(add(add(mul(P[0], i), mul(P[1], j)), add(mul(P[2], k), mul(P[3], l))), 1 / m));
    }
  }
  const xyz = uniq(pts);
  return new Cluster(Array(xyz.length).fill(el), xyz, `deca_N${n}`);
}

// ------------------------------------------------------------------ core/shell, dot-in-rod, doping
function roles(els, ox) { const an = els.filter((e) => isAnion(e, ox)), ca = els.filter((e) => !isAnion(e, ox)); return an.length && ca.length ? ca.concat(an) : [...els]; }
export function applyShellElements(c, struct, shellStruct) {
  if (!c.shell.some(Boolean)) return;
  const core = struct.elements, sh = shellStruct.elements;
  if (core.length !== sh.length) throw new BuildError(`The shell structure must have as many elements as the core (${core.length}).`);
  const rc = roles(core, struct.oxidation), rs = roles(sh, shellStruct.oxidation), m = Object.fromEntries(rc.map((e, i) => [e, rs[i]]));
  c.els = c.els.map((e, i) => (c.shell[i] ? m[e] : e));
  const rank = Object.fromEntries([...new Set(core.concat(sh))].map((e, k) => [e, k]));
  c.reorder(c.els.map((_, i) => i).sort((a, b) => rank[c.els[a]] - rank[c.els[b]] || a - b));
}
export function dotInRod(core, rod, p) {
  if (!rod) throw new BuildError("Choose the rod material (for example CdS wurtzite).");
  if (rod.elements.length !== core.elements.length) throw new BuildError(`The rod material must have as many elements as the core (${core.elements.length}).`);
  const dcore = +p.core * 10;
  if (dcore <= 0) throw new BuildError("The core diameter must be larger than zero.");
  if (dcore > +p.diameter * 10) throw new BuildError("The core is wider than the rod.");
  const c = buildCut(rod, "prism", { diameter: p.diameter, length: p.length }, 0);
  const ax = rodAxis(rod), t = c.xyz.map((q) => dot(q, ax));
  const tmin = Math.min(...t), tmax = Math.max(...t), z0 = tmin + ((tmax - tmin) * +p.pos) / 100;
  const inCore = c.xyz.map((q, i) => { const rad = norm(sub(q, mul(ax, t[i]))); return rad * rad + (t[i] - z0) ** 2 <= (dcore / 2) ** 2 + 1e-6; });
  if (!inCore.some(Boolean)) throw new BuildError("No atoms fall inside the core. Make the core larger.");
  c.shell = inCore;
  applyShellElements(c, rod, core);
  c.shell = c.shell.map((s) => !s);
  const rank = Object.fromEntries([...new Set(core.elements.concat(rod.elements))].map((e, k) => [e, k]));
  c.reorder(c.els.map((_, i) => i).sort((a, b) => rank[c.els[a]] - rank[c.els[b]] || a - b));
  c.tag = `dotrod_D${nfmt(p.diameter)}nm_L${nfmt(p.length)}nm_core${nfmt(p.core)}nm_at${nfmt(p.pos)}pc_${core.elements.join("")}in${rod.elements.join("")}`;
  return c;
}
export function mulberry32(seed) { let a = seed >>> 0; return () => { a = (a + 0x6d2b79f5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
export function applyDoping(c, from, to, fraction, where = "all", seed = 1) {
  if (!from || !to || fraction <= 0) return 0;
  let cand = c.els.map((e, i) => (e === from && c.real[i] ? i : -1)).filter((i) => i >= 0);
  if (!cand.length) throw new BuildError(`There is no ${from} in this model to replace.`);
  if (where === "surface" || where === "interior") { const full = Math.max(...cand.map((i) => c.coord[i])); cand = cand.filter((i) => (c.coord[i] < full) === (where === "surface")); }
  else if (where === "core") cand = cand.filter((i) => !c.shell[i]);
  else if (where === "shell") cand = cand.filter((i) => c.shell[i]);
  const k = Math.round(fraction * cand.length);
  if (!k) return 0;
  const rnd = mulberry32(seed * 2654435761);
  for (let i = cand.length - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); [cand[i], cand[j]] = [cand[j], cand[i]]; }
  for (const i of cand.slice(0, k)) c.els[i] = to;
  return k;
}

// ------------------------------------------------------------------ stacking sequences
export const PRESETS = [["As in the file", ""], ["Zinc blende (ABC)", "ABC"], ["Wurtzite (AB)", "AB"], ["4H (ABCB)", "ABCB"], ["6H (ABCACB)", "ABCACB"],
  ["Twin plane (zinc blende)", "ABCABCABCABCACBACBACBACB"], ["Stacking fault (zinc blende)", "ABCABCABCABCBCABCABCABC"], ["Stacking fault (wurtzite)", "ABABABABABCBCBCBCBCB"]];
export function checkSequence(seq) {
  const s = String(seq).toUpperCase().replace(/\s/g, "");
  if (s.length < 2 || /[^ABC]/.test(s)) throw new BuildError("A stacking sequence uses only the letters A, B and C, for example ABCABC.");
  for (let i = 0; i < s.length; i++) if (s[i] === s[(i + 1) % s.length]) throw new BuildError(`Two neighbouring layers cannot be in the same position (${s[i]}${s[i]} at layer ${i + 1}${i === s.length - 1 ? ", counting the repeat from the end to the start" : ""}).`);
  return s;
}
export function stackedStructure(struct, seq) {
  seq = checkSequence(seq);
  let ah, dz;
  if (struct.zincblende()) { const a = struct.cell[0]; ah = a / Math.SQRT2; dz = a / Math.sqrt(3); }
  else if (struct.wurtziteIdealZ()) { ah = struct.cell[0]; dz = struct.cell[2] / 2; }
  else throw new BuildError("Stacking sequences work for zinc blende and wurtzite structures (two elements, four bonds per atom).");
  const els = struct.elements, an = els.filter((e) => isAnion(e, struct.oxidation));
  const [cat, anion] = !an.length || an[0] === els[1] ? [els[0], els[1]] : [els[1], els[0]];
  const pos = { A: [0, 0], B: [1 / 3, 2 / 3], C: [2 / 3, 1 / 3] }, n = seq.length, sites = [];
  [...seq].forEach((ch, k) => { const [x, y] = pos[ch]; sites.push([`${cat}${k + 1}`, cat, [x, y, k / n], 1], [`${anion}${k + 1}`, anion, [x, y, (k + 0.75) / n], 1]); });
  const s = new Structure(`${struct.name}, stacking ${seq}`, [ah, ah, n * dz, 90, 90, 120], sites, [[[[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0, 0, 0]]], `P 1 (stacking ${seq})`, { ...struct.oxidation }, [], struct.source);
  s.codId = struct.codId; s.citation = struct.citation; s.stacking = seq;
  return s;
}

// ------------------------------------------------------------------ capping atoms
function crystalShift(c, struct) {
  const idx = c.els.map((e, i) => (c.real[i] && !c.shell[i] && struct.elements.includes(e) ? i : -1)).filter((i) => i >= 0);
  if (!idx.length) return null;
  const test = idx.filter((_, k) => k % Math.max(1, Math.floor(idx.length / 25)) === 0).slice(0, 25), i0 = idx[0];
  const onSite = (i, t) => {
    const f = vecMat(add(c.xyz[i], t), struct.inv);
    return struct.frac.some((g, k) => struct.els[k] === c.els[i] && g.every((v, q) => { const d = mod1(f[q] - v); return Math.min(d, 1 - d) < 2e-3; }));
  };
  for (let k = 0; k < struct.frac.length; k++) {
    if (struct.els[k] !== c.els[i0]) continue;
    const t = sub(struct.cart(struct.frac[k]), c.xyz[i0]);
    if (test.every((i) => onSite(i, t))) return t;
  }
  return null;
}
export function passivate(c, struct, table, capCation = "Cl", capAnion = "H") {
  capCation = (capCation || "").trim(); capAnion = (capAnion || "").trim();
  if (!capCation && !capAnion) return 0;
  const t = crystalShift(c, struct);
  if (!t) throw new BuildError("Capping needs atoms on crystal sites, so it is not available for icosahedra, decahedra and scaled models.");
  const real = c.els.map((_, i) => i).filter((i) => c.real[i]), xyz = real.map((i) => add(c.xyz[i], t));
  const cutoff = table.maxCutoff(struct.elements) + 0.3;
  const lo = [0, 1, 2].map((k) => Math.min(...xyz.map((p) => p[k])) - cutoff), hi = [0, 1, 2].map((k) => Math.max(...xyz.map((p) => p[k])) + cutoff);
  const ctr = lo.map((v, k) => (v + hi[k]) / 2);
  const b = bulkBox(struct, ctr, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], hi.map((v, k) => (v - lo[k]) / 2));
  const bx = b.xyz.map((q) => add(q, ctr));
  const key = (q) => `${Math.round(q[0] / 0.1)},${Math.round(q[1] / 0.1)},${Math.round(q[2] / 0.1)}`;
  const inside = new Map(real.map((j, k) => [key(xyz[k]), j]));
  const member = bx.map((q) => inside.has(key(q)));
  const pairs = findPairs(bx, b.els, table), wanted = new Map();
  for (let p = 0; p < pairs.length; p += 2) {
    let i = pairs[p], j = pairs[p + 1];
    if (member[i] === member[j]) continue;
    if (!member[i]) [i, j] = [j, i];
    const ci = inside.get(key(bx[i])), el = c.els[ci], cap = isAnion(el, table.oxidation) ? capAnion : capCation;
    if (!cap) continue;
    const v = unit(sub(bx[j], bx[i])), dist = (COVALENT[el] ?? 1.5) + (COVALENT[cap] ?? 1.0);
    if (!wanted.has(j)) wanted.set(j, []);
    wanted.get(j).push([cap, add(c.xyz[ci], mul(v, dist))]);
  }
  const ne = [], nx = [];
  for (const [j, caps] of wanted) {
    const same = caps.every(([cp]) => cp === caps[0][0]);
    let close = false;
    for (let a = 0; a < caps.length; a++) for (let q = a + 1; q < caps.length; q++) if (norm(sub(caps[a][1], caps[q][1])) < 1.2) close = true;
    if (close && same) { ne.push(caps[0][0]); nx.push(sub(bx[j], t)); } else for (const [cp, q] of caps) { ne.push(cp); nx.push(q); }
  }
  if (!ne.length) return 0;
  c.els.push(...ne); c.xyz.push(...nx); c.real.push(...ne.map(() => true)); c.shell.push(...ne.map(() => false)); c.cap.push(...ne.map(() => true));
  return ne.length;
}

// ------------------------------------------------------------------ pruning and the one entry point
export function pruneMask(els, xyz, table, minBonds) {
  const keep = Array(els.length).fill(true);
  if (minBonds <= 0) return keep;
  const pairs = findPairs(xyz, els, table);
  for (;;) {
    const cn = new Int32Array(els.length);
    for (let p = 0; p < pairs.length; p += 2) if (keep[pairs[p]] && keep[pairs[p + 1]]) { cn[pairs[p]]++; cn[pairs[p + 1]]++; }
    let any = false;
    for (let i = 0; i < els.length; i++) if (keep[i] && cn[i] < minBonds) { keep[i] = false; any = true; }
    if (!any) break;
  }
  return keep;
}

export function build(struct, shape, p, table = null, other = null) {
  table = table || tableFor(struct);
  let shell = other && p.shell ? +p.shell : 0, c;
  if (shape === "tetra") c = buildTetra(struct, +p.N, p.t ?? 0, +(p.e || 0), p.term, +(p.min_nb || 4), Math.round(shell));
  else if (shape === "pcube") c = buildPcube(struct, +p.n, p.pterm || "AX", Math.round(shell));
  else if (shape === "supercell") c = buildSupercell(struct, p.na, p.nb, p.nc, table, p.boundary !== false, p.neighbours !== false);
  else if (shape === "icosa" || shape === "deca") { c = shape === "icosa" ? icosahedron(struct, p.shells) : decahedron(struct, p.n); checkSize(c.els.length); shell = 0; }
  else if (shape === "dotrod") {
    c = dotInRod(struct, other, p); checkSize(c.els.length);
    table.setContext([...new Set(struct.elements.concat(other.elements))], { ...other.oxidation, ...struct.oxidation }); shell = 0;
  } else c = buildCut(struct, shape, p, p.centre ?? 0, shell * 10);
  if (struct.stacking) c.tag += "_stack" + struct.stacking;
  if (shell && c.shell.some(Boolean)) {
    applyShellElements(c, struct, other);
    c.tag += `_shell${other.elements.join("")}${["tetra", "pcube"].includes(shape) ? Math.round(shell) + "ML" : fmt(shell) + "nm"}`;
    table.setContext([...new Set(struct.elements.concat(other.elements))], { ...other.oxidation, ...struct.oxidation });
  }
  const mb = +(p.prune || 0);
  if (mb > 0 && shape !== "supercell") {
    const before = c.els.length;
    c.subset(pruneMask(c.els, c.xyz, table, mb));
    if (!c.els.length) throw new BuildError("Every atom was removed by the 'minimum bonds' rule. Lower it or enlarge the shape.");
    if (before !== c.els.length) c.note = `${before - c.els.length} under-coordinated atoms removed.`;
  }
  const cp = p.caps;
  if (cp && (cp.cation || cp.anion)) {
    const k = passivate(c, struct, table, cp.cation || "", cp.anion || "");
    if (k) {
      c.tag += "_cap" + [cp.cation, cp.anion].filter(Boolean).join("");
      table.setContext([...new Set(table.elements.concat([cp.cation, cp.anion].filter(Boolean)))], table.oxidation);
      c.note = (c.note ? c.note + "\n" : "") + `${k} capping atoms added on dangling bonds.`;
    }
  }
  const rx = c.realXyz, nr = rx.length, shift = [0, 1, 2].map((k) => rx.reduce((s, q) => s + q[k], 0) / nr);
  c.xyz = c.xyz.map((q) => sub(q, shift));
  c.origin = mul(shift, -1);
  c.cellLines = c.cellLines.map(([a, b]) => [sub(a, shift), sub(b, shift)]);
  const sc = +(p.scale ?? 100);
  if (Math.abs(sc - 100) > 1e-9) {
    const f = sc / 100;
    c.xyz = c.xyz.map((q) => mul(q, f));
    c.cellLines = c.cellLines.map(([a, b]) => [mul(a, f), mul(b, f)]);
    if (c.box) { c.box = c.box.map((v) => mul(v, f)); c.origin = mul(c.origin, f); }
    const txt = fmt(sc); c.tag += "_x" + (txt.endsWith(".0") ? txt.slice(0, -2) : txt);
  }
  c.setBonds(table);
  const dp = p.dope;
  if (dp && dp.to && +dp.frac > 0) {
    const k = applyDoping(c, dp.from, dp.to, +dp.frac, dp.where || "all", dp.seed || 1);
    if (k) {
      c.tag += `_${dp.to}${(dp.where || "all") === "all" ? "" : dp.where.slice(0, 4)}${fmt(100 * dp.frac).replace(".0", "")}pc`;
      if ((dp.seed || 1) !== 1) c.tag += `_seed${dp.seed}`;
      table.setContext([...new Set(table.elements.concat([dp.to]))], table.oxidation);
      c.setBonds(table);
      c.note = (c.note ? c.note + "\n" : "") + `${k} ${dp.from} replaced by ${dp.to} (random, seed ${dp.seed || 1}).`;
    }
  }
  return c;
}

// ------------------------------------------------------------------ deleting atoms
export function parseHkl(text) {
  let nums = String(text).replace(/,/g, " ").match(/-?\d+(?:\.\d+)?/g) || [];
  if (nums.length !== 3) nums = String(text).match(/-?\d/g) || [];
  if (nums.length !== 3) throw new BuildError("Type a plane as three numbers h k l, for example 1 1 0 or 1-10.");
  const hkl = nums.map(Number);
  if (hkl.every((v) => v === 0)) throw new BuildError("(0 0 0) is not a plane.");
  return hkl;
}
export const hklLabel = (hkl) => hkl.map((v) => (Number.isInteger(v) ? String(v) : String(v))).join("");
export function applyEdits(base, edits, normalOf, table) {
  const c = Object.assign(Object.create(Object.getPrototypeOf(base)), base);
  for (const k of ["els", "real", "shell", "cap"]) c[k] = [...base[k]];
  c.xyz = base.xyz.map((q) => [...q]); c._longest = null;
  const n = c.els.length, keep = Array(n).fill(true), index = new Map(c.xyz.map((q, i) => [keyOf(q), i]));
  let missing = 0, ndel = 0; const cuts = [];
  for (const ed of edits) {
    if (ed.type === "atoms") for (const k of ed.keys) { const i = index.get(keyOf(k)); if (i === undefined || !keep[i]) { missing++; continue; } keep[i] = false; ndel += c.real[i] ? 1 : 0; }
    else if (ed.type === "plane") {
      const nv = normalOf(ed.hkl);
      c.xyz.forEach((q, i) => { const d = dot(q, nv); if (keep[i] && (ed.side === "behind" ? d < ed.d - 1e-3 : d > ed.d + 1e-3)) keep[i] = false; });
      let dt = fmt(ed.d); if (dt.endsWith(".0")) dt = dt.slice(0, -2);
      cuts.push(`${ed.side === "behind" ? "back" : ""}${hklLabel(ed.hkl)}at${dt}A`);
    }
  }
  if (!keep.some((k, i) => k && c.real[i])) throw new BuildError("These deletions would remove every atom.");
  const removed = keep.filter((k, i) => !k && c.real[i]).length;
  c.subset(keep);
  if (ndel) c.tag += `_del${ndel}`;
  for (const ct of cuts) c.tag += "_cut" + ct;
  c.setBonds(table);
  if (removed) c.note = (c.note ? c.note + "\n" : "") + `${removed} atoms deleted by hand or by plane cuts.`;
  return [c, missing];
}
