// node tests/web/check_golden.mjs : the web app must give the same atoms as the Python app.
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import path from "node:path";
const here = path.dirname(fileURLToPath(import.meta.url));
const core = await import(path.join(here, "../../web/js/core.js"));
const { CIFS } = await import(path.join(here, "../../web/js/data.js"));
const gold = JSON.parse(readFileSync(path.join(here, "golden.json"), "utf8"));
const texts = Object.fromEntries(CIFS);
const load = (n) => core.readCif(texts[n], n);
let bad = 0;
for (const [name, g] of Object.entries(gold.cifs)) {
  const s = load(name), t = core.tableFor(s), [rep, notes] = s.bondReport(t);
  const probs = [];
  if (s.els.length !== g.n) probs.push(`atoms ${s.els.length} vs ${g.n}`);
  if (s.formula() !== g.formula) probs.push(`formula ${s.formula()} vs ${g.formula}`);
  if (JSON.stringify(rep) !== JSON.stringify(g.report)) probs.push(`report\n  ${rep.join("\n  ")}\nvs\n  ${g.report.join("\n  ")}`);
  if (JSON.stringify(notes) !== JSON.stringify(g.notes)) probs.push(`notes ${notes} vs ${g.notes}`);
  if (!!s.zincblende() !== g.zb) probs.push("zincblende");
  if (s.codId !== g.cod) probs.push(`cod ${s.codId} vs ${g.cod}`);
  if (s.citation !== g.citation) probs.push(`citation ${s.citation} vs ${g.citation}`);
  if (s.name !== g.name) probs.push(`name ${s.name} vs ${g.name}`);
  if (probs.length) { bad++; console.log("CIF", name, probs.join("; ")); }
}
const k = (a) => `${a[0]} ${a.slice(1).map((v) => (Math.round(v * 1000) / 1000 + 0).toFixed(3)).join(" ")}`;
for (const g of gold.cases) {
  const [name, shape, p0, otherName] = g.case;
  let s = load(name); const p = { ...p0 };
  if (p._stack) { s = core.stackedStructure(s, p._stack); delete p._stack; }
  const other = otherName ? load(otherName) : null;
  let c;
  try { c = core.build(s, shape, p, core.tableFor(s), other); } catch (e) { bad++; console.log("FAIL", shape, JSON.stringify(p0), e.message); continue; }
  const mine = c.els.map((e, i) => [e, ...c.xyz[i]]).filter((_, i) => c.real[i]);
  const grid = new Map(), cell = (v) => Math.floor(v / 0.01);
  g.atoms.forEach((a, i) => { const key = `${a[0]}|${cell(a[1])}|${cell(a[2])}|${cell(a[3])}`; if (!grid.has(key)) grid.set(key, []); grid.get(key).push(i); });
  const used = new Set(); const unmatched = [];
  for (const a of mine) {
    let hit = -1;
    for (let dx = -1; dx <= 1 && hit < 0; dx++) for (let dy = -1; dy <= 1 && hit < 0; dy++) for (let dz = -1; dz <= 1 && hit < 0; dz++) {
      for (const i of grid.get(`${a[0]}|${cell(a[1]) + dx}|${cell(a[2]) + dy}|${cell(a[3]) + dz}`) || []) {
        const b = g.atoms[i];
        if (!used.has(i) && Math.abs(a[1] - b[1]) < 3e-3 && Math.abs(a[2] - b[2]) < 3e-3 && Math.abs(a[3] - b[3]) < 3e-3) { hit = i; break; }
      }
    }
    if (hit < 0) unmatched.push(k(a)); else used.add(hit);
  }
  const same = unmatched.length === 0 && mine.length === g.atoms.length;
  const theirs = g.atoms.map(k), mineK = mine.map(k);
  const fileOk = c.filename() === g.file, bondsOk = c.pairs.length / 2 === g.bonds, allOk = c.els.length === g.n_all;
  if (!(same && fileOk && bondsOk && allOk)) {
    bad++;
    console.log("DIFF", shape, JSON.stringify(p0), `file ${c.filename()} vs ${g.file}`, `atoms ${mine.length} vs ${theirs.length}`,
      `bonds ${c.pairs.length / 2} vs ${g.bonds}`, `all ${c.els.length} vs ${g.n_all}`, "unmatched web atoms:", unmatched.slice(0, 3));
  }
}
console.log(bad ? `${bad} PROBLEMS` : `ALL SAME: ${Object.keys(gold.cifs).length} CIF files, ${gold.cases.length} models`);
process.exit(bad ? 1 : 0);
