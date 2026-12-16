// Model files (port of export.py) and a small ZIP writer for series.
import { MASS, ELEMENTS } from "./data.js";
import { stdLattice, inv3, vecMat, norm, dot } from "./core.js";

export const FORMATS = [["XYZ (centred, as the original script)", ".xyz"], ["Extended XYZ (with box)", ".extxyz"], ["PDB", ".pdb"],
  ["CIF (P1, box or cell)", ".cif"], ["VASP POSCAR", ".vasp"], ["LAMMPS data file (atomic)", ".lmp"], ["GROMACS structure (.gro)", ".gro"],
  ["Gaussian input (.gjf)", ".gjf"], ["ORCA input (.inp)", ".inp"], ["CP2K input (.cp2k)", ".cp2k"]];
const QM_NOTE = "Method and basis set are placeholders: edit them before running.";
const f6 = (v, w = 14) => v.toFixed(6).padStart(w);

function box(c, padding = 10) {
  const p = c.realXyz;
  if (c.box) {
    const L = c.box, Li = inv3(L);
    const pos = p.map((q) => { const f = vecMat(q.map((v, k) => v - c.origin[k]), Li).map((v) => ((v % 1) + 1) % 1); return vecMat(f, L); });
    return [L, pos, true];
  }
  const lo = [0, 1, 2].map((k) => Math.min(...p.map((q) => q[k]))), hi = [0, 1, 2].map((k) => Math.max(...p.map((q) => q[k])));
  const L = [0, 1, 2].map((k) => [0, 1, 2].map((m) => (m === k ? hi[k] - lo[k] + 2 * padding : 0)));
  return [L, p.map((q) => q.map((v, k) => v - lo[k] + padding)), false];
}
function cellParams(L) {
  const [a, b, c] = L.map(norm), deg = (x) => (Math.acos(Math.max(-1, Math.min(1, x))) * 180) / Math.PI;
  return [a, b, c, deg(dot(L[1], L[2]) / b / c), deg(dot(L[0], L[2]) / a / c), deg(dot(L[0], L[1]) / a / b)];
}
function standard(L, pos) { const Ls = stdLattice(...cellParams(L)), Li = inv3(L); return [Ls, pos.map((q) => vecMat(vecMat(q, Li), Ls))]; }

export function write(c, ext, charge = 0) {
  if (ext === ".xyz") return c.toXYZ();
  const [L, pos, periodic] = box(c), els = c.realEls, title = `${c.formula()} ${c.tag}`;
  charge = Math.round(charge);
  const nel = els.reduce((s, e) => s + (ELEMENTS[e] || [0])[0], 0) - charge, mult = nel % 2 === 0 ? 1 : 2;
  const order = [...new Set(els)], idx = els.map((_, i) => i).sort((a, b) => order.indexOf(els[a]) - order.indexOf(els[b]) || a - b);
  const o = [];
  if (ext === ".extxyz") {
    o.push(`${els.length}`, `Lattice="${L.flat().map((v) => v.toFixed(6)).join(" ")}" Properties=species:S:1:pos:R:3 pbc="${Array(3).fill(periodic ? "T" : "F").join(" ")}" comment="${title}"`);
    els.forEach((e, i) => o.push(`${e.padEnd(2)} ${pos[i].map((v) => f6(v)).join(" ")}`));
  } else if (ext === ".pdb") {
    const [a, b, cc, al, be, ga] = cellParams(L);
    o.push(`REMARK   ${title.slice(0, 70)}`, `CRYST1${[a, b, cc].map((v) => v.toFixed(3).padStart(9)).join("")}${[al, be, ga].map((v) => v.toFixed(2).padStart(7)).join("")} P 1           1`);
    els.forEach((e, i) => { const nm = (e.toUpperCase() + (i + 1)).slice(0, 4); o.push(`HETATM${String((i + 1) % 100000).padStart(5)} ${nm.padEnd(4)} MOL A   1    ${pos[i].map((v) => v.toFixed(3).padStart(8)).join("")}  1.00  0.00          ${e.toUpperCase().padStart(2)}`); });
    o.push("END");
  } else if (ext === ".cif") {
    const [a, b, cc, al, be, ga] = cellParams(L), Li = inv3(L);
    o.push(`# ${title}, written by Nanocrystal Builder (web)`, `data_${c.tag.replace(/ /g, "_")}`, `_chemical_formula_sum '${order.map((e) => e + els.filter((x) => x === e).length).join(" ")}'`);
    [["a", a], ["b", b], ["c", cc]].forEach(([k, v]) => o.push(`_cell_length_${k} ${v.toFixed(5)}`));
    [["alpha", al], ["beta", be], ["gamma", ga]].forEach(([k, v]) => o.push(`_cell_angle_${k} ${v.toFixed(4)}`));
    o.push("_space_group_name_H-M_alt 'P 1'", "_space_group_IT_number 1", "loop_", "_space_group_symop_operation_xyz", "'x, y, z'",
      "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy");
    els.forEach((e, i) => o.push(`${e}${i + 1} ${e} ${vecMat(pos[i], Li).map((v) => v.toFixed(6)).join(" ")} 1`));
  } else if (ext === ".vasp") {
    o.push(title, "1.0", ...L.map((v) => "  " + v.map((x) => x.toFixed(8).padStart(14)).join(" ")), "  " + order.join("  "), "  " + order.map((e) => els.filter((x) => x === e).length).join("  "), "Cartesian");
    idx.forEach((i) => o.push("  " + pos[i].map((x) => x.toFixed(8).padStart(14)).join(" ")));
  } else if (ext === ".lmp") {
    const [Ls, q] = standard(L, pos);
    o.push(`# ${title}, written by Nanocrystal Builder (atom_style atomic, units metal)`, "", `${els.length} atoms`, `${order.length} atom types`, "",
      `0.0 ${Ls[0][0].toFixed(6)} xlo xhi`, `0.0 ${Ls[1][1].toFixed(6)} ylo yhi`, `0.0 ${Ls[2][2].toFixed(6)} zlo zhi`);
    if (Math.abs(Ls[1][0]) > 1e-8 || Math.abs(Ls[2][0]) > 1e-8 || Math.abs(Ls[2][1]) > 1e-8) o.push(`${Ls[1][0].toFixed(6)} ${Ls[2][0].toFixed(6)} ${Ls[2][1].toFixed(6)} xy xz yz`);
    o.push("", "Masses", "", ...order.map((e, k) => `${k + 1} ${(MASS[e] || 1).toFixed(4)}  # ${e}`), "", "Atoms  # atomic", "");
    idx.forEach((i, n) => o.push(`${n + 1} ${order.indexOf(els[i]) + 1} ${q[i].map((v) => v.toFixed(6)).join(" ")}`));
  } else if (ext === ".gro") {
    const [Ls, q] = standard(L, pos);
    o.push(`${title}, written by Nanocrystal Builder`, String(els.length).padStart(5));
    els.forEach((e, i) => o.push(`${"1".padStart(5)}${"NC".padEnd(5)}${e.padStart(5)}${String((i + 1) % 100000).padStart(5)}${q[i].map((v) => (v / 10).toFixed(3).padStart(8)).join("")}`));
    const bx = [Ls[0][0], Ls[1][1], Ls[2][2]].map((v) => v / 10);
    if (Math.abs(Ls[1][0]) > 1e-8 || Math.abs(Ls[2][0]) > 1e-8 || Math.abs(Ls[2][1]) > 1e-8) bx.push(0, 0, Ls[1][0] / 10, 0, Ls[2][0] / 10, Ls[2][1] / 10);
    o.push(bx.map((v) => v.toFixed(5).padStart(10)).join(" "));
  } else if (ext === ".gjf") {
    o.push(`%chk=${c.tag}.chk`, "# PBE1PBE/Def2SVP SCF=(XQC,MaxCycle=512)", "", title, QM_NOTE, "", `${charge} ${mult}`);
    els.forEach((e, i) => o.push(` ${e.padEnd(2)} ${c.realXyz[i].map((v) => f6(v)).join(" ")}`));
    o.push("");
  } else if (ext === ".inp") {
    o.push(`# ${title}, written by Nanocrystal Builder`, `# ${QM_NOTE}`, "! PBE def2-SVP def2/J RIJCOSX", "", `* xyz ${charge} ${mult}`);
    els.forEach((e, i) => o.push(` ${e.padEnd(2)} ${c.realXyz[i].map((v) => f6(v)).join(" ")}`));
    o.push("*");
  } else if (ext === ".cp2k") {
    o.push(`# ${title}, written by Nanocrystal Builder`, `# ${QM_NOTE}`, "# Check each POTENTIAL name (for example GTH-PBE-q12 for Cd) against your GTH_POTENTIALS file.",
      "&GLOBAL", `  PROJECT ${c.tag.slice(0, 60)}`, "  RUN_TYPE ENERGY", "&END GLOBAL", "&FORCE_EVAL", "  METHOD Quickstep", "  &DFT", "    BASIS_SET_FILE_NAME BASIS_MOLOPT",
      "    POTENTIAL_FILE_NAME GTH_POTENTIALS", `    CHARGE ${charge}`, `    MULTIPLICITY ${mult}`);
    if (!periodic) o.push("    &POISSON", "      PERIODIC NONE", "      PSOLVER MT", "    &END POISSON");
    o.push("    &XC", "      &XC_FUNCTIONAL PBE", "      &END XC_FUNCTIONAL", "    &END XC", "  &END DFT", "  &SUBSYS", "    &CELL");
    ["A", "B", "C"].forEach((k, m) => o.push(`      ${k} ${L[m].map((v) => v.toFixed(6).padStart(12)).join(" ")}`));
    o.push(`      PERIODIC ${periodic ? "XYZ" : "NONE"}`, "    &END CELL", "    &COORD");
    els.forEach((e, i) => o.push(`      ${e.padEnd(2)} ${pos[i].map((v) => f6(v)).join(" ")}`));
    o.push("    &END COORD", ...order.flatMap((e) => [`    &KIND ${e}`, "      BASIS_SET DZVP-MOLOPT-SR-GTH", "      POTENTIAL GTH-PBE", "    &END KIND"]), "  &END SUBSYS", "&END FORCE_EVAL");
  } else throw new Error(`Unknown file type: ${ext}`);
  return o.join("\n") + "\n";
}

// ------------------------------------------------------------------ ZIP (stored, no compression)
const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
function crc32(b) { let c = 0xffffffff; for (let i = 0; i < b.length; i++) c = CRC[(c ^ b[i]) & 0xff] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; }
export function zip(files) {
  const enc = new TextEncoder(), parts = [], central = [];
  let off = 0;
  for (const [name, text] of files) {
    const data = typeof text === "string" ? enc.encode(text) : text, nm = enc.encode(name), crc = crc32(data);
    const h = new DataView(new ArrayBuffer(30));
    h.setUint32(0, 0x04034b50, true); h.setUint16(4, 20, true); h.setUint16(8, 0, true); h.setUint32(14, crc, true);
    h.setUint32(18, data.length, true); h.setUint32(22, data.length, true); h.setUint16(26, nm.length, true);
    parts.push(new Uint8Array(h.buffer), nm, data);
    const c = new DataView(new ArrayBuffer(46));
    c.setUint32(0, 0x02014b50, true); c.setUint16(4, 20, true); c.setUint16(6, 20, true); c.setUint32(16, crc, true);
    c.setUint32(20, data.length, true); c.setUint32(24, data.length, true); c.setUint16(28, nm.length, true); c.setUint32(42, off, true);
    central.push(new Uint8Array(c.buffer), nm);
    off += 30 + nm.length + data.length;
  }
  const size = central.reduce((s, a) => s + a.length, 0), e = new DataView(new ArrayBuffer(22));
  e.setUint32(0, 0x06054b50, true); e.setUint16(8, files.length, true); e.setUint16(10, files.length, true); e.setUint32(12, size, true); e.setUint32(16, off, true);
  return new Blob([...parts, ...central, new Uint8Array(e.buffer)], { type: "application/zip" });
}
