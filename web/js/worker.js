// Background thread: builds models and calculates scattering, so the page never freezes.
import * as core from "./core.js";
import * as sc from "./scatter.js";

const cache = new Map();          // CIF text -> Structure
let pd = null, pdKey = null;

function structure(text, name, stack) {
  const k = name + "|" + text.length + "|" + (stack || "");
  if (!cache.has(k)) {
    let s = core.readCif(text, name);
    if (stack) s = core.stackedStructure(s, stack);
    cache.set(k, s);
  }
  return cache.get(k);
}

function packCluster(c, ox, oxSrc) {
  const n = c.els.length, xyz = new Float64Array(n * 3);
  c.xyz.forEach((q, i) => { xyz[3 * i] = q[0]; xyz[3 * i + 1] = q[1]; xyz[3 * i + 2] = q[2]; });
  return { els: c.els, xyz, real: c.real, shell: c.shell, cap: c.cap, tag: c.tag, note: c.note, cellLines: c.cellLines, box: c.box, origin: c.origin,
    bondText: c.bondText, pairs: c.pairs, coord: c.coord, stats: c.stats(ox, oxSrc), filename: c.filename(), longest: c.longest() };
}

self.onmessage = (ev) => {
  const m = ev.data, id = m.id;
  try {
    if (m.job === "build") {
      const s = structure(m.cif, m.name, m.stack);
      const other = m.otherCif ? structure(m.otherCif, m.otherName, "") : null;
      const table = new core.BondTable(m.table).setContext(s.elements, s.oxidation);
      const t0 = performance.now();
      const c = core.build(s, m.shape, m.p, table, other);
      const t1 = performance.now();
      // oxidation states of the bulk crystal(s) for the charge line
      let [ox, src] = core.assumedOxidation(s.elements, s.oxidation, s.els);
      ox = { ...ox };
      if (other) for (const [e, q] of Object.entries(core.assumedOxidation(other.elements, other.oxidation, other.els)[0])) if (!(e in ox)) ox[e] = q;
      const out = packCluster(c, ox, src);
      out.table = { user: table.user, elements: table.elements, oxidation: table.oxidation };
      out.ox = ox; out.oxSrc = src; out.ms = [t1 - t0, performance.now() - t1];
      self.postMessage({ id, ok: true, cluster: out }, [out.xyz.buffer]);
    } else if (m.job === "pairs") {
      if (pdKey !== m.key) {
        pd = sc.pairData(m.els, m.xyz, (f) => self.postMessage({ id, progress: 0.8 * f }));
        pdKey = m.key;
      }
      self.postMessage({ id, ok: true, longest: pd.r.reduce((a, r) => Math.max(a, r.length ? r[r.length - 1] : 0), 0) });
    } else if (m.job === "scatter") {
      self.postMessage({ id, ok: true, result: compute(m) });
    }
  } catch (e) {
    self.postMessage({ id, ok: false, error: e.message || String(e) });
  }
};

function compute(m) {
  const p = m.p, k = m.plot, lam = p.lam, kind = p.kind;
  if (k === "proj") return sc.projectionImage(m.els, m.xyz, m.R, p.res, 0.15, p.zpow);
  const DQ = 0.01, range = (a, b, s) => { const n = Math.max(2, Math.floor((b - a) / s) + 1); return Float64Array.from({ length: n }, (_, i) => a + i * s); };
  if (["iq", "sq", "fq", "gr"].includes(k)) {
    const q0 = k === "iq" || k === "gr" ? DQ : Math.max(DQ, Math.min(p.qmin, 0.5));
    const Q = range(q0, p.qmax, DQ);
    const d = sc.debye(pd, Q, kind, p.uiso, p.partial);
    const out = { Q, I: d.I, S: d.S, F: d.F, labels: d.labels, S_partial: d.S_partial, F_partial: d.F_partial };
    if (k === "gr") {
      const r = range(0.01, p.rmax, 0.01);
      out.r = r; out.G = sc.fourier(Q, p.partial ? [d.F, ...d.F_partial] : [d.F], r, p.qmin, p.qmax, p.qdamp, p.lorch);
    }
    return out;
  }
  let Q;
  if (k === "det") { const tmax = (Math.atan2((p.dsize / 2) * Math.SQRT2, p.dist) * 180) / Math.PI; Q = range(DQ, sc.qFromTth(tmax, lam) + DQ, DQ); }
  else if (k === "xrd") { const t = range(p.t1, p.t2, 0.02); Q = t.map((v) => sc.qFromTth(v, lam)); }
  else Q = range(sc.qFromTth(p.t1, lam), sc.qFromTth(p.t2, lam), DQ);
  const out = { Q };
  if (p.from !== "bulk") out.model = sc.debye(pd, Q, kind, p.uiso).I;
  if (p.from !== "model") {
    if (!m.struct) throw new Error("The bulk crystal needs a model built from a CIF.");
    const s = m.struct, peaks = sc.braggPeaks(s, Q[Q.length - 1] + 0.5, kind, p.uiso);
    const fav = new Float64Array(Q.length);
    for (const e of s.els) { const f = sc.formFactor(e, Q, kind); for (let i = 0; i < Q.length; i++) fav[i] += f[i] ** 2 / s.els.length; }
    const b = sc.braggPattern(peaks, Q, lam, p.fwhm, p.size, s.els.length, s.volume);
    out.bulk = b.map((v, i) => v + fav[i] * (1 - Math.exp(-(Q[i] ** 2) * p.uiso)));
    out.peaks = peaks;
  }
  if (k === "det") Object.assign(out, sc.detectorImage(Q, out.model || out.bulk, lam, p.dist, p.dsize, 400, p.pol));
  return out;
}
