// Simulated scattering (port of the desktop app's scatter.py; equations in Help › Equations).
import { XRAY, NEUTRON, ELEMENTS } from "./data.js";

export const DR = 0.005;
export const KEV_A = 12.39842;
export const SOURCES = [["Cu Kα (lab), 1.5406 Å", 1.5406], ["Mo Kα (lab), 0.7107 Å", 0.7107], ["Ag Kα (lab), 0.5594 Å", 0.5594],
  ["Synchrotron 58.6 keV, 0.2116 Å", 0.2116], ["Synchrotron 87 keV, 0.1425 Å", 0.1425], ["Synchrotron 100 keV, 0.1240 Å", 0.124], ["Custom", null]];

export function formFactor(el, Q, kind = "xray") {
  const out = new Float64Array(Q.length);
  if (kind === "neutron") { const b = NEUTRON[el]; if (b === null || b === undefined) throw new Error(`No neutron scattering length for ${el}.`); out.fill(b); return out; }
  const c = XRAY[el];
  if (!c) throw new Error(`No X-ray form factor for ${el}.`);
  for (let i = 0; i < Q.length; i++) { const s2 = (Q[i] / (4 * Math.PI)) ** 2; let f = c[5]; for (let m = 0; m < 5; m++) f += c[m] * Math.exp(-c[6 + m] * s2); out[i] = f; }
  return out;
}

/** Pair-distance histograms per pair of elements; xyz flat Float64Array (3N). */
export function pairData(els, xyz, progress) {
  const n = els.length, species = [...new Set(els)], ns = species.length;
  const code = Int32Array.from(els, (e) => species.indexOf(e)), counts = new Array(ns).fill(0);
  for (const c of code) counts[c]++;
  const pairs = []; const P = new Int32Array(ns * ns);
  for (let a = 0; a < ns; a++) for (let b = a; b < ns; b++) { P[a * ns + b] = P[b * ns + a] = pairs.length; pairs.push([a, b]); }
  let cx = 0, cy = 0, cz = 0;
  for (let i = 0; i < n; i++) { cx += xyz[3 * i]; cy += xyz[3 * i + 1]; cz += xyz[3 * i + 2]; }
  cx /= n; cy /= n; cz /= n;
  let rm = 0;
  for (let i = 0; i < n; i++) rm = Math.max(rm, Math.hypot(xyz[3 * i] - cx, xyz[3 * i + 1] - cy, xyz[3 * i + 2] - cz));
  const nb = Math.floor((2 * rm + 2 * DR) / DR) + 2;
  const hist = new Float64Array(pairs.length * nb), dsum = new Float64Array(pairs.length * nb);
  for (let i = 0; i < n; i++) {
    const xi = xyz[3 * i], yi = xyz[3 * i + 1], zi = xyz[3 * i + 2], base = code[i] * ns;
    for (let j = i + 1; j < n; j++) {
      const dx = xi - xyz[3 * j], dy = yi - xyz[3 * j + 1], dz = zi - xyz[3 * j + 2], d = Math.sqrt(dx * dx + dy * dy + dz * dz);
      const idx = P[base + code[j]] * nb + Math.min(Math.floor(d / DR), nb - 1);
      hist[idx]++; dsum[idx] += d;
    }
    if (progress && i % 256 === 0) progress(1 - ((n - i) / n) ** 2);
  }
  const r = [], h = [];
  for (let k = 0; k < pairs.length; k++) {
    const rr = [], hh = [];
    for (let b = 0; b < nb; b++) { const v = hist[k * nb + b]; if (v) { rr.push(dsum[k * nb + b] / v); hh.push(v); } }
    r.push(Float64Array.from(rr)); h.push(Float64Array.from(hh));
  }
  return { species, counts, n, pairs, r, h, labels: pairs.map(([a, b]) => `${species[a]}–${species[b]}`) };
}

export function debye(pd, Q, kind = "xray", uiso = 0.005, partial = false) {
  const nq = Q.length, ns = pd.species.length, c = pd.counts.map((x) => x / pd.n);
  const f = pd.species.map((e) => formFactor(e, Q, kind));
  const favg = new Float64Array(nq), f2avg = new Float64Array(nq);
  for (let a = 0; a < ns; a++) for (let i = 0; i < nq; i++) { favg[i] += c[a] * f[a][i]; f2avg[i] += c[a] * f[a][i] ** 2; }
  const terms = pd.pairs.map(() => new Float64Array(nq));
  pd.pairs.forEach(([a, b], k) => {
    const rk = pd.r[k], hk = pd.h[k], t = terms[k];
    for (let i = 0; i < nq; i++) {
      const q = Q[i]; let s = 0;
      for (let m = 0; m < rk.length; m++) { const x = q * rk[m]; s += hk[m] * (x > 1e-12 ? Math.sin(x) / x : 1); }
      t[i] = (2 * f[a][i] * f[b][i] * s * Math.exp(-q * q * uiso)) / pd.n;
    }
  });
  const I = new Float64Array(nq), S = new Float64Array(nq), F = new Float64Array(nq);
  for (let i = 0; i < nq; i++) {
    let sum = 0; for (const t of terms) sum += t[i];
    I[i] = f2avg[i] + sum; S[i] = 1 + sum / favg[i] ** 2; F[i] = Q[i] * (S[i] - 1);
  }
  const out = { Q, I, S, F, favg, f2avg };
  if (partial) {
    out.S_partial = terms.map((t) => t.map((v, i) => v / favg[i] ** 2));
    out.F_partial = out.S_partial.map((t) => t.map((v, i) => v * Q[i]));
    out.labels = pd.labels;
  }
  return out;
}

export function fourier(Q, Fs, r, qmin, qmax, qdamp = 0, lorch = false) {
  const idx = []; for (let i = 0; i < Q.length; i++) if (Q[i] >= qmin && Q[i] <= qmax) idx.push(i);
  const q = idx.map((i) => Q[i]);
  const w = q.map((_, k) => (q.length < 2 ? 0 : k === 0 ? q[1] - q[0] : k === q.length - 1 ? q[k] - q[k - 1] : (q[k + 1] - q[k - 1]) / 2));
  const M = q.map((v) => { if (!lorch) return 1; const x = (Math.PI * v) / qmax; return x > 0 ? Math.sin(x) / x : 1; });
  return Fs.map((F) => {
    const fw = idx.map((i, k) => F[i] * M[k] * w[k]);
    const G = new Float64Array(r.length);
    for (let j = 0; j < r.length; j++) { let s = 0; const rj = r[j]; for (let k = 0; k < q.length; k++) s += fw[k] * Math.sin(q[k] * rj); G[j] = (2 / Math.PI) * s * (qdamp > 0 ? Math.exp(-0.5 * (qdamp * rj) ** 2) : 1); }
    return G;
  });
}
export const qFromTth = (t, lam) => (4 * Math.PI * Math.sin((t * Math.PI) / 360)) / lam;
export const tthFromQ = (q, lam) => (360 / Math.PI) * Math.asin(Math.min(1, Math.max(-1, (q * lam) / (4 * Math.PI))));
export const polarization = (t) => (1 + Math.cos((t * Math.PI) / 180) ** 2) / 2;

// ------------------------------------------------------------------ bulk crystal
function inv3(m) {
  const [a, b, c] = m[0], [d, e, f] = m[1], [g, h, i] = m[2], A = e * i - f * h, B = -(d * i - f * g), C = d * h - e * g, det = a * A + b * B + c * C;
  return [[A / det, -(b * i - c * h) / det, (b * f - c * e) / det], [B / det, (a * i - c * g) / det, -(a * f - c * d) / det], [C / det, -(a * h - b * g) / det, (a * e - b * d) / det]];
}
/** struct: {lattice, frac, els}. Returns [[Q, I, [h,k,l], multiplicity], ...]. */
export function braggPeaks(struct, qmax, kind = "xray", uiso = 0.005) {
  const Li = inv3(struct.lattice), B = [0, 1, 2].map((r) => [0, 1, 2].map((c) => 2 * Math.PI * Li[c][r]));
  const hm = B.map((v) => Math.ceil(qmax / Math.hypot(...v)) + 1);
  const species = [...new Set(struct.els)], refl = [];
  for (let h = -hm[0]; h <= hm[0]; h++) for (let k = -hm[1]; k <= hm[1]; k++) for (let l = -hm[2]; l <= hm[2]; l++) {
    if (!h && !k && !l) continue;
    const G = [0, 1, 2].map((c) => h * B[0][c] + k * B[1][c] + l * B[2][c]), Q = Math.hypot(...G);
    if (Q > qmax) continue;
    const fs = Object.fromEntries(species.map((e) => [e, formFactor(e, [Q], kind)[0]]));
    let re = 0, im = 0;
    struct.frac.forEach((x, j) => { const ph = 2 * Math.PI * (h * x[0] + k * x[1] + l * x[2]); re += fs[struct.els[j]] * Math.cos(ph); im += fs[struct.els[j]] * Math.sin(ph); });
    const dw = Math.exp(-0.5 * uiso * Q * Q);
    refl.push([Q, (re * re + im * im) * dw * dw, [h, k, l]]);
  }
  refl.sort((a, b) => a[0] - b[0]);
  const peaks = [], top = Math.max(1, ...refl.map((r) => r[1]));
  for (let i = 0; i < refl.length;) {
    let j = i; while (j + 1 < refl.length && refl[j + 1][0] - refl[i][0] < 1e-6 * Math.max(1, refl[i][0])) j++;
    const grp = refl.slice(i, j + 1), tot = grp.reduce((s, r) => s + r[1], 0);
    if (tot > 1e-6 * top) {
      const key = (h) => [Math.min(...h) >= 0, h[0] >= h[1], h[1] >= h[2], h[0], h[1], h[2]];
      const best = grp.map((r) => r[2]).reduce((a, b) => { const ka = key(a), kb = key(b); for (let q = 0; q < 6; q++) if (ka[q] !== kb[q]) return kb[q] > ka[q] ? b : a; return a; });
      peaks.push([refl[i][0], tot, best, grp.length]);
    }
    i = j + 1;
  }
  return peaks;
}
export function braggPattern(peaks, Q, lam, fwhm = 0.1, sizeNm = 0, ncell = 1, volume = 1) {
  const out = new Float64Array(Q.length);
  for (const [q0, inten] of peaks) {
    const th = Math.asin(Math.min(1, (q0 * lam) / (4 * Math.PI)));
    const wi = ((4 * Math.PI) / lam) * Math.cos(th) * ((fwhm * Math.PI) / 180) / 2, ws = sizeNm > 0 ? (2 * Math.PI * 0.94) / (sizeNm * 10) : 0;
    const w = Math.hypot(wi, ws) || 0.01, sig = w / 2.3548, area = inten / q0 ** 2;
    for (let i = 0; i < Q.length; i++) { const x = Q[i] - q0; if (Math.abs(x) < 6 * sig) out[i] += (area * Math.exp(-0.5 * (x / sig) ** 2)) / (sig * Math.sqrt(2 * Math.PI)); }
  }
  const s = (2 * Math.PI ** 2) / (ncell * volume);
  return out.map((v) => v * s);
}

// ------------------------------------------------------------------ images
export function detectorImage(Qg, Iq, lam, dist, size, npix = 400, pol = true, beamstop = 4) {
  const img = new Float64Array(npix * npix), half = size / 2, dq = Qg[1] - Qg[0];
  for (let y = 0; y < npix; y++) for (let x = 0; x < npix; x++) {
    const X = ((x + 0.5) / npix) * size - half, Y = ((y + 0.5) / npix) * size - half, R = Math.hypot(X, Y);
    if (R < beamstop) { img[y * npix + x] = NaN; continue; }
    const tth = (Math.atan2(R, dist) * 180) / Math.PI, q = qFromTth(tth, lam), k = (q - Qg[0]) / dq;
    if (k < 0 || k >= Qg.length - 1) { img[y * npix + x] = NaN; continue; }
    const i0 = Math.floor(k), fr = k - i0;
    let v = Iq[i0] * (1 - fr) + Iq[i0 + 1] * fr;
    v *= Math.cos((tth * Math.PI) / 180) ** 3; if (pol) v *= polarization(tth);
    img[y * npix + x] = v;
  }
  const edge = qFromTth((Math.atan2(half, dist) * 180) / Math.PI, lam), corner = qFromTth((Math.atan2(half * Math.SQRT2, dist) * 180) / Math.PI, lam);
  return { img, w: npix, h: npix, edge, corner };
}
export function projectionImage(els, xyz, R, res = 1.0, pixel = 0.15, power = 1.7, pad = 4) {
  const n = els.length, px = new Float64Array(n), py = new Float64Array(n);
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (let i = 0; i < n; i++) {
    const p = [xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]];
    px[i] = R[0][0] * p[0] + R[0][1] * p[1] + R[0][2] * p[2]; py[i] = R[1][0] * p[0] + R[1][1] * p[1] + R[1][2] * p[2];
    x0 = Math.min(x0, px[i]); x1 = Math.max(x1, px[i]); y0 = Math.min(y0, py[i]); y1 = Math.max(y1, py[i]);
  }
  x0 -= pad; y0 -= pad; x1 += pad; y1 += pad;
  let w = Math.floor((x1 - x0) / pixel) + 1, h = Math.floor((y1 - y0) / pixel) + 1;
  if (w * h > 900 * 900) { pixel *= Math.sqrt((w * h) / (900 * 900)); w = Math.floor((x1 - x0) / pixel) + 1; h = Math.floor((y1 - y0) / pixel) + 1; }
  let img = new Float64Array(w * h);
  for (let i = 0; i < n; i++) {
    const ix = Math.min(w - 1, Math.max(0, Math.floor((px[i] - x0) / pixel))), iy = Math.min(h - 1, Math.max(0, Math.floor((y1 - py[i]) / pixel)));
    img[iy * w + ix] += ((ELEMENTS[els[i]] || [30])[0]) ** power;
  }
  const sig = res / 2.3548 / pixel;
  if (sig > 0.3) {
    const k = Math.floor(4 * sig) + 1, g = []; let gs = 0;
    for (let t = -k; t <= k; t++) { g.push(Math.exp(-0.5 * (t / sig) ** 2)); gs += g[g.length - 1]; }
    const gn = g.map((v) => v / gs), tmp = new Float64Array(w * h);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { let s = 0; for (let t = -k; t <= k; t++) { const xx = x + t; if (xx >= 0 && xx < w) s += img[y * w + xx] * gn[t + k]; } tmp[y * w + x] = s; }
    const o = new Float64Array(w * h);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { let s = 0; for (let t = -k; t <= k; t++) { const yy = y + t; if (yy >= 0 && yy < h) s += tmp[yy * w + x] * gn[t + k]; } o[y * w + x] = s; }
    img = o;
  }
  return { img, w, h, pixel };
}
