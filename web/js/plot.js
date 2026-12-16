// Line plots and false-colour images on a <canvas> (the web version of plotting.py).
export const PALETTE = ["#1d4ed8", "#e4572e", "#17a398", "#f3a712", "#7b2cbf", "#4c956c", "#d62976", "#6c757d"];

export function niceTicks(lo, hi, n = 6) {
  if (!(hi > lo)) return [lo];
  const raw = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw);
  const out = []; for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9 * step; v += step) out.push(+v.toPrecision(12));
  return out;
}
const fmt = (v, step) => (step >= 1 || v === 0 ? String(+v.toFixed(6)) : v.toFixed(Math.max(0, -Math.floor(Math.log10(step)) + (Math.abs(step / 10 ** Math.floor(Math.log10(step)) - 2.5) < 1e-6 ? 1 : 0))));

/** series: [{x, y, label, color, width}] ; returns axes info for the read-out. */
export function linePlot(canvas, series, o = {}, scale = null) {
  const dpr = scale || window.devicePixelRatio || 1, W = canvas.clientWidth || 600, H = canvas.clientHeight || 300;
  canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
  const g = canvas.getContext("2d"); g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.fillStyle = "white"; g.fillRect(0, 0, W, H);
  g.font = "600 12.5px system-ui, sans-serif";
  const twoLines = o.title && o.note && g.measureText(o.title).width + 260 > W;
  const L = 58, R = 12, T = o.title ? (twoLines ? 40 : 28) : 12, B = 40, box = [L, T, W - R, H - B];
  const ys = series.map((s) => (o.logy ? Array.from(s.y, (v) => Math.log10(Math.max(v, 1e-12))) : Array.from(s.y)));
  let xlim = o.xlim || [Math.min(...series.map((s) => s.x[0])), Math.max(...series.map((s) => s.x[s.x.length - 1]))];
  let lo = Infinity, hi = -Infinity;
  ys.forEach((y, k) => y.forEach((v, i) => { const x = series[k].x[i]; if (Number.isFinite(v) && x >= xlim[0] && x <= xlim[1]) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }));
  if (!Number.isFinite(lo)) { lo = 0; hi = 1; }
  const pad = (hi - lo) * 0.06 || 1; let ylim = o.ylim || [lo - pad, hi + pad];
  const X = (v) => box[0] + ((v - xlim[0]) / (xlim[1] - xlim[0])) * (box[2] - box[0]), Y = (v) => box[3] - ((v - ylim[0]) / (ylim[1] - ylim[0])) * (box[3] - box[1]);
  const xt = niceTicks(...xlim), yt = niceTicks(...ylim, 5);
  g.strokeStyle = "#e8ecf2"; g.lineWidth = 1;
  for (const v of xt) { g.beginPath(); g.moveTo(X(v), box[1]); g.lineTo(X(v), box[3]); g.stroke(); }
  for (const v of yt) { g.beginPath(); g.moveTo(box[0], Y(v)); g.lineTo(box[2], Y(v)); g.stroke(); }
  if (!o.logy && ylim[0] < 0 && ylim[1] > 0) { g.strokeStyle = "#aab2be"; g.beginPath(); g.moveTo(box[0], Y(0)); g.lineTo(box[2], Y(0)); g.stroke(); }
  g.save(); g.beginPath(); g.rect(box[0], box[1], box[2] - box[0], box[3] - box[1]); g.clip();
  series.forEach((s, k) => {
    g.strokeStyle = s.color || PALETTE[k % PALETTE.length]; g.lineWidth = s.width || 1.6; g.lineJoin = "round"; g.beginPath();
    let first = true; const step = Math.max(1, Math.floor(s.x.length / (box[2] - box[0]) / 1.5));
    for (let i = 0; i < s.x.length; i += step) { const v = ys[k][i]; if (!Number.isFinite(v)) { first = true; continue; } const px = X(s.x[i]), py = Y(v); if (first) { g.moveTo(px, py); first = false; } else g.lineTo(px, py); }
    g.stroke();
  });
  g.restore();
  g.strokeStyle = "#78808c"; g.lineWidth = 1; g.strokeRect(box[0], box[1], box[2] - box[0], box[3] - box[1]);
  g.fillStyle = "#3c424c"; g.font = "11px system-ui, sans-serif"; g.textAlign = "center"; g.textBaseline = "top";
  const dx = xt[1] - xt[0] || 1, dy = yt[1] - yt[0] || 1;
  for (const v of xt) g.fillText(fmt(v, dx), X(v), box[3] + 5);
  g.textAlign = "right"; g.textBaseline = "middle";
  for (const v of yt) g.fillText(o.logy ? "1e" + fmt(v, dy) : fmt(v, dy), box[0] - 5, Y(v));
  g.font = "12px system-ui, sans-serif"; g.textAlign = "center"; g.textBaseline = "bottom"; g.fillStyle = "#1e232d";
  g.fillText(o.xlabel || "", (box[0] + box[2]) / 2, H - 4);
  g.save(); g.translate(13, (box[1] + box[3]) / 2); g.rotate(-Math.PI / 2); g.textBaseline = "middle"; g.fillText(o.ylabel || "", 0, 0); g.restore();
  if (o.title) { g.textAlign = "left"; g.textBaseline = "top"; g.font = "600 12.5px system-ui, sans-serif"; g.fillText(o.title, box[0], 7); }
  if (o.note) { g.textAlign = twoLines ? "left" : "right"; g.textBaseline = "top"; g.font = "10.5px system-ui, sans-serif"; g.fillStyle = "#5f6b7a"; g.fillText(o.note, twoLines ? box[0] : box[2], twoLines ? 23 : 9); }
  for (const [x, t] of o.marks || []) if (x >= xlim[0] && x <= xlim[1]) { g.strokeStyle = "#be2828"; g.beginPath(); g.moveTo(X(x), box[1]); g.lineTo(X(x), box[1] + 6); g.stroke(); g.fillStyle = "#962020"; g.font = "10px system-ui"; g.textAlign = "left"; g.textBaseline = "top"; g.fillText(t, X(x) + 2, box[1] + 7); }
  const labs = series.filter((s) => s.label);
  if (labs.length > 1) {
    g.font = "11px system-ui, sans-serif"; const w = Math.max(...labs.map((s) => g.measureText(s.label).width)) + 36, x0 = box[2] - w - 6, y0 = box[1] + 6;
    g.fillStyle = "rgba(255,255,255,.92)"; g.strokeStyle = "#cdd3dc"; g.fillRect(x0, y0, w, labs.length * 16 + 6); g.strokeRect(x0, y0, w, labs.length * 16 + 6);
    labs.forEach((s, k) => { const yy = y0 + 11 + k * 16, col = s.color || PALETTE[series.indexOf(s) % PALETTE.length]; g.strokeStyle = col; g.lineWidth = 3; g.beginPath(); g.moveTo(x0 + 6, yy); g.lineTo(x0 + 24, yy); g.stroke(); g.fillStyle = "#282e38"; g.textAlign = "left"; g.textBaseline = "middle"; g.fillText(s.label, x0 + 30, yy); });
  }
  return { box, xlim, ylim, logy: !!o.logy };
}

const CMAP = [[0, [13, 8, 35]], [0.25, [75, 20, 110]], [0.5, [180, 55, 90]], [0.75, [245, 135, 50]], [1, [252, 253, 191]]];
function cmap(v) {
  for (let k = 1; k < CMAP.length; k++) if (v <= CMAP[k][0]) { const [a, ca] = CMAP[k - 1], [b, cb] = CMAP[k], f = (v - a) / (b - a); return ca.map((c, i) => c + f * (cb[i] - c)); }
  return CMAP[CMAP.length - 1][1];
}
/** img: Float64Array w*h ; draws it fitted into the canvas with a colour bar. Returns the image rectangle. */
export function imagePlot(canvas, img, w, h, o = {}, scale = null) {
  const dpr = scale || window.devicePixelRatio || 1, W = canvas.clientWidth || 600, H = canvas.clientHeight || 300;
  canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
  const g = canvas.getContext("2d"); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.fillStyle = "white"; g.fillRect(0, 0, W, H);
  const a = Float64Array.from(img, (v) => (o.log ? (v > 0 ? Math.log10(v) : NaN) : v));
  const fin = Array.from(a).filter(Number.isFinite).sort((p, q) => p - q);
  const lo = fin.length ? fin[Math.floor(fin.length * (o.log ? 0.02 : 0.005))] : 0, hi = fin.length ? fin[fin.length - 1] : 1;
  const off = document.createElement("canvas"); off.width = w; off.height = h;
  const id = off.getContext("2d").createImageData(w, h);
  for (let i = 0; i < w * h; i++) {
    const v = a[i], t = Number.isFinite(v) ? Math.min(1, Math.max(0, (v - lo) / (hi - lo || 1))) : NaN;
    const c = Number.isNaN(t) ? [60, 64, 72] : o.gray ? [t * 255, t * 255, t * 255] : cmap(t);
    id.data.set([c[0], c[1], c[2], 255], i * 4);
  }
  off.getContext("2d").putImageData(id, 0, 0);
  const T = o.title ? 26 : 8, Bm = o.caption ? 22 : 8, right = 54, sc = Math.min((W - right - 12) / w, (H - T - Bm) / h);
  const pw = w * sc, ph = h * sc, x0 = 8 + (W - right - 12 - pw) / 2;
  g.imageSmoothingEnabled = sc < 1; g.drawImage(off, x0, T, pw, ph);
  for (let k = 0; k < ph; k++) { const t = 1 - k / ph, c = o.gray ? [t * 255, t * 255, t * 255] : cmap(t); g.fillStyle = `rgb(${c.map(Math.round).join(",")})`; g.fillRect(W - right + 8, T + k, 12, 1.5); }
  g.strokeStyle = "#78808c"; g.strokeRect(W - right + 8, T, 12, ph);
  g.fillStyle = "#3c424c"; g.font = "10.5px system-ui"; g.textAlign = "left"; g.textBaseline = "top"; g.fillText("high", W - right + 23, T);
  g.textBaseline = "bottom"; g.fillText("low", W - right + 23, T + ph);
  if (o.scalebar) { const [px, txt] = o.scalebar, L = px * sc; g.fillStyle = "white"; g.fillRect(x0 + 10, T + ph - 14, L, 4); g.font = "11px system-ui"; g.textAlign = "center"; g.fillText(txt, x0 + 10 + L / 2, T + ph - 17); }
  g.fillStyle = "#1e232d"; g.textAlign = "left";
  if (o.title) { g.font = "600 12.5px system-ui"; g.textBaseline = "top"; g.fillText(o.title, 8, 6); }
  if (o.caption) { g.font = "10.5px system-ui"; g.textBaseline = "bottom"; g.fillStyle = "#4a5260"; g.fillText(o.caption, 8, H - 4); }
  return { img: [x0, T, pw, ph] };
}
