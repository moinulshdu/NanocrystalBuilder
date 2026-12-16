// WebGL view of the model (three.js): instanced spheres and bonds, so tens of thousands of atoms
// turn smoothly on a phone. Renders only when something changes, to save battery.
import * as THREE from "./vendor/three.module.min.js";

const CN_COLORS = { 3: [250, 210, 60], 2: [225, 60, 50], 1: [200, 40, 200], 0: [90, 90, 90] };
const LIGHT = new THREE.Vector3(-0.45, 0.55, 0.7).normalize();

export class Viewer {
  constructor(canvas, onPick, onChange) {
    this.canvas = canvas; this.onPick = onPick; this.onChange = onChange || (() => {});
    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, preserveDrawingBuffer: true });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    this.scene = new THREE.Scene();
    this.root = new THREE.Group(); this.scene.add(this.root);
    this.model = new THREE.Group(); this.root.add(this.model);
    this.scene.add(new THREE.HemisphereLight(0xffffff, 0x8a8f99, 1.1));
    const dl = new THREE.DirectionalLight(0xffffff, 2.0); dl.position.copy(LIGHT).multiplyScalar(10); this.scene.add(dl);
    this.ortho = new THREE.OrthographicCamera(-1, 1, 1, -1, -1000, 1000);
    this.persp = new THREE.PerspectiveCamera(30, 1, 0.1, 5000);
    this.zoom = 1; this.pan = [0, 0]; this.offset = [0, 0]; this.viewScale = 1; this.extent = 10; this.perspective = 0;
    this.selection = []; this.hidden = null; this.data = null; this._dirty = true;
    this.opts = { style: "ball", atomScale: 0.33, bondRadius: 0.09, bondColor: "split", showCell: true, showAxes: true, highlight: false, polyAlpha: 0.75, polyEls: [], polyMin: 4, bg: "#ffffff" };
    this._initInput();
    new ResizeObserver(() => this.resize()).observe(canvas);
    this.resize();
    const loop = () => { if (this._dirty) { this._dirty = false; this._draw(); } requestAnimationFrame(loop); };
    requestAnimationFrame(loop);
  }
  request() { this._dirty = true; }
  resize() {
    const w = this.canvas.clientWidth || 300, h = this.canvas.clientHeight || 300;
    this.renderer.setSize(w, h, false); this.w = w; this.h = h; this.request();
  }

  // ---------------------------------------------------------------- model
  /** d: {els, xyz (Float64Array), real, pairs, coord, cellLines, colors{el:[r,g,b]}, radii{el:r}} */
  setModel(d, fit = false) {
    this.data = d; this.selection = [];
    const n = d.els.length; let ext = 1;
    for (let i = 0; i < n; i++) ext = Math.max(ext, Math.hypot(d.xyz[3 * i], d.xyz[3 * i + 1], d.xyz[3 * i + 2]));
    this.extent = ext + 2;
    this._polyCache = null;
    this.rebuild();
    if (fit) this.fit();
  }
  setOptions(o) { Object.assign(this.opts, o); this.renderer.setClearColor(this.opts.bg, this.opts.transparent ? 0 : 1); this.rebuild(); }
  setHidden(mask) { this.hidden = mask; this.rebuild(); }
  _clear() { for (const ch of [...this.model.children]) { this.model.remove(ch); ch.geometry?.dispose(); if (ch.material) (Array.isArray(ch.material) ? ch.material : [ch.material]).forEach((m) => m.dispose()); } }
  colorOf(i) {
    const d = this.data, e = d.els[i];
    if (this.opts.highlight && d.coord) {
      const full = this._fullCN?.[e] ?? 0, cn = d.coord[i];
      if (cn < full) return CN_COLORS[Math.min(cn, 3)] || CN_COLORS[0];
    }
    return d.colors[e] || [200, 120, 200];
  }
  rebuild() {
    this._clear();
    const d = this.data; if (!d) { this.request(); return; }
    const o = this.opts, n = d.els.length, vis = (i) => !this.hidden || !this.hidden[i];
    this._fullCN = {};
    if (d.coord) d.els.forEach((e, i) => { this._fullCN[e] = Math.max(this._fullCN[e] || 0, d.coord[i]); });
    const P = (i) => new THREE.Vector3(d.xyz[3 * i], d.xyz[3 * i + 1], d.xyz[3 * i + 2]);
    const rad = (i) => (o.style === "space" ? 1 : o.style === "stick" ? 0 : o.atomScale) * (d.radii[d.els[i]] || 1);
    const idx = []; for (let i = 0; i < n; i++) if (vis(i)) idx.push(i);
    const seg = n > 30000 ? [6, 4] : n > 8000 ? [10, 7] : n > 2000 ? [14, 10] : [22, 16];
    const poly = o.style === "poly" ? this._polyhedra() : null;
    // atoms
    if (o.style !== "wire" && idx.length) {
      const g = new THREE.SphereGeometry(1, seg[0], seg[1]);
      const m = new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0.05 });
      const mesh = new THREE.InstancedMesh(g, m, idx.length), M = new THREE.Matrix4(), col = new THREE.Color();
      idx.forEach((i, k) => {
        let r = rad(i); if (o.style === "stick") r = o.bondRadius;
        M.makeScale(r, r, r).setPosition(P(i)); mesh.setMatrixAt(k, M);
        const c = this.colorOf(i); col.setRGB(c[0] / 255, c[1] / 255, c[2] / 255, THREE.SRGBColorSpace); mesh.setColorAt(k, col);
      });
      mesh.userData.index = idx; mesh.name = "atoms"; this.model.add(mesh); this.atomMesh = mesh;
    } else this.atomMesh = null;
    // bonds
    const pairs = d.pairs || [];
    if (["ball", "stick", "wire", "poly"].includes(o.style) && pairs.length) {
      const hidden = poly ? poly.hidden : null, list = [];
      for (let k = 0; k < pairs.length; k += 2) { const a = pairs[k], b = pairs[k + 1]; if (vis(a) && vis(b) && !(hidden && hidden.has(k / 2))) list.push([a, b]); }
      if (o.style === "wire") {
        const pos = new Float32Array(list.length * 12), cols = new Float32Array(list.length * 12);
        list.forEach(([a, b], k) => {
          const A = P(a), B = P(b), M = A.clone().add(B).multiplyScalar(0.5), ca = this.colorOf(a), cb = this.colorOf(b);
          [A, M, M, B].forEach((v, q) => { pos.set([v.x, v.y, v.z], k * 12 + q * 3); const c = q < 2 ? ca : cb; cols.set([c[0] / 255, c[1] / 255, c[2] / 255], k * 12 + q * 3); });
        });
        const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.BufferAttribute(pos, 3)); g.setAttribute("color", new THREE.BufferAttribute(cols, 3));
        this.model.add(new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true })));
      } else if (list.length) {
        const g = new THREE.CylinderGeometry(1, 1, 1, n > 8000 ? 6 : 10, 1, true); g.translate(0, 0.5, 0);
        const m = new THREE.MeshStandardMaterial({ roughness: 0.5 }), split = o.bondColor === "split";
        const mesh = new THREE.InstancedMesh(g, m, list.length * 2), M = new THREE.Matrix4(), q = new THREE.Quaternion(), up = new THREE.Vector3(0, 1, 0), col = new THREE.Color();
        list.forEach(([a, b], k) => {
          const A = P(a), B = P(b), dir = B.clone().sub(A), L = dir.length(); dir.normalize(); q.setFromUnitVectors(up, dir);
          [[A, a], [B, b]].forEach(([S, i], h) => {
            const v = h === 0 ? dir : dir.clone().negate(), qq = h === 0 ? q : new THREE.Quaternion().setFromUnitVectors(up, v);
            M.compose(S, qq, new THREE.Vector3(o.bondRadius, L / 2, o.bondRadius)); mesh.setMatrixAt(2 * k + h, M);
            const c = split ? this.colorOf(i) : [150, 150, 150]; col.setRGB(c[0] / 255, c[1] / 255, c[2] / 255, THREE.SRGBColorSpace); mesh.setColorAt(2 * k + h, col);
          });
        });
        this.model.add(mesh);
      }
    }
    // polyhedra
    if (poly && poly.faces.length) {
      const pos = [], cols = [], edges = [];
      for (const [f, centre] of poly.faces) {
        if (!vis(centre)) continue;
        const c = this.colorOf(centre).map((v) => v / 255);
        for (let t = 1; t + 1 < f.length; t++) for (const v of [f[0], f[t], f[t + 1]]) { pos.push(d.xyz[3 * v], d.xyz[3 * v + 1], d.xyz[3 * v + 2]); cols.push(...c); }
        for (let t = 0; t < f.length; t++) { const a = f[t], b = f[(t + 1) % f.length]; edges.push(d.xyz[3 * a], d.xyz[3 * a + 1], d.xyz[3 * a + 2], d.xyz[3 * b], d.xyz[3 * b + 1], d.xyz[3 * b + 2]); }
      }
      const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute("color", new THREE.Float32BufferAttribute(cols, 3)); g.computeVertexNormals();
      const mat = new THREE.MeshStandardMaterial({ vertexColors: true, transparent: o.polyAlpha < 0.999, opacity: o.polyAlpha, side: THREE.DoubleSide, flatShading: true, depthWrite: o.polyAlpha >= 0.999, roughness: 0.55 });
      const mesh = new THREE.Mesh(g, mat); mesh.renderOrder = 2; this.model.add(mesh);
      const eg = new THREE.BufferGeometry(); eg.setAttribute("position", new THREE.Float32BufferAttribute(edges, 3));
      this.model.add(new THREE.LineSegments(eg, new THREE.LineBasicMaterial({ color: 0x333333, transparent: true, opacity: 0.6 })));
    }
    // unit cell edges
    if (o.showCell && d.cellLines && d.cellLines.length) {
      const pos = new Float32Array(d.cellLines.flat(2));
      const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
      this.model.add(new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: 0x555555 })));
    }
    // selection rings
    if (this.selection.length) {
      const g = new THREE.SphereGeometry(1, 16, 12), m = new THREE.MeshBasicMaterial({ color: 0xe600a0, wireframe: true, transparent: true, opacity: 0.85 });
      for (const i of this.selection) { const s = new THREE.Mesh(g, m), r = Math.max(rad(i), 0.3) * 1.25 + 0.1; s.scale.set(r, r, r); s.position.copy(P(i)); this.model.add(s); }
    }
    this.request();
  }
  _polyhedra() {
    const d = this.data, o = this.opts, key = o.polyEls.join(",") + "|" + o.polyMin;
    if (this._polyCache && this._polyCache.key === key) return this._polyCache;
    const n = d.els.length, nb = Array.from({ length: n }, () => []), pairOf = Array.from({ length: n }, () => []), pairs = d.pairs;
    for (let k = 0; k < pairs.length; k += 2) { const a = pairs[k], b = pairs[k + 1]; nb[a].push(b); nb[b].push(a); pairOf[a].push(k / 2); pairOf[b].push(k / 2); }
    const faces = [], hidden = new Set(), env = new Map(), pe = new Set(o.polyEls);
    for (let k = 0; k < pairs.length; k += 2) if (!pe.has(d.els[pairs[k]]) && !pe.has(d.els[pairs[k + 1]])) hidden.add(k / 2);
    for (let i = 0; i < n; i++) {
      if (!pe.has(d.els[i]) || nb[i].length < o.polyMin || nb[i].length > 14) continue;
      let ids = [...nb[i]]; if (ids.length === 3) ids.push(i);
      const rel = ids.map((j) => [0, 1, 2].map((q) => Math.round((d.xyz[3 * j + q] - d.xyz[3 * i + q]) * 100) / 100));
      const order = ids.map((_, q) => q).sort((a, b) => rel[a][0] - rel[b][0] || rel[a][1] - rel[b][1] || rel[a][2] - rel[b][2]);
      ids = order.map((q) => ids[q]);
      const k = order.map((q) => rel[q].join(",")).join(";");
      let fs = env.get(k);
      if (fs === undefined) { fs = hullFaces(ids.map((j) => [d.xyz[3 * j], d.xyz[3 * j + 1], d.xyz[3 * j + 2]])); env.set(k, fs); }
      for (const f of fs) faces.push([f.map((q) => ids[q]), i]);
      if (fs.length) pairOf[i].forEach((p) => hidden.add(p));
    }
    return (this._polyCache = { key, faces, hidden });
  }

  // ---------------------------------------------------------------- camera
  fit() { this.zoom = 1; this.pan = [0, 0]; this.request(); }
  /** Keeps the model centred in the part of the screen that a panel does not cover. */
  setOffset(dx, dy, scale = 1) { if (dx !== this.offset[0] || dy !== this.offset[1] || scale !== this.viewScale) { this.offset = [dx, dy]; this.viewScale = scale; this.request(); } }
  _camera() {
    const w = this.w, h = this.h, s = Math.min(w, h), half = (this.extent * 1.08) / (this.zoom * this.viewScale);
    const pan = [this.pan[0] + this.offset[0], this.pan[1] + this.offset[1]];
    if (this.perspective > 0.01) {
      const c = this.persp, fov = 12 + 50 * this.perspective; c.fov = fov; c.aspect = w / h;
      const dist = half / Math.tan((fov * Math.PI) / 360); c.position.set((-pan[0] * half * 2) / s, (pan[1] * half * 2) / s, dist + this.extent);
      c.near = Math.max(0.1, dist - this.extent * 2); c.far = dist + this.extent * 4; c.lookAt(c.position.x, c.position.y, 0); c.updateProjectionMatrix(); return c;
    }
    const c = this.ortho, sx = (half * w) / s, sy = (half * h) / s, px = (-pan[0] * 2 * half) / s, py = (pan[1] * 2 * half) / s;
    c.left = -sx + px; c.right = sx + px; c.top = sy + py; c.bottom = -sy + py; c.position.set(0, 0, this.extent * 4); c.near = 0.01; c.far = this.extent * 10; c.updateProjectionMatrix();
    return c;
  }
  pixelsPerA() { return (Math.min(this.w, this.h) / (2 * this.extent * 1.08)) * this.zoom * this.viewScale; }
  _draw() { this.renderer.render(this.scene, this._camera()); this.onChange(); }
  rotate(axis, deg) { const q = new THREE.Quaternion().setFromAxisAngle(axis, (deg * Math.PI) / 180); this.root.quaternion.premultiply(q); this.request(); }
  /** Turns the model so that direction v (model coordinates) points at the viewer, with `up` as close to up as possible. */
  lookAlong(v, up = [0, 0, 1]) {
    const z = new THREE.Vector3(...v).normalize();
    let u = new THREE.Vector3(...up); if (Math.abs(u.dot(z)) > 0.95) u = new THREE.Vector3(0, 1, 0); if (Math.abs(u.dot(z)) > 0.95) u = new THREE.Vector3(1, 0, 0);
    const x = new THREE.Vector3().crossVectors(u, z).normalize(), y = new THREE.Vector3().crossVectors(z, x);
    const m = new THREE.Matrix4().makeBasis(x, y, z).transpose();
    this.root.quaternion.setFromRotationMatrix(m); this.request();
  }
  setAngles(az, el) {
    // same convention as the desktop app: azimuth around z, then elevation
    const q1 = new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(1, 0, 0), -Math.PI / 2);
    const q2 = new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(0, 1, 0), (-az * Math.PI) / 180);
    const q3 = new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(1, 0, 0), (el * Math.PI) / 180);
    this.root.quaternion.copy(q3.multiply(q2).multiply(q1)); this.request();
  }
  /** 3x3 rows: screen x, screen y, toward viewer (model coordinates), as the desktop app's view matrix. */
  viewMatrix() { const m = new THREE.Matrix4().makeRotationFromQuaternion(this.root.quaternion).elements; return [[m[0], m[4], m[8]], [m[1], m[5], m[9]], [m[2], m[6], m[10]]]; }
  quaternion() { return this.root.quaternion.toArray(); }
  setQuaternion(a) { this.root.quaternion.fromArray(a); this.request(); }

  // ---------------------------------------------------------------- picking
  pick(x, y) {
    if (!this.atomMesh) return -1;
    const ray = new THREE.Raycaster(), ndc = new THREE.Vector2((x / this.w) * 2 - 1, -(y / this.h) * 2 + 1);
    ray.setFromCamera(ndc, this._camera());
    const hit = ray.intersectObject(this.atomMesh, false)[0];
    return hit && hit.instanceId !== undefined ? this.atomMesh.userData.index[hit.instanceId] : -1;
  }
  screenOf(i) { const d = this.data, v = new THREE.Vector3(d.xyz[3 * i], d.xyz[3 * i + 1], d.xyz[3 * i + 2]).applyQuaternion(this.root.quaternion).project(this._camera()); return [((v.x + 1) / 2) * this.w, ((1 - v.y) / 2) * this.h]; }
  setSelection(sel) { this.selection = sel; this.rebuild(); }

  // ---------------------------------------------------------------- input: mouse, touch, keys
  _initInput() {
    const c = this.canvas, pts = new Map(); let last = null, moved = 0, downTime = 0, lastTap = 0, pinch = null, lpTimer = null;
    c.style.touchAction = "none";
    c.addEventListener("pointerdown", (e) => {
      c.setPointerCapture(e.pointerId); pts.set(e.pointerId, [e.offsetX, e.offsetY]);
      if (pts.size === 1) { last = [e.offsetX, e.offsetY, e.button, e.shiftKey]; moved = 0; downTime = performance.now();
        clearTimeout(lpTimer); lpTimer = setTimeout(() => { if (moved < 6 && pts.size === 1) { this.onPick?.(this.pick(e.offsetX, e.offsetY), { long: true }); last = null; } }, 550); }
      if (pts.size === 2) { const [a, b] = [...pts.values()]; pinch = { d: Math.hypot(a[0] - b[0], a[1] - b[1]), z: this.zoom, m: [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], pan: [...this.pan] }; clearTimeout(lpTimer); }
    });
    c.addEventListener("pointermove", (e) => {
      if (!pts.has(e.pointerId)) return;
      pts.set(e.pointerId, [e.offsetX, e.offsetY]);
      if (pts.size === 2 && pinch) {
        const [a, b] = [...pts.values()], dd = Math.hypot(a[0] - b[0], a[1] - b[1]), m = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
        this.zoom = Math.max(0.05, Math.min(60, (pinch.z * dd) / pinch.d)); this.pan = [pinch.pan[0] + (m[0] - pinch.m[0]), pinch.pan[1] + (m[1] - pinch.m[1])]; moved = 99; this.request(); return;
      }
      if (!last) return;
      const dx = e.offsetX - last[0], dy = e.offsetY - last[1]; moved += Math.abs(dx) + Math.abs(dy);
      if (moved > 6) clearTimeout(lpTimer);
      if (last[2] === 2 || last[2] === 1 || e.ctrlKey && !e.shiftKey && false) { this.pan[0] += dx; this.pan[1] += dy; }
      else if (e.shiftKey) this.rotate(new THREE.Vector3(0, 0, 1), dx * 0.5);
      else { const k = 0.45; this.rotate(new THREE.Vector3(0, 1, 0), dx * k); this.rotate(new THREE.Vector3(1, 0, 0), dy * k); }
      last[0] = e.offsetX; last[1] = e.offsetY; this.request();
    });
    const up = (e) => {
      clearTimeout(lpTimer);
      const wasOne = pts.size === 1; pts.delete(e.pointerId);
      if (pts.size < 2) pinch = null;
      if (wasOne && last && moved < 6 && performance.now() - downTime < 500) {
        const now = performance.now();
        if (now - lastTap < 300) { this.fit(); this.onPick?.(-2, {}); } else this.onPick?.(this.pick(e.offsetX, e.offsetY), { shift: e.shiftKey || e.metaKey || e.ctrlKey });
        lastTap = now;
      }
      if (!pts.size) last = null;
    };
    c.addEventListener("pointerup", up); c.addEventListener("pointercancel", up);
    c.addEventListener("contextmenu", (e) => e.preventDefault());
    c.addEventListener("wheel", (e) => { e.preventDefault(); this.zoom = Math.max(0.05, Math.min(60, this.zoom * Math.exp(-e.deltaY * 0.0015))); this.request(); }, { passive: false });
  }

  // ---------------------------------------------------------------- pictures
  snapshot(longSide = 2400, transparent = false) {
    const w = this.w, h = this.h, s = longSide / Math.max(w, h), pr = this.renderer.getPixelRatio();
    const bg = this.renderer.getClearAlpha();
    this.renderer.setPixelRatio(s); this.renderer.setSize(w, h, false);
    this.renderer.setClearColor(this.opts.bg, transparent ? 0 : 1);
    this.renderer.render(this.scene, this._camera());
    const url = this.canvas.toDataURL("image/png");
    this.renderer.setPixelRatio(pr); this.renderer.setSize(w, h, false); this.renderer.setClearColor(this.opts.bg, bg); this.request();
    return url;
  }
}

// convex hull faces of a few points, coplanar triangles merged (port of render.polyhedron_faces)
export function hullFaces(pts) {
  const n = pts.length, tris = [], S = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const X = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], D = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) {
    const nr = X(S(pts[j], pts[i]), S(pts[k], pts[i]));
    if (Math.hypot(...nr) < 1e-6) continue;
    let pos = true, neg = true;
    for (const p of pts) { const s = D(S(p, pts[i]), nr); if (s > 1e-6) neg = false; if (s < -1e-6) pos = false; }
    if (pos || neg) tris.push([i, j, k]);
  }
  const c = [0, 1, 2].map((q) => pts.reduce((s, p) => s + p[q], 0) / n), groups = [];
  for (const [i, j, k] of tris) {
    let nr = X(S(pts[j], pts[i]), S(pts[k], pts[i])); const L = Math.hypot(...nr); nr = nr.map((v) => v / L);
    if (D(nr, S(pts[i], c)) < 0) nr = nr.map((v) => -v);
    const off = D(nr, pts[i]);
    const g = groups.find((g) => D(g[0], nr) > 0.995 && Math.abs(g[1] - off) < 0.05 * Math.max(1, Math.abs(off)));
    if (g) [i, j, k].forEach((v) => g[2].add(v)); else groups.push([nr, off, new Set([i, j, k])]);
  }
  return groups.map(([nr, , set]) => {
    const idx = [...set], fc = [0, 1, 2].map((q) => idx.reduce((s, v) => s + pts[v][q], 0) / idx.length);
    let u = S(pts[idx[0]], fc); const lu = Math.hypot(...u) || 1; u = u.map((v) => v / lu);
    const w = X(nr, u);
    return idx.map((v) => [v, Math.atan2(D(S(pts[v], fc), w), D(S(pts[v], fc), u))]).sort((a, b) => a[1] - b[1]).map((a) => a[0]);
  });
}
