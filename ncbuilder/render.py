"""Draws a cluster as a shaded picture with Pillow (no OpenGL needed).

Everything is drawn back to front: shaded sphere sprites for atoms, shaded
lines for bonds, translucent polygons for coordination polyhedra.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from PIL import Image, ImageDraw, ImageFont

LIGHT = np.array([-0.45, 0.55, 0.70])
LIGHT = LIGHT / np.linalg.norm(LIGHT)
HALF = LIGHT + np.array([0, 0, 1.0])
HALF = HALF / np.linalg.norm(HALF)

_sprites = {}
_fonts = {}


def font(size):
    size = max(6, int(size))
    if size not in _fonts:
        f = None
        for name in ("DejaVuSans.ttf", "arial.ttf", "Arial.ttf", "Helvetica.ttc", "LiberationSans-Regular.ttf"):
            try:
                f = ImageFont.truetype(name, size)
                break
            except Exception:
                continue
        if f is None:
            try:
                f = ImageFont.load_default(size)
            except TypeError:
                f = ImageFont.load_default()
        _fonts[size] = f
    return _fonts[size]


def sphere_sprite(r, color, gloss, outline, fog, bg):
    """(RGB image, L mask) of a shaded sphere of radius r pixels."""
    key = (round(r * 2), color, round(gloss, 2), outline, fog, bg)
    hit = _sprites.get(key)
    if hit:
        return hit
    r = max(key[0] / 2.0, 0.75)
    size = int(math.ceil(r)) * 2 + 3
    c = size / 2.0
    yy, xx = np.mgrid[0:size, 0:size] + 0.5
    dx, dy = (xx - c) / r, (c - yy) / r
    d2 = dx * dx + dy * dy
    d = np.sqrt(d2)
    nz = np.sqrt(np.clip(1 - d2, 0, 1))
    diff = np.clip(dx * LIGHT[0] + dy * LIGHT[1] + nz * LIGHT[2], 0, 1)
    spec = np.clip(dx * HALF[0] + dy * HALF[1] + nz * HALF[2], 0, 1) ** 45 * gloss
    col = np.array(color, float)
    rgb = col[None, None] * (0.40 + 0.62 * diff)[..., None] + 255 * spec[..., None]
    if outline:
        ow = max(1.0, r * 0.07)
        edge = np.clip((d * r - (r - ow)) / 1.0, 0, 1)
        rgb = rgb * (1 - 0.8 * edge)[..., None]
    if fog:
        rgb = rgb * (1 - fog) + np.array(bg, float) * fog
    alpha = np.clip(r - d * r + 0.5, 0, 1)
    out = (Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8), "RGB"),
           Image.fromarray((alpha * 255).astype(np.uint8), "L"), size)
    if len(_sprites) > 4000:
        _sprites.clear()
    _sprites[key] = out
    return out


_COMBOS = {}


def hull_faces(pts):
    """Triangles of the convex hull of a few points (all triples tested at once)."""
    pts = np.asarray(pts, float)
    n = len(pts)
    if n < 3:
        return []
    if n not in _COMBOS:
        _COMBOS[n] = np.array(list(itertools.combinations(range(n), 3)))
    T = _COMBOS[n]
    a, b, c = pts[T[:, 0]], pts[T[:, 1]], pts[T[:, 2]]
    nrm = np.cross(b - a, c - a)
    ok = np.linalg.norm(nrm, axis=1) >= 1e-6
    s = np.einsum("tk,tpk->tp", nrm, pts[None, :, :] - a[:, None, :])
    hull = ok & ((s <= 1e-6).all(1) | (s >= -1e-6).all(1))
    return [tuple(t) for t in T[hull].tolist()]


def polyhedron_faces(pts):
    """Faces of the convex hull of a few points, with coplanar triangles
    merged into one polygon. Returns lists of point indices, each ordered
    around its face."""
    pts = np.asarray(pts, float)
    tris = hull_faces(pts)
    groups = []                                        # [(normal, offset, set of indices)]
    c = pts.mean(0)
    for i, j, k in tris:
        n = np.cross(pts[j] - pts[i], pts[k] - pts[i])
        n = n / np.linalg.norm(n)
        if n @ (pts[i] - c) < 0:
            n = -n
        off = n @ pts[i]
        for g in groups:
            if g[0] @ n > 0.995 and abs(g[1] - off) < 0.05 * max(1.0, abs(off)):
                g[2].update((i, j, k))
                break
        else:
            groups.append((n, off, {i, j, k}))
    faces = []
    for n, _off, idx in groups:
        idx = list(idx)
        fc = pts[idx].mean(0)
        u = pts[idx[0]] - fc
        u = u / (np.linalg.norm(u) or 1)
        w = np.cross(n, u)
        ang = [math.atan2((pts[q] - fc) @ w, (pts[q] - fc) @ u) for q in idx]
        faces.append([idx[q] for q in np.argsort(ang)])
    return faces


def view_matrix(azim, elev, roll=0.0):
    """Rows: screen right, screen up, toward the viewer. Same convention as
    matplotlib's 3D view (and the original draw_cluster.py)."""
    a, e, r = np.radians([azim, elev, roll])
    right = np.array([-np.sin(a), np.cos(a), 0.0])
    up = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)])
    toward = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    R = np.array([right, up, toward])
    c, s = np.cos(r), np.sin(r)
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]]) @ R


def view_angles(R):
    """Inverse of view_matrix: (azim, elev, roll) in degrees."""
    t = R[2]
    elev = math.degrees(math.asin(max(-1, min(1, t[2]))))
    if abs(t[2]) > 0.99999:
        azim = 0.0
    else:
        azim = math.degrees(math.atan2(t[1], t[0]))
    R0 = view_matrix(azim, elev)
    roll = math.degrees(math.atan2(R[0] @ R0[1], R[0] @ R0[0]))
    return azim, elev, roll


def rot_axis(axis, deg):
    axis = np.asarray(axis, float)
    axis = axis / np.linalg.norm(axis)
    a = math.radians(deg)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * (K @ K)


def look_along(direction, up_hint=(0, 0, 1)):
    """View matrix with `direction` pointing at the viewer."""
    t = np.asarray(direction, float)
    t = t / np.linalg.norm(t)
    u = np.asarray(up_hint, float)
    if abs(u @ t) > 0.98 * np.linalg.norm(u):
        u = np.array([0, 1.0, 0]) if abs(t[1]) < 0.9 else np.array([1.0, 0, 0])
    r = np.cross(u, t)
    r /= np.linalg.norm(r)
    return np.array([r, np.cross(t, r), t])


def apex_matrix(xyz):
    """Rotation that turns the corner atom (farthest from the centre) to +z.
    Same rule as apex_up() in the original draw_cluster.py."""
    c = xyz - xyz.mean(0)
    far = np.linalg.norm(c, axis=1)
    if far.max() < 1e-6:
        return np.eye(3)
    cand = np.where(far > far.max() - 0.5)[0]
    v = c[cand[np.argmax(c[cand, 2])]]
    v = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0])
    ax = np.cross(v, z)
    s = np.linalg.norm(ax)
    if s < 1e-9:
        return np.eye(3)
    return rot_axis(ax / s, math.degrees(math.atan2(s, v @ z)))


class Scene:
    """What to draw. Colours are (r, g, b) tuples; radii in Angstrom."""

    def __init__(self, xyz, colors, radii, pairs=None, cell_lines=None, polys=None, labels=None,
                 axes=None, axis_names="abc"):
        self.xyz = np.asarray(xyz, float).reshape(-1, 3)
        self.colors = colors
        self.radii = np.asarray(radii, float)
        self.pairs = pairs if pairs is not None else np.zeros((0, 2), int)
        self.cell_lines = cell_lines if cell_lines is not None else np.zeros((0, 2, 3))
        self.polys = polys or []            # [(atom indices of one face, colour, centre atom index)]
        self.hidden_bonds = set()           # pair numbers not drawn (inside polyhedra)
        self.labels = labels
        self.axes = axes                    # 3 direction vectors or None
        self.axis_names = axis_names
        ext = np.linalg.norm(self.xyz, axis=1).max() if len(self.xyz) else 1.0
        self.extent = float(ext + (self.radii.max() if len(self.radii) else 0) + 0.5)


def project(scene, R, zoom, pan, size, persp=0.0, pts=None):
    """Screen x, y (pixels), depth and per-point scale."""
    w, h = size
    p = (scene.xyz if pts is None else pts) @ R.T
    if persp > 0:
        D = scene.extent * (1.2 + 3.0 / persp)
        f = D / (D - p[:, 2])
    else:
        f = np.ones(len(p))
    sx = w / 2 + pan[0] + p[:, 0] * zoom * f
    sy = h / 2 + pan[1] - p[:, 1] * zoom * f
    return sx, sy, p[:, 2], f


def _mix(c, bg, fog):
    if not fog:
        return c
    return tuple(int(a * (1 - fog) + b * fog) for a, b in zip(c, bg))


def _shade(c, k, add=0):
    return tuple(max(0, min(255, int(v * k + add))) for v in c)


class _Prep:
    pass


def _prepare(scene, R, zoom, pan, size, o, bg, fast):
    """Works out what to draw, back to front. Shared by the PNG and SVG back ends."""
    w, h = size
    n = len(scene.xyz)
    style = o.get("style", "ball")
    persp = o.get("persp", 0.0)
    fogamt = 0.0 if fast else o.get("fog", 0.0)
    gloss = o.get("gloss", 0.5)
    outline = bool(o.get("outline", False))
    px = o.get("px", 1.0)                                   # line-width unit (pixels)
    sx, sy, sz, sf = project(scene, R, zoom, pan, size, persp)
    rad = scene.radii
    show_atoms = style != "wire"
    show_bonds = style in ("ball", "stick", "wire", "poly") and len(scene.pairs)
    zmin, zmax = (float(sz.min()), float(sz.max())) if n else (0.0, 1.0)
    zspan = max(zmax - zmin, 1e-6)

    def fog_of(z):
        if not fogamt:
            return 0
        return round(fogamt * 0.85 * (zmax - z) / zspan * 8) / 8.0

    items = []                                              # (depth, kind, data)
    if show_atoms:
        for i in range(n):
            items.append((sz[i], 0, i))
    if show_bonds:
        P = scene.xyz @ R.T
        i, j = scene.pairs[:, 0], scene.pairs[:, 1]
        v = P[j] - P[i]
        L = np.linalg.norm(v, axis=1)
        L[L < 1e-9] = 1e-9
        u = v / L[:, None]
        ri = rad[i] * 0.85 if show_atoms else np.zeros(len(i))
        rj = rad[j] * 0.85 if show_atoms else np.zeros(len(i))
        ok = L > ri + rj
        gap = (L - ri - rj) / 2
        a0 = P[i] + u * ri[:, None]
        mid = a0 + u * gap[:, None]
        b0 = P[j] - u * rj[:, None]
        ax, ay, az, af = project(scene, np.eye(3), zoom, pan, size, persp, a0)
        mx, my, mz, mf = project(scene, np.eye(3), zoom, pan, size, persp, mid)
        bx, by, bz, bf = project(scene, np.eye(3), zoom, pan, size, persp, b0)
        bw = 2 * o.get("bond_radius", 0.09) * zoom
        split = o.get("bond_color", "split") == "split"
        grey = o.get("bond_grey", (138, 138, 138))
        hidden = scene.hidden_bonds if style == "poly" else ()
        for k in np.where(ok)[0]:
            if k in hidden:
                continue
            wpx = bw * mf[k] if style != "wire" else 1.2 * px
            ci = scene.colors[i[k]] if split else grey
            cj = scene.colors[j[k]] if split else grey
            items.append(((az[k] + mz[k]) / 2, 1, (ax[k], ay[k], mx[k], my[k], wpx, ci)))
            items.append(((bz[k] + mz[k]) / 2, 1, (bx[k], by[k], mx[k], my[k], wpx, cj)))
    if style == "poly" and scene.polys:
        alpha = int(255 * o.get("poly_alpha", 0.75))
        V = scene.xyz @ R.T                              # view coordinates (z toward the viewer)
        fl = getattr(scene, "_polyflat", None)
        if fl is None:                                   # flatten the faces once per scene
            lens = np.array([len(f[0]) for f in scene.polys])
            flat = np.concatenate([np.asarray(f[0]) for f in scene.polys])
            starts = np.r_[0, np.cumsum(lens)[:-1]]
            cols = np.array([f[1] for f in scene.polys], float)
            ctrs = np.array([f[2] for f in scene.polys])
            fl = scene._polyflat = (lens, flat, starts, cols, ctrs)
        lens, flat, starts, cols, ctrs = fl
        p0, p1, p2 = V[flat[starts]], V[flat[starts + 1]], V[flat[starts + 2]]
        nrm = np.cross(p1 - p0, p2 - p0)
        ln = np.linalg.norm(nrm, axis=1)
        good = ln > 1e-9
        nrm = nrm / np.where(good, ln, 1)[:, None]
        fc = np.add.reduceat(V[flat], starts, axis=0) / lens[:, None]
        flip = ((fc - V[ctrs]) * nrm).sum(1) < 0
        nrm[flip] *= -1
        front = nrm[:, 2] >= 0
        lam = np.clip(nrm @ LIGHT, 0, None)
        spec = np.clip(nrm @ HALF, 0, None) ** 30 * gloss
        rgb = np.where(front[:, None], cols * (0.42 + 0.68 * lam[:, None]) + 255 * 0.45 * spec[:, None], cols * 0.38)
        rgb = np.clip(rgb, 0, 255).astype(int)
        edge = np.clip(cols * 0.35, 0, 255).astype(int)
        z = fc[:, 2] + np.where(front, 0.02, -0.02)
        sxl, syl = sx.tolist(), sy.tolist()
        fll = flat.tolist()
        for k in np.nonzero(good)[0].tolist():
            st, ln_ = int(starts[k]), int(lens[k])
            zz = float(z[k])
            items.append((zz, 2, ([(sxl[q], syl[q]) for q in fll[st:st + ln_]], tuple(rgb[k].tolist()), alpha,
                                  _mix(tuple(edge[k].tolist()), bg, fog_of(zz)))))
    if o.get("show_cell", True) and len(scene.cell_lines):
        cl = scene.cell_lines.reshape(-1, 3)
        cx, cy, cz, _ = project(scene, R, zoom, pan, size, persp, cl)
        for k in range(0, len(cl), 2):
            items.append(((cz[k] + cz[k + 1]) / 2, 3, (cx[k], cy[k], cx[k + 1], cy[k + 1])))
    items.sort(key=lambda t: t[0])
    P = _Prep()
    P.__dict__.update(dict(w=w, h=h, n=n, style=style, persp=persp, gloss=gloss, outline=outline, px=px, sx=sx,
                           sy=sy, sz=sz, sf=sf, rad=rad, show_atoms=show_atoms, fog_of=fog_of, items=items))
    return P


_DISKS = {}


def _disk(r):
    """Pixel offsets of a disk of radius r, their shading and height above the disk plane."""
    if r not in _DISKS:
        t = np.arange(-r, r + 1)
        dx, dy = np.meshgrid(t, t)
        m = dx ** 2 + dy ** 2 <= r * r + 0.5
        dx, dy = dx[m], dy[m]
        nz = np.sqrt(np.clip(1 - (dx ** 2 + dy ** 2) / (r * r + 0.5), 0, 1))
        nx, ny = dx / (r + 0.5), -dy / (r + 0.5)
        lam = np.clip(nx * LIGHT[0] + ny * LIGHT[1] + nz * LIGHT[2], 0, 1)
        _DISKS[r] = (dx, dy, 0.35 + 0.75 * lam, nz)
    return _DISKS[r]


def render_splat(scene, R, zoom, pan, size, o, bg):
    """Quick picture while the model is being turned: every atom is a shaded disk written into a
    depth buffer with array operations (no bonds). Returns None if it would not be quicker."""
    w, h = size
    if o.get("style") == "wire" or not len(scene.xyz):
        return None
    sx, sy, sz, sf = project(scene, R, zoom, pan, size, o.get("persp", 0.0))
    rp = np.clip(np.round(scene.radii * zoom * sf).astype(int), 1, 60)
    vis = (sx + rp >= 0) & (sx - rp < w) & (sy + rp >= 0) & (sy - rp < h)
    idx = np.nonzero(vis)[0]
    if not idx.size:
        return Image.new("RGB", (w, h), bg)
    if int((np.pi * rp[idx].astype(float) ** 2).sum()) > 12_000_000:
        return None
    cols = np.array(scene.colors, float)
    pix, dep, rgb = [], [], []
    X0, Y0 = np.round(sx).astype(int), np.round(sy).astype(int)
    for r in np.unique(rp[idx]):
        a = idx[rp[idx] == r]
        dx, dy, shade, nz = _disk(int(r))
        X = X0[a, None] + dx[None]
        Y = Y0[a, None] + dy[None]
        Z = sz[a, None] + nz[None] * (r / max(zoom, 1e-6))
        ok = (X >= 0) & (X < w) & (Y >= 0) & (Y < h)
        pix.append((Y * w + X)[ok])
        dep.append(Z[ok])
        rgb.append((cols[a][:, None, :] * shade[None, :, None])[ok])
    pix, dep, rgb = np.concatenate(pix), np.concatenate(dep), np.concatenate(rgb)
    order = np.lexsort((dep, pix))
    pix, rgb = pix[order], rgb[order]
    last = np.r_[pix[1:] != pix[:-1], True]
    out = np.empty((h * w, 3), np.uint8)
    out[:] = bg
    out[pix[last]] = np.clip(rgb[last], 0, 255).astype(np.uint8)
    return Image.fromarray(out.reshape(h, w, 3))


def render(scene, R, zoom, pan, size, o, bg=(255, 255, 255), fast=False, selection=()):
    """Returns an RGB image. o is the dict of display options."""
    w, h = size
    if fast and len(scene.xyz) > 2500 and o.get("style") != "poly":
        # very big pictures are worked out at half size while turning, then enlarged
        writes = float((np.pi * (scene.radii * zoom) ** 2).sum())
        half = writes > 1_500_000
        sz2 = (max(1, w // 2), max(1, h // 2)) if half else size
        img = render_splat(scene, R, zoom / 2 if half else zoom, [p / 2 for p in pan] if half else pan, sz2, o, bg)
        if img is not None:
            return img.resize((w, h), Image.BILINEAR) if half else img
    img = Image.new("RGB", (w, h), bg)
    draw = ImageDraw.Draw(img, "RGBA")
    P = _prepare(scene, R, zoom, pan, size, o, bg, fast)
    n, style, persp, gloss, outline, px = P.n, P.style, P.persp, P.gloss, P.outline, P.px
    sx, sy, sz, sf, rad, show_atoms, fog_of, items = P.sx, P.sy, P.sz, P.sf, P.rad, P.show_atoms, P.fog_of, P.items

    line, paste, polygon = draw.line, img.paste, draw.polygon
    for z, kind, d in items:
        if kind == 0:
            r = rad[d] * zoom * sf[d]
            if r < 0.4:
                continue
            spr, mask, s = sphere_sprite(r, scene.colors[d], gloss, outline, fog_of(z), bg)
            paste(spr, (int(round(sx[d] - s / 2.0)), int(round(sy[d] - s / 2.0))), mask)
        elif kind == 1:
            x1, y1, x2, y2, wpx, col = d
            col = _mix(col, bg, fog_of(z))
            xy = [(x1, y1), (x2, y2)]
            if style == "wire" or fast or wpx < 2.5:
                line(xy, fill=col, width=max(1, int(round(wpx))))
            else:
                if outline:
                    line(xy, fill=_mix((30, 30, 30), bg, fog_of(z)), width=int(round(wpx + 2 * px)))
                line(xy, fill=_shade(col, 0.60), width=max(1, int(round(wpx))))
                line(xy, fill=_shade(col, 0.88), width=max(1, int(round(wpx * 0.62))))
                line(xy, fill=_shade(col, 1.0, 40 * gloss), width=max(1, int(round(wpx * 0.24))))
        elif kind == 2:
            pts, rgb, alpha, edge = d
            polygon(pts, fill=_mix(rgb, bg, fog_of(z)) + (alpha,))
            line(pts + [pts[0]], fill=edge + (230,), width=max(1, int(round(1.1 * px))), joint="curve")
        else:
            line([(d[0], d[1]), (d[2], d[3])], fill=_mix((70, 70, 70), bg, fog_of(z)),
                 width=max(1, int(round(1.3 * px))))

    # ---- things drawn on top
    if scene.labels and show_atoms and not fast:
        for i in np.argsort(sz):
            r = rad[i] * zoom * sf[i]
            if r < 5 * px:
                continue
            f = font(min(r * 0.95, 30 * px))
            c = scene.colors[i]
            dark = (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) < 140
            draw.text((sx[i], sy[i]), scene.labels[i], fill=(255, 255, 255) if dark else (0, 0, 0),
                      font=f, anchor="mm")
    numbered = len(selection) <= 4
    for order, i in enumerate(selection):
        if i >= n:
            continue
        r = max(rad[i] * zoom * sf[i], 4 * px) + 3 * px
        draw.ellipse([sx[i] - r, sy[i] - r, sx[i] + r, sy[i] + r], outline=(230, 0, 160),
                     width=max(2, int(2 * px)))
        if numbered:
            draw.text((sx[i] + r, sy[i] - r), str(order + 1), fill=(230, 0, 160), font=font(13 * px), anchor="lb")
    if o.get("show_axes", True) and scene.axes is not None:
        ox, oy, ln = 52 * px, h - 52 * px, 34 * px
        vs = []
        for vec, name, col in zip(scene.axes, scene.axis_names, ((215, 40, 40), (30, 150, 60), (40, 80, 220))):
            v = R @ (np.asarray(vec, float) / np.linalg.norm(vec))
            vs.append((v[2], v, name, col))
        for _z, v, name, col in sorted(vs, key=lambda t: t[0]):
            ex, ey = ox + v[0] * ln, oy - v[1] * ln
            draw.line([(ox, oy), (ex, ey)], fill=col, width=max(2, int(2.4 * px)))
            m = math.hypot(v[0], v[1])
            if m > 0.15:
                ux, uy = v[0] / m, -v[1] / m
                hx, hy = ex - ux * 8 * px, ey - uy * 8 * px
                draw.polygon([(ex + ux * 3 * px, ey + uy * 3 * px), (hx - uy * 4 * px, hy + ux * 4 * px),
                              (hx + uy * 4 * px, hy - ux * 4 * px)], fill=col)
            draw.text((ox + v[0] * (ln + 11 * px), oy - v[1] * (ln + 11 * px)), name, fill=col,
                      font=font(14 * px), anchor="mm")
    if o.get("show_scale", False) and zoom > 0:
        # With perspective the bar is true for atoms at the depth of the model centre.
        cands = (0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
        fit = [c_ for c_ in cands if c_ * 10 * zoom <= w * 0.3]
        nm = fit[-1] if fit else cands[0]
        bl = nm * 10 * zoom
        x2, y2 = w - 28 * px, h - 30 * px
        fg = o.get("fg") or ((0, 0, 0) if sum(bg) > 380 else (255, 255, 255))
        draw.line([(x2 - bl, y2), (x2, y2)], fill=fg, width=max(2, int(3 * px)))
        draw.text((x2 - bl / 2, y2 - 6 * px), ("%g nm" % nm) + (" (at centre)" if persp > 0.01 else ""),
                  fill=fg, font=font(14 * px), anchor="mb")
    return img


def render_image(scene, R, zoom, pan, size, o, bg=(255, 255, 255), ss=2, transparent=False, selection=()):
    """Final-quality picture: supersampled, optionally with a transparent background."""
    w, h = size
    big = (w * ss, h * ss)
    oo = dict(o, px=ss * o.get("px", 1.0))
    args = (scene, R, zoom * ss, (pan[0] * ss, pan[1] * ss), big, oo)
    if not transparent:
        im = render(*args, bg=bg, selection=selection)
        return im.resize((w, h), Image.LANCZOS) if ss > 1 else im
    # Draw on black and on white; the difference gives the exact opacity.
    args = args[:5] + (dict(oo, fg=(0, 0, 0)),)
    b = render(*args, bg=(0, 0, 0), selection=selection)
    wimg = render(*args, bg=(255, 255, 255), selection=selection)
    if ss > 1:
        b, wimg = b.resize((w, h), Image.LANCZOS), wimg.resize((w, h), Image.LANCZOS)
    B, W = np.asarray(b, float), np.asarray(wimg, float)
    alpha = np.clip(1 - (W - B).mean(2) / 255.0, 0, 1)
    rgb = np.where(alpha[..., None] > 1e-3, B / np.maximum(alpha[..., None], 1e-3), 0)
    out = np.dstack([np.clip(rgb, 0, 255), alpha * 255]).astype(np.uint8)
    return Image.fromarray(out, "RGBA")


# ---------------------------------------------------------------- vector (SVG) output
def _hex(c):
    return "#%02x%02x%02x" % tuple(int(max(0, min(255, v))) for v in c)


def render_svg(scene, R, zoom, pan, size, o, bg=(255, 255, 255), transparent=False, trim=True):
    """The same picture as render(), as an SVG document (text). Atoms are circles with a
    radial gradient, bonds are lines, polyhedra are polygons: all stay sharp at any size
    and can be edited in Inkscape, Illustrator or PowerPoint."""
    w, h = size
    o = dict(o, px=1.0)
    P = _prepare(scene, R, zoom, pan, size, o, bg, False)
    style, persp, gloss, outline, px = P.style, P.persp, P.gloss, P.outline, P.px
    sx, sy, sz, sf, rad, fog_of = P.sx, P.sy, P.sz, P.sf, P.rad, P.fog_of
    out, defs, grads = [], [], {}
    box = [1e18, 1e18, -1e18, -1e18]

    def grow(x0, y0, x1, y1):
        box[0], box[1] = min(box[0], x0), min(box[1], y0)
        box[2], box[3] = max(box[2], x1), max(box[3], y1)

    def grad(col, fog):
        key = (tuple(col), fog)
        if key not in grads:
            gid = "g%d" % len(grads)
            c = np.array(col, float)
            stops = [(0.0, np.clip(c * 1.02 + 255 * 0.55 * gloss, 0, 255)),
                     (0.45, c * (0.40 + 0.62 * 0.85)), (1.0, c * 0.42)]
            fx, fy = 0.5 + LIGHT[0] * 0.38, 0.5 - LIGHT[1] * 0.38
            st = "".join('<stop offset="%.2f" stop-color="%s"/>' % (t, _hex(_mix(tuple(v), bg, fog)))
                         for t, v in stops)
            defs.append('<radialGradient id="%s" cx="0.5" cy="0.5" r="0.5" fx="%.3f" fy="%.3f">%s</radialGradient>'
                        % (gid, fx, fy, st))
            grads[key] = gid
        return grads[key]

    for z, kind, d in P.items:
        f = fog_of(z)
        if kind == 0:
            r = rad[d] * zoom * sf[d]
            if r < 0.4:
                continue
            col = scene.colors[d]
            stroke = ' stroke="%s" stroke-width="%.2f"' % (_hex(_mix((30, 30, 30), bg, f)), max(1.0, r * 0.07)) \
                if outline else ""
            out.append('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="url(#%s)"%s/>' % (sx[d], sy[d], r, grad(col, f), stroke))
            grow(sx[d] - r, sy[d] - r, sx[d] + r, sy[d] + r)
        elif kind == 1:
            x1, y1, x2, y2, wpx, col = d
            col = _mix(col, bg, f)
            ln = '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f" stroke-linecap="round"/>'
            if style == "wire" or wpx < 2.5:
                out.append(ln % (x1, y1, x2, y2, _hex(col), max(1.0, wpx)))
            else:
                if outline:
                    out.append(ln % (x1, y1, x2, y2, _hex(_mix((30, 30, 30), bg, f)), wpx + 2 * px))
                out.append(ln % (x1, y1, x2, y2, _hex(_shade(col, 0.60)), wpx))
                out.append(ln % (x1, y1, x2, y2, _hex(_shade(col, 0.88)), wpx * 0.62))
                out.append(ln % (x1, y1, x2, y2, _hex(_shade(col, 1.0, 40 * gloss)), wpx * 0.24))
            grow(min(x1, x2) - wpx, min(y1, y2) - wpx, max(x1, x2) + wpx, max(y1, y2) + wpx)
        elif kind == 2:
            pts, rgb, alpha, edge = d
            pp = " ".join("%.2f,%.2f" % q for q in pts)
            out.append('<polygon points="%s" fill="%s" fill-opacity="%.3f" stroke="%s" stroke-opacity="0.9" '
                       'stroke-width="%.2f" stroke-linejoin="round"/>'
                       % (pp, _hex(_mix(rgb, bg, f)), alpha / 255.0, _hex(edge), 1.1 * px))
            xs, ys = [q[0] for q in pts], [q[1] for q in pts]
            grow(min(xs), min(ys), max(xs), max(ys))
        else:
            out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f"/>'
                       % (d[0], d[1], d[2], d[3], _hex(_mix((70, 70, 70), bg, f)), 1.3 * px))
            grow(min(d[0], d[2]), min(d[1], d[3]), max(d[0], d[2]), max(d[1], d[3]))
    txt = '<text x="%.2f" y="%.2f" font-size="%.1f" fill="%s" text-anchor="%s" dominant-baseline="%s" ' \
          'font-family="DejaVu Sans, Arial, Helvetica, sans-serif">%s</text>'
    if scene.labels and P.show_atoms:
        for i in np.argsort(sz):
            r = rad[i] * zoom * sf[i]
            if r < 5 or not scene.labels[i]:
                continue
            c = scene.colors[i]
            dark = (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) < 140
            out.append(txt % (sx[i], sy[i], min(r * 0.95, 30), "#ffffff" if dark else "#000000", "middle",
                              "central", scene.labels[i]))
    fg = (0, 0, 0) if sum(bg) > 380 or transparent else (255, 255, 255)
    if o.get("show_axes", True) and scene.axes is not None:
        ox, oy, ln = 52.0, h - 52.0, 34.0
        vs = []
        for vec, name, col in zip(scene.axes, scene.axis_names, ((215, 40, 40), (30, 150, 60), (40, 80, 220))):
            v = R @ (np.asarray(vec, float) / np.linalg.norm(vec))
            vs.append((v[2], v, name, col))
        for _z, v, name, col in sorted(vs, key=lambda t: t[0]):
            ex, ey = ox + v[0] * ln, oy - v[1] * ln
            out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="2.4"/>'
                       % (ox, oy, ex, ey, _hex(col)))
            m = math.hypot(v[0], v[1])
            if m > 0.15:
                ux, uy = v[0] / m, -v[1] / m
                hx, hy = ex - ux * 8, ey - uy * 8
                pts = [(ex + ux * 3, ey + uy * 3), (hx - uy * 4, hy + ux * 4), (hx + uy * 4, hy - ux * 4)]
                out.append('<polygon points="%s" fill="%s"/>' % (" ".join("%.2f,%.2f" % q for q in pts), _hex(col)))
            tx, ty = ox + v[0] * (ln + 11), oy - v[1] * (ln + 11)
            out.append(txt % (tx, ty, 14, _hex(col), "middle", "central", name))
        grow(ox - ln - 20, oy - ln - 20, ox + ln + 20, oy + ln + 20)
    if o.get("show_scale", False) and zoom > 0:
        cands = (0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
        fit = [c_ for c_ in cands if c_ * 10 * zoom <= w * 0.3]
        nm = fit[-1] if fit else cands[0]
        bl = nm * 10 * zoom
        x2, y2 = w - 28.0, h - 30.0
        out.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="3"/>'
                   % (x2 - bl, y2, x2, y2, _hex(fg)))
        out.append(txt % (x2 - bl / 2, y2 - 6, 14, _hex(fg), "middle", "auto",
                          ("%g nm" % nm) + (" (at centre)" if persp > 0.01 else "")))
        grow(x2 - bl - 4, y2 - 26, x2 + 4, y2 + 4)
    if trim and box[2] > box[0]:
        m = 0.012 * max(w, h) + 2
        vx, vy = max(box[0] - m, 0), max(box[1] - m, 0)
        vw, vh = min(box[2] + m, w) - vx, min(box[3] + m, h) - vy
    else:
        vx, vy, vw, vh = 0, 0, w, h
    head = ['<?xml version="1.0" encoding="UTF-8"?>',
            '<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="%.0f" height="%.0f" viewBox="%.2f %.2f %.2f %.2f">'
            % (vw, vh, vx, vy, vw, vh),
            '<title>Nanocrystal Builder</title>']
    if defs:
        head.append("<defs>%s</defs>" % "".join(defs))
    if not transparent:
        head.append('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s"/>' % (vx, vy, vw, vh, _hex(bg)))
    return "\n".join(head + out + ["</svg>", ""])
