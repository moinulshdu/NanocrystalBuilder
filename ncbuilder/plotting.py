"""Small plotting helpers drawn with Pillow (no matplotlib needed): line plots
with nice ticks, legends and labels, and false-colour images with a colour bar."""
from __future__ import annotations

import math

import numpy as np
from PIL import Image, ImageDraw, ImageFont

PALETTE = ["#1d4ed8", "#e4572e", "#17a398", "#f3a712", "#7b2cbf", "#4c956c", "#d62976", "#6c757d",
           "#0ea5e9", "#a16207"]
_FONTS = {}


def font(size):
    if size in _FONTS:
        return _FONTS[size]
    names = ["DejaVuSans.ttf", "Arial.ttf", "arial.ttf", "segoeui.ttf", "Helvetica.ttc",
             "/System/Library/Fonts/Supplemental/Arial.ttf", "/Library/Fonts/Arial.ttf",
             "/System/Library/Fonts/Helvetica.ttc", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
             "C:/Windows/Fonts/segoeui.ttf", "C:/Windows/Fonts/arial.ttf"]
    f = None
    for n in names:
        try:
            f = ImageFont.truetype(n, size)
            break
        except (OSError, IOError):
            continue
    if f is None:
        try:
            f = ImageFont.load_default(size=size)
        except TypeError:
            f = ImageFont.load_default()
    _FONTS[size] = f
    return f


def nice_ticks(lo, hi, n=6):
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return [lo]
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if m * mag >= raw:
            step = m * mag
            break
    start = math.ceil(lo / step - 1e-9) * step
    out = []
    v = start
    while v <= hi + 1e-9 * step:
        out.append(round(v, 10))
        v += step
    return out


def _fmt(v, step):
    if step >= 1 or v == 0:
        return "%g" % round(v, 6)
    d = max(0, -int(math.floor(math.log10(step))) + (1 if step * 10 ** -math.floor(math.log10(step)) == 2.5 else 0))
    return "%.*f" % (d, v)


def _text(dr, xy, s, f, fill, anchor="la"):
    try:
        dr.text(xy, s, font=f, fill=fill, anchor=anchor)
    except (TypeError, ValueError):                     # old Pillow without anchors
        w, h = dr.textsize(s, font=f) if hasattr(dr, "textsize") else (len(s) * f.size // 2, f.size)
        x, y = xy
        if anchor[0] == "m":
            x -= w / 2
        elif anchor[0] == "r":
            x -= w
        if anchor[1] == "m":
            y -= h / 2
        elif anchor[1] in "bd":
            y -= h
        dr.text((x, y), s, font=f, fill=fill)


class Axes:
    """Pixel mapping of the last plot, for the mouse read-out."""

    def __init__(self, box, xlim, ylim, ss):
        self.box, self.xlim, self.ylim, self.ss = box, xlim, ylim, ss

    def data(self, px, py):
        x0, y0, x1, y1 = [v / self.ss for v in self.box]
        if not (x0 <= px <= x1 and y0 <= py <= y1):
            return None
        fx = (px - x0) / (x1 - x0)
        fy = (y1 - py) / (y1 - y0)
        return (self.xlim[0] + fx * (self.xlim[1] - self.xlim[0]), self.ylim[0] + fy * (self.ylim[1] - self.ylim[0]))


def line_plot(w, h, series, xlabel="", ylabel="", title="", xlim=None, ylim=None, zero_line=True,
              marks=None, logy=False, note=""):
    """series: [(x, y, label, colour or None, width)]. marks: [(x, text)] drawn as small ticks at the top."""
    ss = 2
    W, H = int(w * ss), int(h * ss)
    im = Image.new("RGB", (W, H), "white")
    dr = ImageDraw.Draw(im)
    ft, fl, fs = font(13 * ss), font(12 * ss), font(10 * ss)
    left, right, top, bottom = 74 * ss, 18 * ss, (34 if title else 16) * ss, 52 * ss
    box = (left, top, W - right, H - bottom)
    xs = [np.asarray(s[0], float) for s in series]
    ys = [np.asarray(s[1], float) for s in series]
    if logy:
        ys = [np.log10(np.clip(y, 1e-12, None)) for y in ys]
    if xlim is None:
        xlim = (min(float(np.nanmin(x)) for x in xs), max(float(np.nanmax(x)) for x in xs)) if xs else (0, 1)
    if ylim is None:
        vals = [y[(x >= xlim[0]) & (x <= xlim[1]) & np.isfinite(y)] for x, y in zip(xs, ys)]
        vals = [v for v in vals if v.size]
        if vals:
            lo, hi = min(float(v.min()) for v in vals), max(float(v.max()) for v in vals)
        else:
            lo, hi = 0.0, 1.0
        pad = (hi - lo) * 0.06 or 1.0
        ylim = (lo - pad, hi + pad)
    if xlim[1] <= xlim[0]:
        xlim = (xlim[0], xlim[0] + 1)
    if ylim[1] <= ylim[0]:
        ylim = (ylim[0] - 1, ylim[0] + 1)
    X = lambda v: box[0] + (v - xlim[0]) / (xlim[1] - xlim[0]) * (box[2] - box[0])
    Y = lambda v: box[3] - (v - ylim[0]) / (ylim[1] - ylim[0]) * (box[3] - box[1])
    grid = (232, 236, 242)
    xt, yt = nice_ticks(*xlim), nice_ticks(*ylim, n=5)
    for v in xt:
        dr.line([(X(v), box[1]), (X(v), box[3])], fill=grid, width=ss)
    for v in yt:
        dr.line([(box[0], Y(v)), (box[2], Y(v))], fill=grid, width=ss)
    if zero_line and ylim[0] < 0 < ylim[1] and not logy:
        dr.line([(box[0], Y(0)), (box[2], Y(0))], fill=(170, 178, 190), width=ss)
    for k, ((_x, _y, label, col, wid), x, y) in enumerate(zip(series, xs, ys)):
        col = col or PALETTE[k % len(PALETTE)]
        m = np.isfinite(y)
        x, y = x[m], np.clip(y[m], ylim[0] - (ylim[1] - ylim[0]), ylim[1] + (ylim[1] - ylim[0]))
        if x.size < 2:
            continue
        step = max(1, int(x.size / (box[2] - box[0]) / 1.5))
        pts = list(zip(X(x[::step]).tolist(), Y(y[::step]).tolist()))
        dr.line(pts, fill=col, width=max(1, int(round((wid or 1.6) * ss))), joint="curve")
    dr.rectangle(box, outline=(120, 128, 140), width=ss)
    d = xt[1] - xt[0] if len(xt) > 1 else 1
    for v in xt:
        dr.line([(X(v), box[3]), (X(v), box[3] + 5 * ss)], fill=(90, 98, 110), width=ss)
        _text(dr, (X(v), box[3] + 8 * ss), _fmt(v, d), fs, (60, 66, 76), "ma")
    d = yt[1] - yt[0] if len(yt) > 1 else 1
    for v in yt:
        dr.line([(box[0] - 5 * ss, Y(v)), (box[0], Y(v))], fill=(90, 98, 110), width=ss)
        _text(dr, (box[0] - 8 * ss, Y(v)), ("10^%s" % _fmt(v, d)) if logy else _fmt(v, d), fs, (60, 66, 76), "rm")
    _text(dr, ((box[0] + box[2]) / 2, H - 14 * ss), xlabel, fl, (30, 35, 45), "md")
    if ylabel:
        tw = int(dr.textlength(ylabel, font=fl)) if hasattr(dr, "textlength") else len(ylabel) * 7 * ss
        lab = Image.new("RGBA", (tw + 8 * ss, 18 * ss), (255, 255, 255, 0))
        _text(ImageDraw.Draw(lab), (4 * ss, 9 * ss), ylabel, fl, (30, 35, 45), "lm")
        lab = lab.rotate(90, expand=True)
        im.paste(lab, (4 * ss, int((box[1] + box[3]) / 2 - lab.height / 2)), lab)
    if title:
        _text(dr, (box[0], 10 * ss), title, ft, (30, 35, 45), "la")
    if note:
        _text(dr, (box[2], 10 * ss), note, fs, (95, 107, 122), "ra")
    for x, txt in (marks or []):
        if xlim[0] <= x <= xlim[1]:
            dr.line([(X(x), box[1]), (X(x), box[1] + 6 * ss)], fill=(190, 40, 40), width=ss)
            _text(dr, (X(x) + 2 * ss, box[1] + 8 * ss), txt, fs, (150, 30, 30), "la")
    labels = [(s[2], s[3] or PALETTE[k % len(PALETTE)]) for k, s in enumerate(series) if s[2]]
    if len(labels) > 1:
        lx, ly = box[2] - 10 * ss, box[1] + 10 * ss
        wmax = max(dr.textlength(t, font=fs) if hasattr(dr, "textlength") else len(t) * 6 * ss for t, _ in labels)
        bx0 = lx - wmax - 34 * ss
        dr.rectangle([bx0, ly - 4 * ss, lx + 6 * ss, ly + len(labels) * 16 * ss + 2 * ss], fill="white",
                     outline=(205, 211, 220), width=ss)
        for k, (t, col) in enumerate(labels):
            yy = ly + k * 16 * ss + 7 * ss
            dr.line([(bx0 + 6 * ss, yy), (bx0 + 24 * ss, yy)], fill=col, width=3 * ss)
            _text(dr, (bx0 + 30 * ss, yy), t, fs, (40, 46, 56), "lm")
    out = im.resize((int(w), int(h)), Image.LANCZOS)
    return out, Axes(box, xlim, ylim, ss)


_CMAP = [(0.0, (13, 8, 35)), (0.25, (75, 20, 110)), (0.5, (180, 55, 90)), (0.75, (245, 135, 50)),
         (1.0, (252, 253, 191))]


def colormap(v):
    """v in [0, 1] (NaN = grey) -> RGB array (magma-like)."""
    v = np.asarray(v, float)
    out = np.zeros(v.shape + (3,))
    xs = np.array([p for p, _ in _CMAP])
    for c in range(3):
        out[..., c] = np.interp(np.nan_to_num(v, nan=0.0), xs, [col[c] for _, col in _CMAP])
    out[~np.isfinite(v)] = (60, 64, 72)
    return out.astype(np.uint8)


def image_plot(w, h, img, title="", caption="", log=True, gray=False, scalebar=None, cbar_label="intensity"):
    """False-colour image fitted into w x h with a colour bar. scalebar: (pixels, text)."""
    ss = 2
    W, H = int(w * ss), int(h * ss)
    canvas = Image.new("RGB", (W, H), "white")
    dr = ImageDraw.Draw(canvas)
    ft, fs = font(13 * ss), font(10 * ss)
    a = np.array(img, float)
    if log:
        pos = a[np.isfinite(a) & (a > 0)]
        floor = np.percentile(pos, 1) if pos.size else 1e-6
        a = np.log10(np.clip(a, floor, None))
    fin = a[np.isfinite(a)]
    lo, hi = (float(np.percentile(fin, 0.5)), float(fin.max())) if fin.size else (0.0, 1.0)
    v = (a - lo) / (hi - lo or 1)
    v = np.clip(v, 0, 1)
    if gray:
        rgb = np.repeat((np.nan_to_num(v) * 255).astype(np.uint8)[..., None], 3, axis=2)
    else:
        rgb = colormap(np.where(np.isfinite(a), v, np.nan))
    pic = Image.fromarray(rgb)
    top, bottom, right = (34 if title else 12) * ss, (30 if caption else 12) * ss, 70 * ss
    avail_w, avail_h = W - right - 12 * ss, H - top - bottom
    sc = min(avail_w / pic.width, avail_h / pic.height)
    pw, ph = max(1, int(pic.width * sc)), max(1, int(pic.height * sc))
    pic = pic.resize((pw, ph), Image.LANCZOS if sc < 1 else Image.BICUBIC)
    x0 = 12 * ss + (avail_w - pw) // 2
    canvas.paste(pic, (x0, top))
    if scalebar:
        npx, txt = scalebar
        L = npx * sc
        yb = top + ph - 14 * ss
        dr.rectangle([x0 + 12 * ss, yb, x0 + 12 * ss + L, yb + 4 * ss], fill="white")
        _text(dr, (x0 + 12 * ss + L / 2, yb - 3 * ss), txt, fs, "white", "md")
    cb_x = W - right + 14 * ss
    grad = np.linspace(1, 0, ph)[:, None] * np.ones((1, 14 * ss))
    cb = Image.fromarray(np.repeat((grad * 255).astype(np.uint8)[..., None], 3, 2) if gray else colormap(grad))
    canvas.paste(cb, (cb_x, top))
    dr.rectangle([cb_x, top, cb_x + 14 * ss, top + ph], outline=(120, 128, 140), width=ss)
    _text(dr, (cb_x + 18 * ss, top), "high", fs, (60, 66, 76), "la")
    _text(dr, (cb_x + 18 * ss, top + ph), "low", fs, (60, 66, 76), "ld")
    _text(dr, (cb_x + 18 * ss, top + ph / 2), ("log " if log else "") + cbar_label, fs, (60, 66, 76), "lm")
    if title:
        _text(dr, (12 * ss, 10 * ss), title, ft, (30, 35, 45), "la")
    if caption:
        _text(dr, (12 * ss, H - 10 * ss), caption, fs, (70, 78, 90), "ld")
    out = canvas.resize((int(w), int(h)), Image.LANCZOS)
    return out, (x0 / ss, top / ss, pw / ss, ph / ss, img.shape)
