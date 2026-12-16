"""A clean, modern look for every window: rounded buttons, boxes and lists,
custom check boxes and radio buttons, flat tabs with an accent underline,
thin scroll bars, and a slider with a filled track and a round handle.

Everything is drawn here with Pillow at start-up (anti-aliased, sharp on
high-resolution screens), on top of Tk's "clam" theme, so it looks the same
on Windows, macOS and Linux. No extra package is needed.
"""
from __future__ import annotations

import sys
import tkinter as tk
import tkinter.font as tkfont
from tkinter import ttk

from PIL import Image, ImageDraw, ImageTk

ACCENT = "#2563eb"
ACCENT_DARK = "#1d4ed8"
ACCENT_LIGHT = "#dbe7ff"
BG = "#eef1f5"
SURFACE = "#ffffff"
BORDER = "#c4cdd9"
BORDER_HOVER = "#8fa2bb"
TEXT = "#1f2933"
MUTED = "#5f6b7a"
DISABLED = "#a3adba"
HOVER = "#f4f7fb"
PRESSED = "#e2e8f1"

_images = []           # keep references, or Tk drops the pictures
_applied = False
SCALE = 1.0


def _hex(c):
    c = c.lstrip("#")
    return tuple(int(c[i:i + 2], 16) for i in (0, 2, 4)) + (255,)


def _img(w, h, draw, ss=4):
    """Draws at ss x size and scales down, for smooth edges."""
    W, H = int(round(w * SCALE)), int(round(h * SCALE))
    big = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
    draw(ImageDraw.Draw(big), W * ss, H * ss, ss * SCALE)
    im = ImageTk.PhotoImage(big.resize((W, H), Image.LANCZOS))
    _images.append(im)
    return im


def rounded(w, h, r, fill, outline=None, width=1.0, bottom_bar=None):
    def d(dr, W, H, k):
        bw = width * k if outline else 0
        dr.rounded_rectangle([bw / 2, bw / 2, W - 1 - bw / 2, H - 1 - bw / 2], radius=r * k,
                             fill=_hex(fill) if fill else None,
                             outline=_hex(outline) if outline else None, width=int(round(bw)))
        if bottom_bar:
            dr.rectangle([0, H - 3 * k, W, H], fill=_hex(bottom_bar))
    return _img(w, h, d)


def _check(on, disabled=False, hover=False):
    def d(dr, W, H, k):
        W = H                                  # box is square; the rest of the image is a gap
        if on:
            col = DISABLED if disabled else (ACCENT_DARK if hover else ACCENT)
            dr.rounded_rectangle([k, k, W - k, H - k], radius=4 * k, fill=_hex(col))
            pts = [(W * 0.26, H * 0.52), (W * 0.43, H * 0.69), (W * 0.75, H * 0.34)]
            dr.line(pts, fill=(255, 255, 255, 255), width=int(2.2 * k), joint="curve")
        else:
            dr.rounded_rectangle([k, k, W - k, H - k], radius=4 * k, fill=_hex(SURFACE if not disabled else BG),
                                 outline=_hex(DISABLED if disabled else (ACCENT if hover else BORDER_HOVER)),
                                 width=int(1.4 * k))
    return _img(24, 18, d)


def _radio(on, disabled=False, hover=False):
    def d(dr, W, H, k):
        W = H
        col = DISABLED if disabled else (ACCENT if (on or hover) else BORDER_HOVER)
        dr.ellipse([k, k, W - k, H - k], fill=_hex(SURFACE), outline=_hex(col), width=int((5 if on else 1.4) * k))
    return _img(24, 18, d)


def _chevron(w, h, up=False, color=MUTED):
    def d(dr, W, H, k):
        cx, cy, s = W / 2, H / 2, 3.2 * k
        pts = [(cx - s, cy + s / 2), (cx, cy - s / 2), (cx + s, cy + s / 2)] if up else \
              [(cx - s, cy - s / 2), (cx, cy + s / 2), (cx + s, cy - s / 2)]
        dr.line(pts, fill=_hex(color), width=int(1.6 * k), joint="curve")
    return _img(w, h, d)


def _sign(w, h, plus, color=MUTED):
    def d(dr, W, H, k):
        cx, cy, s = W / 2, H / 2, 3.6 * k
        dr.line([(cx - s, cy), (cx + s, cy)], fill=_hex(color), width=int(1.6 * k))
        if plus:
            dr.line([(cx, cy - s), (cx, cy + s)], fill=_hex(color), width=int(1.6 * k))
    return _img(w, h, d)


def apply(root):
    """Installs the theme. Call once, right after tk.Tk()."""
    global _applied, SCALE
    if _applied:
        return
    try:
        SCALE = max(1.0, min(2.5, root.winfo_fpixels("1i") / 96.0))
    except tk.TclError:
        SCALE = 1.0
    if sys.platform == "darwin":
        SCALE = max(SCALE, 1.0)
    st = ttk.Style(root)
    try:
        st.theme_use("clam")
    except tk.TclError:
        return
    _applied = True
    # fonts
    base = tkfont.nametofont("TkDefaultFont")
    if sys.platform != "darwin":
        base.configure(size=10)
        for name in ("TkTextFont", "TkMenuFont", "TkHeadingFont"):
            try:
                tkfont.nametofont(name).configure(size=10)
            except tk.TclError:
                pass
    bold = base.copy()
    bold.configure(weight="bold")
    _images.append(bold)

    root.configure(bg=BG)
    st.configure(".", background=BG, foreground=TEXT, bordercolor=BORDER, lightcolor=BG, darkcolor=BG,
                 troughcolor=BG, focuscolor=ACCENT, selectbackground=ACCENT, selectforeground="white",
                 insertcolor=TEXT, fieldbackground=SURFACE, font=base)
    st.map(".", foreground=[("disabled", DISABLED)])
    st.configure("TFrame", background=BG)
    st.configure("TLabel", background=BG, foreground=TEXT)
    st.configure("TLabelframe", background=BG, bordercolor=BORDER, lightcolor=BG, darkcolor=BG, relief="solid",
                 borderwidth=1)
    st.configure("TLabelframe.Label", background=BG, foreground=ACCENT_DARK, font=bold)

    # buttons
    b_n = rounded(24, 24, 6, SURFACE, BORDER)
    b_h = rounded(24, 24, 6, HOVER, BORDER_HOVER)
    b_p = rounded(24, 24, 6, PRESSED, BORDER_HOVER)
    b_d = rounded(24, 24, 6, BG, BORDER)
    b_f = rounded(24, 24, 6, SURFACE, ACCENT, 1.6)
    st.element_create("NCB.Button.bg", "image", b_n, ("disabled", b_d), ("pressed", b_p), ("active", b_h),
                      ("focus", b_f), border=int(7 * SCALE), padding=0, sticky="nsew")
    st.layout("TButton", [("NCB.Button.bg", {"sticky": "nsew", "children": [
        ("Button.padding", {"sticky": "nsew", "children": [("Button.label", {"sticky": "nsew"})]})]})])
    st.configure("TButton", padding=(10, 6), anchor="center", foreground=TEXT)
    a_n = rounded(24, 24, 6, ACCENT)
    a_h = rounded(24, 24, 6, ACCENT_DARK)
    a_d = rounded(24, 24, 6, DISABLED)
    st.element_create("NCB.Accent.bg", "image", a_n, ("disabled", a_d), ("pressed", a_h), ("active", a_h),
                      border=int(7 * SCALE), padding=0, sticky="nsew")
    st.layout("Accent.TButton", [("NCB.Accent.bg", {"sticky": "nsew", "children": [
        ("Button.padding", {"sticky": "nsew", "children": [("Button.label", {"sticky": "nsew"})]})]})])
    st.configure("Accent.TButton", padding=(12, 6), foreground="white", anchor="center")
    st.map("Accent.TButton", foreground=[("disabled", "white")])

    # entry-like fields
    f_n = rounded(24, 24, 6, SURFACE, BORDER)
    f_h = rounded(24, 24, 6, SURFACE, BORDER_HOVER)
    f_f = rounded(24, 24, 6, SURFACE, ACCENT, 1.8)
    f_d = rounded(24, 24, 6, BG, BORDER)
    f_r = rounded(24, 24, 6, HOVER, BORDER)                # read-only combobox
    f_rh = rounded(24, 24, 6, HOVER, BORDER_HOVER)
    for name in ("Entry", "Spinbox"):
        st.element_create("NCB.%s.field" % name, "image", f_n, ("disabled", f_d), ("focus", f_f), ("hover", f_h),
                          border=int(7 * SCALE), padding=0, sticky="nsew")
    st.element_create("NCB.Combobox.field", "image", f_n, ("disabled", f_d), ("focus", "!readonly", f_f),
                      ("readonly", "pressed", f_rh), ("readonly", "hover", f_rh), ("readonly", f_r),
                      ("hover", f_h), border=int(7 * SCALE), padding=0, sticky="nsew")
    st.layout("TEntry", [("NCB.Entry.field", {"sticky": "nsew", "children": [
        ("Entry.padding", {"sticky": "nsew", "children": [("Entry.textarea", {"sticky": "nsew"})]})]})])
    st.configure("TEntry", padding=(8, 5))
    chev = _chevron(20, 20)
    chev_d = _chevron(20, 20, color=DISABLED)
    st.element_create("NCB.Combobox.downarrow", "image", chev, ("disabled", chev_d), sticky="")
    st.layout("TCombobox", [("NCB.Combobox.field", {"sticky": "nsew", "children": [
        ("NCB.Combobox.downarrow", {"side": "right", "sticky": "ns"}),
        ("Combobox.padding", {"sticky": "nsew", "children": [("Combobox.textarea", {"sticky": "nsew"})]})]})])
    st.configure("TCombobox", padding=(8, 5), arrowsize=int(12 * SCALE))
    st.map("TCombobox", fieldbackground=[("readonly", HOVER)], selectbackground=[("readonly", HOVER)],
           selectforeground=[("readonly", TEXT)], foreground=[("disabled", DISABLED)])
    up, dn = _sign(18, 18, True), _sign(18, 18, False)
    up_a, dn_a = _sign(18, 18, True, ACCENT), _sign(18, 18, False, ACCENT)
    st.element_create("NCB.Spinbox.uparrow", "image", up, ("pressed", up_a), ("active", up_a), sticky="")
    st.element_create("NCB.Spinbox.downarrow", "image", dn, ("pressed", dn_a), ("active", dn_a), sticky="")
    st.layout("TSpinbox", [("NCB.Spinbox.field", {"sticky": "nsew", "children": [
        ("NCB.Spinbox.uparrow", {"side": "right", "sticky": "ns"}),
        ("NCB.Spinbox.downarrow", {"side": "right", "sticky": "ns"}),
        ("Spinbox.padding", {"sticky": "nsew", "children": [("Spinbox.textarea", {"sticky": "nsew"})]})]})])
    st.configure("TSpinbox", padding=(8, 5), arrowsize=int(12 * SCALE))
    root.option_add("*TCombobox*Listbox.font", base)
    root.option_add("*TCombobox*Listbox.selectBackground", ACCENT)
    root.option_add("*TCombobox*Listbox.selectForeground", "white")
    root.option_add("*TCombobox*Listbox.background", SURFACE)
    root.option_add("*TCombobox*Listbox.borderWidth", 0)
    root.option_add("*TCombobox*Listbox.relief", "flat")

    # check boxes and radio buttons
    imgs = {(on, dis, hov): _check(on, dis, hov) for on in (0, 1) for dis in (0, 1) for hov in (0, 1)}
    st.element_create("NCB.Check.indicator", "image", imgs[(0, 0, 0)],
                      ("selected", "disabled", imgs[(1, 1, 0)]), ("disabled", imgs[(0, 1, 0)]),
                      ("selected", "active", imgs[(1, 0, 1)]), ("selected", imgs[(1, 0, 0)]),
                      ("active", imgs[(0, 0, 1)]), sticky="")
    st.layout("TCheckbutton", [("Checkbutton.padding", {"sticky": "nsew", "children": [
        ("NCB.Check.indicator", {"side": "left", "sticky": ""}),
        ("Checkbutton.label", {"side": "left", "sticky": "nsew"})]})])
    st.configure("TCheckbutton", padding=(0, 2), background=BG)
    st.map("TCheckbutton", background=[("active", BG)])
    rimgs = {(on, dis, hov): _radio(on, dis, hov) for on in (0, 1) for dis in (0, 1) for hov in (0, 1)}
    st.element_create("NCB.Radio.indicator", "image", rimgs[(0, 0, 0)],
                      ("selected", "disabled", rimgs[(1, 1, 0)]), ("disabled", rimgs[(0, 1, 0)]),
                      ("selected", rimgs[(1, 0, 0)]), ("active", rimgs[(0, 0, 1)]),
                      sticky="")
    st.layout("TRadiobutton", [("Radiobutton.padding", {"sticky": "nsew", "children": [
        ("NCB.Radio.indicator", {"side": "left", "sticky": ""}),
        ("Radiobutton.label", {"side": "left", "sticky": "nsew"})]})])
    st.configure("TRadiobutton", padding=(0, 2), background=BG)
    st.map("TRadiobutton", background=[("active", BG)])

    # notebook: flat tabs, the chosen one white with an accent underline
    t_sel = rounded(24, 24, 6, SURFACE, None, bottom_bar=ACCENT)
    t_hov = rounded(24, 24, 6, PRESSED)
    t_n = rounded(24, 24, 6, BG)
    st.element_create("NCB.Notebook.tab", "image", t_n, ("selected", t_sel), ("active", t_hov),
                      border=int(7 * SCALE), padding=0, sticky="nsew")
    st.layout("TNotebook.Tab", [("NCB.Notebook.tab", {"sticky": "nsew", "children": [
        ("Notebook.padding", {"side": "top", "sticky": "nsew", "children": [
            ("Notebook.label", {"side": "top", "sticky": ""})]})]})])
    st.configure("TNotebook", background=BG, bordercolor=BORDER, lightcolor=BG, darkcolor=BG, tabmargins=(0, 0, 0, 0))
    st.configure("TNotebook.Tab", padding=(9, 7), foreground=MUTED, font=base)
    st.map("TNotebook.Tab", foreground=[("selected", ACCENT_DARK)])

    # scroll bars, progress bars, tree views
    for o in ("Vertical", "Horizontal"):
        st.configure("%s.TScrollbar" % o, background="#c9d1dc", troughcolor=BG, bordercolor=BG, lightcolor="#c9d1dc",
                     darkcolor="#c9d1dc", arrowcolor=MUTED, gripcount=0, arrowsize=int(12 * SCALE))
        st.map("%s.TScrollbar" % o, background=[("active", BORDER_HOVER), ("pressed", MUTED)])
    st.configure("Horizontal.TProgressbar", background=ACCENT, troughcolor=PRESSED, bordercolor=PRESSED,
                 lightcolor=ACCENT, darkcolor=ACCENT, thickness=int(8 * SCALE))
    st.configure("Treeview", background=SURFACE, fieldbackground=SURFACE, bordercolor=BORDER,
                 rowheight=int(22 * SCALE))
    st.configure("Treeview.Heading", background=PRESSED, foreground=TEXT, relief="flat", font=bold)
    st.map("Treeview", background=[("selected", ACCENT)], foreground=[("selected", "white")])
    st.configure("TSeparator", background=BORDER)

    # classic Tk widgets: lists and text boxes
    for cls in ("Listbox", "Text"):
        root.option_add("*%s.background" % cls, SURFACE)
        root.option_add("*%s.foreground" % cls, TEXT)
        root.option_add("*%s.selectBackground" % cls, ACCENT)
        root.option_add("*%s.selectForeground" % cls, "white")
        root.option_add("*%s.highlightThickness" % cls, 1)
        root.option_add("*%s.highlightColor" % cls, ACCENT)
        root.option_add("*%s.highlightBackground" % cls, BORDER)
        root.option_add("*%s.relief" % cls, "flat")
        root.option_add("*%s.borderWidth" % cls, 0)
    root.option_add("*Listbox.font", base)
    root.option_add("*Menu.activeBackground", ACCENT)
    root.option_add("*Menu.activeForeground", "white")
    root.option_add("*Menu.relief", "flat")
    root.option_add("*Toplevel.background", BG)


class Slider(tk.Canvas):
    """Horizontal slider: filled accent track, round handle, value shown at the right.
    Drop-in for ttk.Scale(parent, variable=, from_=, to=, command=)."""

    def __init__(self, master, variable, from_=0.0, to=1.0, command=None, digits=2, width=170, **kw):
        h = int(26 * SCALE)
        try:
            bg = ttk.Style().lookup("TFrame", "background") or BG
        except tk.TclError:
            bg = BG
        super().__init__(master, height=h, width=int(width * SCALE), highlightthickness=0, bd=0, bg=bg,
                         cursor="hand2", takefocus=1)
        self.var, self.lo, self.hi, self.command, self.digits = variable, float(from_), float(to), command, digits
        self._hover = False
        self._drag = False
        self.bind("<Configure>", lambda e: self.redraw())
        self.bind("<Button-1>", self._press)
        self.bind("<B1-Motion>", self._move)
        self.bind("<ButtonRelease-1>", self._release)
        self.bind("<Enter>", lambda e: self._set_hover(True))
        self.bind("<Leave>", lambda e: self._set_hover(False))
        self.bind("<Left>", lambda e: self._step(-1))
        self.bind("<Right>", lambda e: self._step(1))
        self.bind("<MouseWheel>", lambda e: self._step(1 if e.delta > 0 else -1))
        self.bind("<Button-4>", lambda e: self._step(1))
        self.bind("<Button-5>", lambda e: self._step(-1))
        self._trace = variable.trace_add("write", lambda *a: self.redraw())
        self.bind("<Destroy>", self._untrace)

    def _untrace(self, _e=None):
        try:
            self.var.trace_remove("write", self._trace)
        except (tk.TclError, ValueError):
            pass

    def _geom(self):
        W, H = self.winfo_width(), self.winfo_height()
        txt = int(42 * SCALE)
        x0, x1 = int(9 * SCALE), max(int(9 * SCALE) + 10, W - txt)
        return W, H, x0, x1, txt

    def _value(self):
        try:
            return min(self.hi, max(self.lo, float(self.var.get())))
        except (tk.TclError, ValueError):
            return self.lo

    def redraw(self):
        self.delete("all")
        W, H, x0, x1, _txt = self._geom()
        if W < 20:
            return
        v = self._value()
        f = (v - self.lo) / (self.hi - self.lo) if self.hi > self.lo else 0
        x = x0 + f * (x1 - x0)
        cy = H / 2
        t = 2.5 * SCALE
        self.create_line(x0, cy, x1, cy, fill=PRESSED, width=2 * t, capstyle="round")
        self.create_line(x0, cy, x, cy, fill=ACCENT, width=2 * t, capstyle="round")
        r = (8.5 if (self._hover or self._drag) else 7.5) * SCALE
        self.create_oval(x - r, cy - r, x + r, cy + r, fill=SURFACE, outline=ACCENT, width=2 * SCALE)
        if self._drag:
            self.create_oval(x - r / 2.6, cy - r / 2.6, x + r / 2.6, cy + r / 2.6, fill=ACCENT, outline="")
        self.create_text(W - 2, cy, text=("%%.%df" % self.digits) % v, anchor="e", fill=MUTED,
                         font=tkfont.nametofont("TkDefaultFont"))

    def _set_hover(self, on):
        self._hover = on
        self.redraw()

    def _from_x(self, xpix):
        _W, _H, x0, x1, _t = self._geom()
        f = min(1.0, max(0.0, (xpix - x0) / max(1, x1 - x0)))
        v = self.lo + f * (self.hi - self.lo)
        self.var.set(round(v, 4))
        if self.command:
            self.command(v)

    def _press(self, e):
        self.focus_set()
        self._drag = True
        self._from_x(e.x)

    def _move(self, e):
        if self._drag:
            self._from_x(e.x)

    def _release(self, e):
        self._drag = False
        self.redraw()
        if self.command:
            self.command(self._value())

    def _step(self, sign):
        v = self._value() + sign * (self.hi - self.lo) / 50
        self.var.set(round(min(self.hi, max(self.lo, v)), 4))
        if self.command:
            self.command(self._value())
