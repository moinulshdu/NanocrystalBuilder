"""Main window of Nanocrystal Builder."""
from __future__ import annotations

import copy
import json
import math
import os
import sys
import traceback
from pathlib import Path

import tkinter as tk
from tkinter import colorchooser, filedialog, messagebox, ttk

import numpy as np
from PIL import Image, ImageTk

from . import APP_NAME, __version__, builder, cif, export, series
from . import render as rd
from . import theme, winshell
from .bonds import BondTable, COVALENT, is_anion
from .elements import ELEMENTS, clean_symbol, info

HERE = Path(__file__).resolve().parent
STRUCT_DIR = HERE / "structures"
DEFAULT_CIF = "CdSe_zinc_blende.cif"

SHAPES = [("tetra", "Tetrahedron (exact, zinc blende)"), ("pcube", "Perovskite nanocube (ABX3)"),
          ("sphere", "Sphere"), ("cube", "Cube, {100} faces"),
          ("octa", "Octahedron, {111} faces"), ("cubo", "Cuboctahedron, {100} + {111}"),
          ("prism", "Hexagonal prism / rod"), ("platelet", "Nanoplatelet (monolayers thick)"),
          ("dotrod", "Dot-in-rod (core inside a rod)"), ("wulff", "Wulff shape (surface energies)"),
          ("facets", "Custom facets (h k l distance)"), ("icosa", "Icosahedron (metals)"),
          ("deca", "Decahedron (metals)"), ("supercell", "Unit cells (bulk structure)")]
NO_CUT_OPTS = ("tetra", "supercell", "pcube", "icosa", "deca", "dotrod")
STYLES = [("ball", "Ball and stick"), ("space", "Space filling"), ("stick", "Sticks"),
          ("wire", "Wireframe"), ("poly", "Polyhedra")]
LABELS = ["None", "Element", "Atom number", "Number of bonds"]
PLANES = ["(100)", "(010)", "(001)", "(110)", "(111)"]
VIEW_CHOICES = ["[111]", "[110]", "[100]", "(100)", "(010)", "(001)", "(110)", "(101)", "(011)", "(111)"]
GIF_DEFAULTS = {"seconds": 4.0, "frames": 36, "size": 640, "axis": "vertical", "reverse": False}
SLICE_PLANES = PLANES + ["custom (h k l)"]


HINT = "Drag: rotate   Right-drag: move   Wheel: zoom   Click: measure   Shift+click / Ctrl+drag: select"


class ScrollFrame(ttk.Frame):
    """A frame whose contents scroll vertically (mouse wheel works while the pointer is over it)."""

    def __init__(self, parent, padding=8):
        super().__init__(parent)
        try:
            bg = ttk.Style().lookup("TFrame", "background") or None
        except tk.TclError:
            bg = None
        self.canvas = tk.Canvas(self, highlightthickness=0, borderwidth=0, **({"bg": bg} if bg else {}))
        sb = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)
        self.inner = ttk.Frame(self.canvas, padding=padding)
        self._win = self.canvas.create_window(0, 0, window=self.inner, anchor="nw")
        self.inner.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self._win, width=e.width))
        self.bind("<Enter>", lambda e: self._wheel(True))
        self.bind("<Leave>", lambda e: self._wheel(False))

    def _wheel(self, on):
        if on:
            self.bind_all("<MouseWheel>", lambda e: self.canvas.yview_scroll(-1 if e.delta > 0 else 1, "units"))
            self.bind_all("<Button-4>", lambda e: self.canvas.yview_scroll(-1, "units"))
            self.bind_all("<Button-5>", lambda e: self.canvas.yview_scroll(1, "units"))
        else:
            for ev in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                self.unbind_all(ev)
CN_COLORS = {3: (250, 210, 60), 2: (225, 60, 50), 1: (200, 40, 200), 0: (90, 90, 90)}

DEFAULTS = {"style": "ball", "atom_scale": 0.33, "bond_radius": 0.09, "bond_color": "split",
            "persp": 0.0, "fog": 0.25, "gloss": 0.5, "outline": False, "show_axes": True,
            "show_cell": True, "show_scale": False, "labels": "None", "highlight": False,
            "bg": [255, 255, 255], "poly_alpha": 0.75, "poly_min": 4}
WHERE = [("all", "anywhere"), ("surface", "surface only"), ("interior", "interior only"),
         ("core", "core only"), ("shell", "shell only")]


def settings_path():
    if sys.platform.startswith("win"):
        base = Path(os.environ.get("APPDATA", Path.home()))
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support"
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    return base / "NanocrystalBuilder" / "settings.json"


def hexcol(c):
    return "#%02x%02x%02x" % tuple(int(v) for v in c)


class App:
    def __init__(self, root):
        self.root = root
        root.title("%s %s" % (APP_NAME, __version__))
        root.geometry("1280x820")
        root.minsize(980, 640)
        self.mod = "Command" if sys.platform == "darwin" else "Control"
        self.acc = "Cmd" if sys.platform == "darwin" else "Ctrl"
        self.settings = self._load_settings()
        self.opts = dict(DEFAULTS)
        self.opts.update({k: v for k, v in self.settings.get("opts", {}).items() if k in DEFAULTS})
        self.el_style = {}                      # element -> [colour, radius]
        self.table = BondTable(self.settings.get("bond_table"))
        self.poly_els = set()
        self._poly_cache = None
        self._struct_cache = {}
        for el, (col, rad) in self.settings.get("elements", {}).items():
            self.el_style[el] = [tuple(col), float(rad)]
        self.struct = None
        self.struct_files = []                  # [(display name, path)]
        self.cluster = None
        self.scene = None
        self.M = np.eye(3)                      # model orientation (corner up)
        self.R = rd.view_matrix(35, 15)
        self.zoom, self.pan = 20.0, [0.0, 0.0]
        self.selection = []
        self._photo = None
        self._render_job = None
        self._build_job = None
        self._drag = None
        self._busy = False
        self._last_sig = None
        self._base = None                       # model as built, before deletions
        self._base_table = None
        self._base_from_struct = True
        self._shown_key = None
        self.edits = []                         # deletions, re-applied after every rebuild
        self.scene_idx = np.zeros(0, int)       # cluster index of each atom in the scene
        self._box = None
        self._fit_next = False
        self.el_vars = {}
        self.angle_entries = []
        self._set_icon()
        self._build_menu()
        self._build_ui()
        self._bind_keys()
        self._load_bundled()
        root.protocol("WM_DELETE_WINDOW", self.on_close)

    # ------------------------------------------------------------ settings
    def _load_settings(self):
        try:
            return json.loads(settings_path().read_text(encoding="utf-8"))
        except Exception:
            return {}

    def _save_settings(self):
        try:
            p = settings_path()
            p.parent.mkdir(parents=True, exist_ok=True)
            self.settings["opts"] = self.opts
            self.settings["elements"] = {e: [list(c), r] for e, (c, r) in self.el_style.items()}
            self.settings["bond_table"] = self.table.to_json()
            p.write_text(json.dumps(self.settings, indent=1), encoding="utf-8")
        except Exception:
            pass

    def _dir(self, key):
        d = self.settings.get(key)
        return d if d and os.path.isdir(d) else str(Path.home())

    def _set_icon(self):
        try:
            if sys.platform.startswith("win"):
                winshell.set_process_id()
                self.root.iconbitmap(default=str(HERE / "icon.ico"))
                # a pinned taskbar button gets the app's own name, icon and start command, not Python's
                self.root.after(300, self._set_taskbar_identity)
            self._icon = tk.PhotoImage(file=str(HERE / "icon.png"))
            self.root.iconphoto(True, self._icon)
        except Exception:
            pass

    def _taskbar_hwnd(self):
        try:
            return int(self.root.wm_frame(), 16)
        except Exception:
            return 0

    def _set_taskbar_identity(self):
        winshell.set_window_identity(self._taskbar_hwnd(), str(HERE.parent), str(HERE / "icon.ico"))

    # ------------------------------------------------------------ menus
    def _build_menu(self):
        acc = self.acc
        mb = tk.Menu(self.root)
        fm = tk.Menu(mb, tearoff=0)
        fm.add_command(label="Add CIF…", accelerator=acc + "+O", command=self.open_cif)
        fm.add_command(label="Remove Structure from List", command=self.remove_struct)
        fm.add_command(label="Restore Built-in Structures", command=self.restore_bundled)
        fm.add_command(label="Open XYZ (view only)…", command=self.open_xyz)
        fm.add_separator()
        fm.add_command(label="Save XYZ…", accelerator=acc + "+S", command=self.save_xyz)
        fm.add_command(label="Export Model As (PDB, CIF, POSCAR, LAMMPS, GROMACS, Gaussian, ORCA, CP2K…)…",
                       command=self.export_model)
        fm.add_command(label="Save Series of XYZ Files…", accelerator=acc + "+B", command=self.show_series)
        fm.add_separator()
        fm.add_command(label="Save Image…", accelerator=acc + "+E", command=lambda: self.save_image(False))
        fm.add_command(label="Save Transparent PNG…", accelerator=acc + "+Shift+E",
                       command=lambda: self.save_image(True))
        fm.add_command(label="Save Vector Image (SVG)…", accelerator=acc + "+Shift+V", command=self.save_svg)
        fm.add_command(label="Save Rotating Animation (GIF)…", command=self.save_gif)
        fm.add_separator()
        fm.add_command(label="Open Session…", command=self.open_session)
        fm.add_command(label="Save Session…", command=self.save_session)
        fm.add_separator()
        fm.add_command(label="Quit", accelerator=acc + "+Q", command=self.on_close)
        mb.add_cascade(label="File", menu=fm)

        em = tk.Menu(mb, tearoff=0)
        em.add_command(label="Delete Selected Atoms", accelerator="Delete", command=self.delete_selected)
        em.add_command(label="Cut Along a Plane…", command=self.show_cut_tools)
        em.add_command(label="Undo Last Deletion", accelerator=acc + "+Z", command=self.undo_edit)
        em.add_command(label="Restore All Deleted Atoms", command=self.restore_all)
        em.add_separator()
        em.add_command(label="Select All Visible Atoms", accelerator=acc + "+A", command=self.select_all)
        em.add_command(label="Select Surface Atoms (fewer bonds than inside)", command=self.select_surface)
        em.add_command(label="Clear Selection", accelerator="Esc", command=self.clear_selection)
        mb.add_cascade(label="Edit", menu=em)

        vm = tk.Menu(mb, tearoff=0)
        self.v_style = tk.StringVar(value=self.opts["style"])
        for i, (key, name) in enumerate(STYLES):
            vm.add_radiobutton(label=name, value=key, variable=self.v_style, accelerator=str(i + 1),
                               command=self.on_display)
        vm.add_separator()
        for name in ("a", "b", "c", "a*", "b*", "c*"):
            vm.add_command(label="View along %s" % name, command=lambda n=name: self.view_along(n))
        vm.add_command(label="View along [111]", command=lambda: self.view_along("111"))
        vm.add_separator()
        for pl in PLANES:
            vm.add_command(label="Face the %s plane" % pl, command=lambda q=pl: self.view_plane(q))
        vm.add_command(label="Face Any Plane (h k l)…", command=self.ask_view_plane)
        vm.add_separator()
        vm.add_command(label="Fit to Window", accelerator="F", command=self.fit)
        vm.add_command(label="Default View", accelerator=acc + "+R", command=self.reset_view)
        mb.add_cascade(label="View", menu=vm)

        tm = tk.Menu(mb, tearoff=0)
        tm.add_command(label="Bond Table…", accelerator=acc + "+T", command=self.open_bond_table)
        tm.add_command(label="Edit Structure…", command=self.edit_structure)
        tm.add_command(label="New Structure from Prototype…", command=self.new_from_prototype)
        tm.add_separator()
        tm.add_command(label="Analyse Model (size, surface, bonds)…", command=self.show_analysis)
        tm.add_command(label="Scattering and PDF (S(Q), F(Q), G(r), XRD, 2D image)…", accelerator=acc + "+D",
                       command=self.show_scattering)
        tm.add_command(label="Clear Measurement", accelerator="Esc", command=self.clear_selection)
        tm.add_command(label="Copy View Angles", command=self.copy_angles)
        tm.add_command(label="Copy Model Summary", command=self.copy_summary)
        tm.add_separator()
        tm.add_command(label="Reset Display Settings", command=self.reset_display)
        tm.add_command(label="Create Desktop Shortcut", command=self.make_shortcut)
        mb.add_cascade(label="Tools", menu=tm)

        hm = tk.Menu(mb, tearoff=0)
        from .manual import PAGES
        for i, (title, _) in enumerate(PAGES):
            hm.add_command(label=title, accelerator="F1" if i == 0 else "", command=lambda i=i: self.open_help(i))
        hm.add_separator()
        hm.add_command(label="Python Packages…", command=self.open_packages)
        hm.add_separator()
        hm.add_command(label="About %s" % APP_NAME, command=self.show_about)
        mb.add_cascade(label="Help", menu=hm)
        self.root.config(menu=mb)

    # ------------------------------------------------------------ layout
    def _build_ui(self):
        main = ttk.Frame(self.root)
        main.pack(fill="both", expand=True)
        left = ttk.Frame(main, width=400)
        left.pack(side="left", fill="y")
        left.pack_propagate(False)
        self.nb = ttk.Notebook(left)
        self.nb.pack(fill="both", expand=True, padx=6, pady=(6, 2))
        self.tab_struct = ttk.Frame(self.nb, padding=8)
        self.tab_shape = ttk.Frame(self.nb, padding=8)
        self.tab_disp = ttk.Frame(self.nb, padding=8)
        self._series_scroll = ScrollFrame(self.nb)
        self.tab_series = self._series_scroll.inner
        self._mod_scroll = ScrollFrame(self.nb)
        self.tab_mod = self._mod_scroll.inner
        for tab, name in ((self.tab_struct, "Structure"), (self.tab_shape, "Shape"), (self.tab_disp, "Display"),
                          (self._series_scroll, "Series"), (self._mod_scroll, "Advanced")):
            self.nb.add(tab, text=name)
        self._tab_structure()
        self._tab_shape()
        self._tab_modify()
        self._tab_display()
        self._tab_series()

        right = ttk.Frame(main)
        right.pack(side="left", fill="both", expand=True)
        bar = ttk.Frame(right, padding=(4, 6, 4, 2))
        bar.pack(fill="x")
        ttk.Button(bar, text="Fit", width=4, command=self.fit).pack(side="left")
        ttk.Button(bar, text="Default view", command=self.reset_view).pack(side="left", padx=(2, 10))
        ttk.Label(bar, text="View along").pack(side="left")
        for name in ("a", "b", "c"):
            ttk.Button(bar, text=name, width=3, command=lambda n=name: self.view_along(n)).pack(side="left", padx=1)
        self.v_vhkl = tk.StringVar(value="[111]")
        self.cb_view = ttk.Combobox(bar, textvariable=self.v_vhkl, width=8, values=self._view_choices())
        self.cb_view.pack(side="left", padx=(3, 1))
        self.cb_view.bind("<<ComboboxSelected>>", lambda e: self.view_choice())
        self.cb_view.bind("<Return>", lambda e: self.view_choice())
        ttk.Button(bar, text="Go", width=3, command=self.view_choice).pack(side="left")
        ttk.Label(bar, text="   AZIM").pack(side="left")
        self.v_az, self.v_el, self.v_ro = tk.StringVar(), tk.StringVar(), tk.StringVar()
        for var, lab in ((self.v_az, "ELEV"), (self.v_el, "ROLL"), (self.v_ro, None)):
            e = ttk.Entry(bar, textvariable=var, width=6)
            e.pack(side="left", padx=2)
            e.bind("<Return>", lambda ev: self.apply_angles())
            self.angle_entries.append(e)
            if lab:
                ttk.Label(bar, text=lab).pack(side="left")
        ttk.Button(bar, text="Apply", command=self.apply_angles).pack(side="left", padx=2)

        self.canvas = tk.Canvas(right, bg=hexcol(self.opts["bg"]), highlightthickness=0, takefocus=1)
        self.canvas.pack(fill="both", expand=True, padx=4, pady=2)
        self.status = tk.StringVar(value="Ready")
        self.measure = tk.StringVar(value=HINT)
        sb = ttk.Frame(right, padding=(6, 2))
        sb.pack(fill="x")
        ttk.Label(sb, textvariable=self.status).pack(side="left")
        ttk.Label(sb, textvariable=self.measure).pack(side="right")

        c = self.canvas
        c.bind("<Configure>", lambda e: self.request_render())
        c.bind("<ButtonPress-1>", self.on_press)
        c.bind("<B1-Motion>", self.on_drag)
        c.bind("<ButtonRelease-1>", self.on_release)
        for b in ("2", "3"):
            c.bind("<ButtonPress-%s>" % b, self.on_press)
            c.bind("<B%s-Motion>" % b, self.on_pan)
            c.bind("<ButtonRelease-%s>" % b, self.on_release)
        c.bind("<Shift-B1-Motion>", self.on_roll)
        box_mods = ["Control"] + (["Command"] if sys.platform == "darwin" else [])
        for m in box_mods:
            c.bind("<%s-ButtonPress-1>" % m, self.on_box_start)
            c.bind("<%s-B1-Motion>" % m, self.on_box_move)
            c.bind("<%s-ButtonRelease-1>" % m, self.on_box_end)
        c.bind("<MouseWheel>", self.on_wheel)
        c.bind("<Button-4>", lambda e: self.zoom_by(1.1))
        c.bind("<Button-5>", lambda e: self.zoom_by(1 / 1.1))

    def _row(self, parent, r, label, widget_maker, unit="", stretch=False):
        """Label in column 0; the input box with its unit right next to it in column 1."""
        ttk.Label(parent, text=label).grid(row=r, column=0, sticky="w", pady=2)
        holder = ttk.Frame(parent)
        holder.grid(row=r, column=1, sticky="we" if stretch else "w", padx=(6, 2), pady=2)
        w = widget_maker(holder)
        if stretch:
            w.pack(side="left", fill="x", expand=True)
        else:
            w.pack(side="left")
        if unit:
            ttk.Label(holder, text=unit).pack(side="left", padx=(4, 0))
        return w

    def _spin(self, parent, r, label, var, lo, hi, inc=1, unit="", cmd=None):
        cmd = cmd or self.schedule_build
        w = self._row(parent, r, label, lambda p: ttk.Spinbox(p, textvariable=var, from_=lo, to=hi, increment=inc,
                                                              width=6, command=cmd), unit)
        w.bind("<Return>", lambda e: cmd())
        w.bind("<FocusOut>", lambda e: cmd())
        return w

    # ---- tab 1
    def _tab_structure(self):
        t = self.tab_struct
        ttk.Label(t, text="Crystal structure", font=("", 10, "bold")).pack(anchor="w")
        self.struct_list = tk.Listbox(t, height=10, exportselection=False, activestyle="none")
        self.struct_list.pack(fill="x", pady=4)
        self.struct_list.bind("<<ListboxSelect>>", self.on_pick_struct)
        row = ttk.Frame(t)
        row.pack(fill="x")
        ttk.Button(row, text="Add CIF…", command=self.open_cif).pack(side="left")
        ttk.Button(row, text="Remove", command=self.remove_struct).pack(side="left", padx=4)
        self.btn_restore = ttk.Button(row, text="Restore Built-in", command=self.restore_bundled)
        self.btn_restore.pack(side="left")
        row = ttk.Frame(t)
        row.pack(fill="x", pady=(4, 0))
        ttk.Button(row, text="Show Unit Cell", command=self.show_unit_cell).pack(side="left")
        ttk.Button(row, text="Edit Structure…", command=self.edit_structure).pack(side="left", padx=4)
        ttk.Button(row, text="New…", command=self.new_from_prototype).pack(side="left")
        ttk.Label(t, text="Remove only takes a file off this list; the file itself is not deleted.",
                  foreground="#555", wraplength=360).pack(anchor="w", pady=(4, 0))
        ttk.Label(t, text="What the file says", font=("", 10, "bold")).pack(anchor="w", pady=(10, 2))
        self.struct_info = tk.Text(t, height=18, width=44, wrap="word", font=("TkFixedFont", 9), relief="flat",
                                   bg=self.root.cget("bg"), highlightthickness=0)
        self.struct_info.pack(fill="both", expand=True)
        self.struct_info.config(state="disabled")

    # ---- tab 2
    def _tab_shape(self):
        t = self.tab_shape
        t.columnconfigure(0, weight=1)
        ttk.Label(t, text="Shape", font=("", 10, "bold")).grid(row=0, column=0, sticky="w")
        self.v_shape = tk.StringVar(value=SHAPES[0][1])
        cb = ttk.Combobox(t, textvariable=self.v_shape, values=[n for _, n in SHAPES], state="readonly")
        cb.grid(row=1, column=0, sticky="we", pady=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self.on_shape())
        holder = ttk.Frame(t)
        holder.grid(row=2, column=0, sticky="we")
        holder.columnconfigure(0, weight=1)
        self.frames = {}
        V = self.v = {}

        # tetrahedron
        f = self.frames["tetra"] = ttk.Frame(holder)
        V["N"], V["t"], V["e"] = tk.IntVar(value=9), tk.IntVar(value=0), tk.IntVar(value=0)
        V["sep"] = tk.BooleanVar(value=False)
        V["tc"] = [tk.IntVar(value=0) for _ in range(4)]
        V["term"], V["minnb"] = tk.StringVar(), tk.StringVar(value="4 bonds (as in the script)")
        self._spin(f, 0, "Atoms per edge  N", V["N"], 2, 40, cmd=self.on_n)
        self.sp_t = self._spin(f, 1, "Corner truncation  t", V["t"], 0, 20, unit="layers")
        ttk.Checkbutton(f, text="Truncate each corner separately", variable=V["sep"],
                        command=self.on_sep).grid(row=2, column=0, columnspan=3, sticky="w")
        self.corner_row = ttk.Frame(f)
        self.corner_row.grid(row=3, column=0, columnspan=3, sticky="w")
        self.sp_tc = []
        for k in range(4):
            ttk.Label(self.corner_row, text="t%d " % (k + 1)).pack(side="left")
            s = ttk.Spinbox(self.corner_row, textvariable=V["tc"][k], from_=0, to=20, width=2,
                            command=self.schedule_build)
            s.pack(side="left", padx=(1, 6))
            s.bind("<Return>", lambda e: self.schedule_build())
            s.bind("<FocusOut>", lambda e: self.schedule_build())
            self.sp_tc.append(s)
        self.sp_e = self._spin(f, 4, "Edge truncation  e", V["e"], 0, 20, unit="layers")
        self.cb_term = self._row(f, 5, "Surface atoms", lambda p: ttk.Combobox(p, textvariable=V["term"], width=8,
                                                                                state="readonly"))
        self.cb_term.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        w = self._row(f, 6, "Inner atoms need", lambda p: ttk.Combobox(
            p, textvariable=V["minnb"], width=19, state="readonly",
            values=["4 bonds (as in the script)", "3 bonds", "2 bonds", "1 bond"]))
        w.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        self.tetra_note = ttk.Label(f, text="", wraplength=330, foreground="#555")
        self.tetra_note.grid(row=7, column=0, columnspan=3, sticky="w", pady=(4, 0))

        def simple(key, rows):
            fr = self.frames[key] = ttk.Frame(holder)
            for r, (name, label, val, lo, hi, inc, unit) in enumerate(rows):
                V[name] = tk.DoubleVar(value=val)
                self._spin(fr, r, label, V[name], lo, hi, inc, unit)
            return fr

        simple("sphere", [("diameter", "Diameter", 2.8, 0.4, 12, 0.1, "nm")])
        simple("cube", [("cube_edge", "Edge length", 2.5, 0.4, 10, 0.1, "nm")])
        simple("octa", [("octa_edge", "Edge length", 3.5, 0.4, 14, 0.1, "nm")])
        fr = simple("cubo", [("width", "Width between {100} faces", 3.0, 0.4, 10, 0.1, "nm"),
                             ("ratio", "{111} / {100} distance", 1.0, 0.58, 1.73, 0.01, "")])
        ttk.Label(fr, text="0.58 = octahedron, 1.15 = regular cuboctahedron, 1.73 = cube",
                  foreground="#555", wraplength=330).grid(row=3, column=0, columnspan=3, sticky="w")
        fr = simple("prism", [("pdiam", "Width (flat to flat)", 2.0, 0.4, 10, 0.1, "nm"),
                              ("plen", "Length", 4.0, 0.4, 30, 0.1, "nm")])
        ttk.Label(fr, text="The rod axis is c for hexagonal structures (wurtzite) and [111] for cubic ones.",
                  foreground="#555", wraplength=330).grid(row=3, column=0, columnspan=3, sticky="w")

        # nanoplatelet
        f = self.frames["platelet"] = ttk.Frame(holder)
        V["ml"], V["lx"], V["ly"] = tk.DoubleVar(value=4.5), tk.DoubleVar(value=6.0), tk.DoubleVar(value=6.0)
        self._spin(f, 0, "Thickness", V["ml"], 0.5, 20, 0.5, "monolayers")
        self._spin(f, 1, "Length", V["lx"], 0.5, 40, 0.5, "nm")
        self._spin(f, 2, "Width", V["ly"], 0.5, 40, 0.5, "nm")
        V["outer"] = tk.StringVar()
        self.cb_outer = self._row(f, 3, "Outer layers", lambda p: ttk.Combobox(p, textvariable=V["outer"], width=8,
                                                                                state="readonly"))
        self.cb_outer.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        self.plate_note = ttk.Label(f, text="", foreground="#555", wraplength=330)
        self.plate_note.grid(row=4, column=0, columnspan=3, sticky="w", pady=(4, 0))

        # dot-in-rod
        f = self.frames["dotrod"] = ttk.Frame(holder)
        V["rdiam"], V["rlen"] = tk.DoubleVar(value=4.0), tk.DoubleVar(value=12.0)
        V["rcore"], V["rpos"] = tk.DoubleVar(value=3.0), tk.DoubleVar(value=33.0)
        self._spin(f, 0, "Rod width (flat to flat)", V["rdiam"], 0.8, 15, 0.1, "nm")
        self._spin(f, 1, "Rod length", V["rlen"], 1, 40, 0.5, "nm")
        self._spin(f, 2, "Core diameter", V["rcore"], 0.4, 15, 0.1, "nm")
        self._spin(f, 3, "Core position along the rod", V["rpos"], 0, 100, 1, "%")
        V["rod_mat"] = tk.StringVar()
        self.cb_rod = self._row(f, 4, "Rod material", lambda p: ttk.Combobox(p, textvariable=V["rod_mat"], width=24,
                                                                              state="readonly"))
        self.cb_rod.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        ttk.Label(f, text="The core material is the structure picked on the Structure tab. The whole particle sits "
                          "on the rod's lattice (a strained core). 0 % puts the core at one end, 50 % in the middle.",
                  foreground="#555", wraplength=330).grid(row=5, column=0, columnspan=3, sticky="w", pady=(4, 0))

        # Wulff shape
        f = self.frames["wulff"] = ttk.Frame(holder)
        ttk.Label(f, text="One family per line:  h k l  surface energy").pack(anchor="w")
        self.wulff_text = tk.Text(f, height=4, width=30, font=("TkFixedFont", 10))
        self.wulff_text.pack(fill="x", pady=2)
        self.wulff_text.insert("1.0", "1 1 1   1.00\n1 0 0   1.15\n1 1 0   1.25\n")
        rowf = ttk.Frame(f)
        rowf.pack(fill="x", pady=2)
        V["wsize"] = tk.DoubleVar(value=3.0)
        ttk.Label(rowf, text="Size").pack(side="left")
        sp = ttk.Spinbox(rowf, textvariable=V["wsize"], from_=0.4, to=15, increment=0.1, width=6,
                         command=self.schedule_build)
        sp.pack(side="left", padx=4)
        sp.bind("<Return>", lambda e: self.schedule_build())
        ttk.Label(rowf, text="nm").pack(side="left")
        ttk.Button(rowf, text="Build", command=self.build_now, style="Accent.TButton").pack(side="right")
        ttk.Label(f, text="Each face sits at a distance proportional to its energy (only ratios matter; any unit). "
                          "Size = distance between opposite faces of the lowest-energy family. Symmetry-equivalent "
                          "faces are added.", foreground="#555", wraplength=330).pack(anchor="w")

        # icosahedron and decahedron
        f = self.frames["icosa"] = ttk.Frame(holder)
        V["shells"] = tk.IntVar(value=3)
        self._spin(f, 0, "Shells around the centre atom", V["shells"], 1, 15)
        ttk.Label(f, text="Mackay icosahedron: 13, 55, 147, 309, 561 ... atoms. Twenty twinned fcc tetrahedra; "
                          "bonds within a shell are the nearest-neighbour distance of the CIF, bonds between "
                          "shells are 5 % shorter, as in real icosahedra.", foreground="#555", wraplength=330).grid(
            row=1, column=0, columnspan=3, sticky="w", pady=(4, 0))
        f = self.frames["deca"] = ttk.Frame(holder)
        V["dn"] = tk.IntVar(value=5)
        self._spin(f, 0, "Atoms per edge", V["dn"], 2, 30)
        ttk.Label(f, text="Pentagonal bipyramid made of five twinned fcc tetrahedra around a five-fold axis "
                          "(the small gap of 7.4° is shared out, so bonds are within about 1 % of the CIF's).",
                  foreground="#555", wraplength=330).grid(row=1, column=0, columnspan=3, sticky="w", pady=(4, 0))

        f = self.frames["facets"] = ttk.Frame(holder)
        ttk.Label(f, text="One facet per line:  h k l  distance from centre (Å)").pack(anchor="w")
        self.facet_text = tk.Text(f, height=6, width=30, font=("TkFixedFont", 10))
        self.facet_text.pack(fill="x", pady=2)
        self.facet_text.insert("1.0", "1 1 1   12\n-1 -1 -1   9\n1 0 0   13\n")
        V["sym"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Add symmetry-equivalent facets", variable=V["sym"],
                        command=self.schedule_build).pack(anchor="w")
        rowf = ttk.Frame(f)
        rowf.pack(fill="x", pady=2)
        ttk.Label(rowf, text="Name for the file").pack(side="left")
        V["fname"] = tk.StringVar(value="custom")
        ttk.Entry(rowf, textvariable=V["fname"], width=14).pack(side="left", padx=4)
        ttk.Button(rowf, text="Build", command=self.build_now, style="Accent.TButton").pack(side="right")

        f = self.frames["pcube"] = ttk.Frame(holder)
        V["pn"] = tk.IntVar(value=4)
        self._spin(f, 0, "Octahedra per edge  n", V["pn"], 1, 30)
        V["pterm"] = tk.StringVar()
        self.cb_pterm = self._row(f, 1, "Surface layer", lambda p: ttk.Combobox(p, textvariable=V["pterm"], width=22,
                                                                                 state="readonly"))
        self.cb_pterm.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        self.pcube_note = ttk.Label(f, text="", wraplength=340, foreground="#555")
        self.pcube_note.grid(row=2, column=0, columnspan=3, sticky="w", pady=(4, 0))

        f = self.frames["supercell"] = ttk.Frame(holder)
        for r, ax in enumerate("abc"):
            V["n" + ax] = tk.IntVar(value=2)
            self._spin(f, r, "Cells along %s" % ax, V["n" + ax], 1, 12)
        V["boundary"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Show atoms on the far cell faces", variable=V["boundary"],
                        command=self.schedule_build).grid(row=3, column=0, columnspan=3, sticky="w")
        V["neighbours"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Show bonded atoms just outside the cell", variable=V["neighbours"],
                        command=self.schedule_build).grid(row=4, column=0, columnspan=3, sticky="w")
        ttk.Label(f, text="Atoms shown outside the cell complete the bonds and polyhedra, as in VESTA. "
                          "They are not counted and not saved.", foreground="#555", wraplength=340).grid(
            row=5, column=0, columnspan=3, sticky="w")

        # options for shapes cut from the bulk
        self.cut_opts = ttk.LabelFrame(t, text="Cut from the bulk crystal", padding=6)
        self.cut_opts.grid(row=3, column=0, sticky="we", pady=(8, 0))
        V["centre"] = tk.StringVar()
        self.cb_centre = self._row(self.cut_opts, 0, "Centre on", lambda p: ttk.Combobox(
            p, textvariable=V["centre"], width=18, state="readonly"))
        self.cb_centre.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        V["cfrac"] = tk.StringVar(value="0.5 0.5 0.5")
        e = self._row(self.cut_opts, 1, "Custom point (x y z)", lambda p: ttk.Entry(p, textvariable=V["cfrac"], width=18))
        e.bind("<Return>", lambda ev: self.schedule_build())
        V["prune"] = tk.IntVar(value=2)
        self._spin(self.cut_opts, 2, "Remove atoms with fewer than", V["prune"], 0, 4, unit="bonds")

        bonds = ttk.LabelFrame(t, text="Bonds", padding=6)
        bonds.grid(row=4, column=0, sticky="we", pady=(8, 0))
        bonds.columnconfigure(0, weight=1)
        self.bond_label = ttk.Label(bonds, text="", wraplength=250)
        self.bond_label.grid(row=0, column=0, sticky="w")
        ttk.Button(bonds, text="Bond Table…", command=self.open_bond_table).grid(row=0, column=1, sticky="e")

        ttk.Label(t, text="This model", font=("", 10, "bold")).grid(row=5, column=0, sticky="w", pady=(10, 2))
        self.model_info = tk.Text(t, height=11, width=44, wrap="word", font=("TkFixedFont", 9), relief="flat",
                                  bg=self.root.cget("bg"), highlightthickness=0)
        self.model_info.grid(row=6, column=0, sticky="nswe")
        self.model_info.config(state="disabled")
        t.rowconfigure(6, weight=1)
        ttk.Button(t, text="Save XYZ…", command=self.save_xyz, style="Accent.TButton").grid(row=7, column=0, sticky="we", pady=(4, 0))

    # ---- tab 3
    def _tab_modify(self):
        t = self.tab_mod
        t.columnconfigure(0, weight=1)
        M = self.m = {}
        f = ttk.LabelFrame(t, text="Core / shell", padding=6)
        f.grid(row=0, column=0, sticky="we")
        M["shell_mat"] = tk.StringVar(value="None")
        self.cb_shell = self._row(f, 0, "Shell material", lambda p: ttk.Combobox(p, textvariable=M["shell_mat"],
                                                                                 width=22, state="readonly"))
        self.cb_shell.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        M["shell_t"] = tk.DoubleVar(value=2)
        sp = self._spin(f, 1, "Shell thickness", M["shell_t"], 0, 20, 1)
        self.shell_unit = ttk.Label(sp.master, text="layers")
        self.shell_unit.pack(side="left", padx=(4, 0))
        ttk.Label(f, text="The shell grows on every face of the shape you set on the Shape tab (the core). Its atoms "
                          "sit on the core's lattice (a coherent, fully strained shell); the shell's own CIF "
                          "only gives its elements. Tetrahedra and perovskite cubes count atom layers, other "
                          "shapes nanometres.", foreground="#555", wraplength=305).grid(
            row=2, column=0, columnspan=3, sticky="w", pady=(4, 0))

        f = ttk.LabelFrame(t, text="Slice through (view only)", padding=6)
        f.grid(row=1, column=0, sticky="we", pady=(8, 0))
        M["slice_on"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Slice through the model", variable=M["slice_on"],
                        command=self.on_slice).grid(row=0, column=0, columnspan=3, sticky="w")
        M["slice_plane"] = tk.StringVar(value="(100)")
        w = self._row(f, 1, "Plane", lambda p: ttk.Combobox(p, textvariable=M["slice_plane"], values=SLICE_PLANES,
                                                            width=14, state="readonly"))
        w.bind("<<ComboboxSelected>>", lambda e: self.on_slice())
        M["slice_hkl"] = tk.StringVar(value="1 1 0")
        e = self._row(f, 2, "Custom h k l", lambda p: ttk.Entry(p, textvariable=M["slice_hkl"], width=10))
        e.bind("<Return>", lambda ev: self.on_slice())
        e.bind("<FocusOut>", lambda ev: self.on_slice())
        M["slice_pos"] = tk.DoubleVar(value=0.0)
        self._spin(f, 3, "Position from centre", M["slice_pos"], -200, 200, 0.5, "Å", cmd=self.on_slice)
        M["slice_mode"] = tk.StringVar(value="half")
        row = ttk.Frame(f)
        row.grid(row=4, column=0, columnspan=3, sticky="w")
        ttk.Radiobutton(row, text="Remove the front half", value="half", variable=M["slice_mode"],
                        command=self.on_slice).pack(side="left")
        ttk.Radiobutton(row, text="Thin slab", value="slab", variable=M["slice_mode"],
                        command=self.on_slice).pack(side="left", padx=(10, 0))
        M["slice_t"] = tk.DoubleVar(value=4.0)
        self._spin(f, 5, "Slab thickness", M["slice_t"], 0.5, 50, 0.5, "Å", cmd=self.on_slice)
        bt = ttk.Frame(f)
        bt.grid(row=6, column=0, columnspan=3, sticky="w", pady=(4, 0))
        ttk.Button(bt, text="Look at the Cut", command=self.look_at_slice).pack(side="left")
        ttk.Button(bt, text="Through Selected Atom", command=self.slice_at_selected).pack(side="left", padx=6)
        ttk.Label(f, text="Hides the atoms in front of the plane (or outside a thin slab) so the core and the "
                          "interface become visible. Only the picture changes: saved files keep every atom.",
                  foreground="#555", wraplength=305).grid(row=7, column=0, columnspan=3, sticky="w", pady=(4, 0))

        f = ttk.LabelFrame(t, text="Lattice", padding=6)
        f.grid(row=2, column=0, sticky="we", pady=(8, 0))
        M["scale"] = tk.DoubleVar(value=100.0)
        self._spin(f, 0, "Scale all distances to", M["scale"], 80, 120, 0.1, "%")
        ttk.Label(f, text="For example 99.0 % shrinks the whole model by 1 % (lattice contraction).",
                  foreground="#555", wraplength=305).grid(row=1, column=0, columnspan=3, sticky="w")

        f = ttk.LabelFrame(t, text="Doping / alloying (random substitution)", padding=6)
        f.grid(row=3, column=0, sticky="we", pady=(8, 0))
        M["dfrom"], M["dto"] = tk.StringVar(), tk.StringVar(value="")
        self.cb_dfrom = self._row(f, 0, "Replace", lambda p: ttk.Combobox(p, textvariable=M["dfrom"], width=8,
                                                                          state="readonly"))
        self.cb_dfrom.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        e = self._row(f, 1, "by element", lambda p: ttk.Entry(p, textvariable=M["dto"], width=8))
        e.bind("<Return>", lambda ev: self.schedule_build())
        e.bind("<FocusOut>", lambda ev: self.schedule_build())
        M["dfrac"] = tk.DoubleVar(value=0.0)
        self._spin(f, 2, "Amount", M["dfrac"], 0, 100, 0.5, "%")
        M["dwhere"] = tk.StringVar(value=WHERE[0][1])
        w = self._row(f, 3, "Where", lambda p: ttk.Combobox(p, textvariable=M["dwhere"], width=14, state="readonly",
                                                            values=[n for _, n in WHERE]))
        w.bind("<<ComboboxSelected>>", lambda e: self.schedule_build())
        M["seed"] = tk.IntVar(value=1)
        self._spin(f, 4, "Random seed", M["seed"], 1, 9999)
        ttk.Label(f, text="The same seed always gives the same atoms; change it for another random "
                          "arrangement. Amount 0 = no doping.", foreground="#555", wraplength=305).grid(
            row=5, column=0, columnspan=3, sticky="w")
        from .shapes import PRESETS
        f = ttk.LabelFrame(t, text="Stacking faults and polytypes (zinc blende, wurtzite)", padding=6)
        f.grid(row=4, column=0, sticky="we", pady=(8, 0))
        M["stack_on"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Build from this stacking sequence", variable=M["stack_on"],
                        command=self.schedule_build).grid(row=0, column=0, columnspan=3, sticky="w")
        M["stack_preset"] = tk.StringVar(value=PRESETS[0][0])
        w = self._row(f, 1, "Preset", lambda p: ttk.Combobox(p, textvariable=M["stack_preset"], width=26,
                                                             state="readonly", values=[n for n, _ in PRESETS]))
        w.bind("<<ComboboxSelected>>", lambda e: self.on_stack_preset())
        M["stack"] = tk.StringVar(value="")
        e = self._row(f, 2, "Sequence", lambda p: ttk.Entry(p, textvariable=M["stack"], width=26))
        e.bind("<Return>", lambda ev: (M["stack_on"].set(True), self.schedule_build()))
        e.bind("<FocusOut>", lambda ev: self.schedule_build())
        ttk.Label(f, text="Close-packed double layers along [111] (zinc blende) or c (wurtzite): ABC = zinc blende, "
                          "AB = wurtzite. The sequence repeats; make it longer than the particle to get a single "
                          "fault. Bonds are ideal tetrahedra with the CIF's bond length. Use a sphere, rod, "
                          "platelet, Wulff or facet shape (the rod axis is the stacking axis).",
                  foreground="#555", wraplength=305).grid(row=3, column=0, columnspan=3, sticky="w", pady=(4, 0))

        f = ttk.LabelFrame(t, text="Capping atoms (passivation)", padding=6)
        f.grid(row=5, column=0, sticky="we", pady=(8, 0))
        M["cap_on"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Cap every dangling bond", variable=M["cap_on"],
                        command=self.schedule_build).grid(row=0, column=0, columnspan=3, sticky="w")
        M["cap_cat"], M["cap_an"] = tk.StringVar(value="Cl"), tk.StringVar(value="H")
        for r, (lab, var) in enumerate((("On cations", M["cap_cat"]), ("On anions", M["cap_an"]))):
            e = self._row(f, r + 1, lab, lambda p, v=var: ttk.Entry(p, textvariable=v, width=6))
            e.bind("<Return>", lambda ev: self.schedule_build())
            e.bind("<FocusOut>", lambda ev: self.schedule_build())
        ttk.Label(f, text="One atom is put along each missing bond, at the sum of the covalent radii (for example "
                          "Se–H 1.51 Å). Caps that would pile up at the same missing atom become one bridging cap on "
                          "that atom's site. Leave a box empty for no caps there. The model info shows the net "
                          "charge, so you can see how many charged ligands (X-type, such as Cl⁻ or carboxylate) "
                          "would balance it.", foreground="#555", wraplength=305).grid(
            row=3, column=0, columnspan=3, sticky="w", pady=(4, 0))

        f = self.cut_frame = ttk.LabelFrame(t, text="Delete atoms (changes the saved model)", padding=6)
        f.grid(row=6, column=0, sticky="we", pady=(8, 0))
        ttk.Label(f, text="Click an atom, Shift+click to add more, or hold Ctrl (Cmd on a Mac) and drag a box. "
                          "Then press Delete.", wraplength=305).grid(row=0, column=0, columnspan=3, sticky="w")
        bt = ttk.Frame(f)
        bt.grid(row=1, column=0, columnspan=3, sticky="w", pady=4)
        ttk.Button(bt, text="Delete Selected", command=self.delete_selected).pack(side="left")
        ttk.Button(bt, text="Undo", command=self.undo_edit).pack(side="left", padx=4)
        ttk.Button(bt, text="Restore All", command=self.restore_all).pack(side="left")
        ttk.Label(f, text="Cut along a plane", font=("", 9, "bold")).grid(row=2, column=0, sticky="w", pady=(6, 0))
        M["cut_hkl"] = tk.StringVar(value="1 1 1")
        self._row(f, 3, "Plane h k l", lambda p: ttk.Entry(p, textvariable=M["cut_hkl"], width=10))
        M["cut_d"] = tk.DoubleVar(value=5.0)
        self._spin(f, 4, "Distance from centre", M["cut_d"], -200, 200, 0.5, "Å", cmd=lambda: None)
        M["cut_side"] = tk.StringVar(value="beyond")
        row = ttk.Frame(f)
        row.grid(row=5, column=0, columnspan=3, sticky="w")
        ttk.Label(row, text="Remove atoms").pack(side="left")
        ttk.Radiobutton(row, text="beyond the plane", value="beyond", variable=M["cut_side"]).pack(side="left", padx=4)
        ttk.Radiobutton(row, text="behind it", value="behind", variable=M["cut_side"]).pack(side="left")
        bt = ttk.Frame(f)
        bt.grid(row=6, column=0, columnspan=3, sticky="w", pady=(4, 0))
        ttk.Button(bt, text="Cut", command=self.cut_plane).pack(side="left")
        ttk.Button(bt, text="Distance of Selected Atom", command=self.cut_at_selected).pack(side="left", padx=6)
        self.edit_label = ttk.Label(f, text="No atoms deleted.", foreground="#555", wraplength=305)
        self.edit_label.grid(row=7, column=0, columnspan=3, sticky="w", pady=(6, 0))
        ttk.Button(t, text="Clear All Modifications", command=self.clear_modify).grid(row=7, column=0, sticky="w",
                                                                                     pady=(10, 0))

    def on_stack_preset(self):
        from .shapes import PRESETS
        seq = dict(PRESETS)[self.m["stack_preset"].get()]
        self.m["stack"].set(seq)
        self.m["stack_on"].set(bool(seq))
        self.schedule_build()

    def clear_modify(self):
        self.m["shell_mat"].set("None")
        self.m["scale"].set(100.0)
        self.m["dfrac"].set(0.0)
        self.m["slice_on"].set(False)
        self.m["stack_on"].set(False)
        self.m["cap_on"].set(False)
        self.edits = []
        self.build_now()
        self.refresh_scene()

    # ---- tab 4
    def _tab_display(self):
        t = self.tab_disp
        t.columnconfigure(1, weight=1)
        o = self.opts
        self.v_stylename = tk.StringVar(value=dict(STYLES)[o["style"]])
        cb = self._row(t, 0, "Style", lambda p: ttk.Combobox(p, textvariable=self.v_stylename, state="readonly",
                                                             values=[n for _, n in STYLES]))
        cb.bind("<<ComboboxSelected>>", lambda e: (self.v_style.set(
            [k for k, n in STYLES if n == self.v_stylename.get()][0]), self.on_display()))
        self.dv = {}
        for r, (key, label, lo, hi) in enumerate([("atom_scale", "Atom size", 0.1, 1.0),
                                                   ("bond_radius", "Bond thickness", 0.03, 0.30),
                                                   ("persp", "Perspective", 0.0, 1.0), ("fog", "Depth fading", 0.0, 1.0),
                                                   ("gloss", "Shine", 0.0, 1.0),
                                                   ("poly_alpha", "Polyhedra opacity", 0.2, 1.0)], start=1):
            self.dv[key] = tk.DoubleVar(value=o[key])
            self._row(t, r, label, lambda p, k=key, lo=lo, hi=hi: theme.Slider(
                p, variable=self.dv[k], from_=lo, to=hi, command=lambda v: self.on_display(fast=True)),
                stretch=True)
        self.v_bondcol = tk.StringVar(value=o["bond_color"])
        row = ttk.Frame(t)
        row.grid(row=7, column=0, columnspan=3, sticky="w", pady=2)
        ttk.Label(row, text="Bond colour").pack(side="left")
        ttk.Radiobutton(row, text="two-colour", value="split", variable=self.v_bondcol,
                        command=self.on_display).pack(side="left", padx=6)
        ttk.Radiobutton(row, text="grey", value="grey", variable=self.v_bondcol,
                        command=self.on_display).pack(side="left")
        self.dc = {}
        checks = ttk.Frame(t)
        checks.grid(row=8, column=0, columnspan=3, sticky="we", pady=4)
        for k, (key, label) in enumerate([("outline", "Black outlines"), ("show_axes", "Axes a b c"),
                                          ("show_cell", "Unit-cell edges"), ("show_scale", "Scale bar"),
                                          ("highlight", "Colour by number of bonds")]):
            self.dc[key] = tk.BooleanVar(value=o[key])
            ttk.Checkbutton(checks, text=label, variable=self.dc[key],
                            command=self.on_display).grid(row=k // 2, column=k % 2, sticky="w", padx=(0, 10))
        self.v_apex = tk.BooleanVar(value=True)
        ttk.Checkbutton(checks, text="Turn a corner up", variable=self.v_apex,
                        command=self.on_apex).grid(row=2, column=1, sticky="w")
        self.v_labels = tk.StringVar(value=o["labels"])
        cb = self._row(t, 9, "Labels", lambda p: ttk.Combobox(p, textvariable=self.v_labels, values=LABELS,
                                                              state="readonly"))
        cb.bind("<<ComboboxSelected>>", lambda e: self.on_display())
        self.v_polymin = tk.IntVar(value=o.get("poly_min", 4))
        self._spin(t, 10, "Polyhedra need at least", self.v_polymin, 3, 8, unit="ligands",
                   cmd=lambda: self.on_display())
        self.bg_btn = self._row(t, 11, "Background", lambda p: tk.Label(p, width=6, relief="groove", cursor="hand2",
                                                                        bg=hexcol(o["bg"])))
        self.bg_btn.bind("<Button-1>", lambda e: self.pick_bg())
        ttk.Label(t, text="Elements  (tick ‘polyhedron’ to draw polyhedra around that element; style Polyhedra)",
                  wraplength=360).grid(row=12, column=0, columnspan=3, sticky="w", pady=(10, 2))
        self.el_frame = ttk.Frame(t)
        self.el_frame.grid(row=13, column=0, columnspan=3, sticky="we")
        row = ttk.Frame(t)
        row.grid(row=15, column=0, columnspan=3, sticky="we", pady=(10, 0))
        ttk.Button(row, text="Save PNG…", command=lambda: self.save_image(False)).pack(side="left")
        ttk.Button(row, text="Transparent PNG…", command=lambda: self.save_image(True)).pack(side="left", padx=4)
        ttk.Button(row, text="SVG…", command=self.save_svg).pack(side="left")
        ttk.Label(t, text="Colours, sizes and styles change only the picture, never the .xyz file.",
                  foreground="#555", wraplength=330).grid(row=14, column=0, columnspan=3, sticky="w", pady=(10, 0))

    # ---- tab 5
    def _tab_series(self):
        t = self.tab_series
        t.columnconfigure(0, weight=1)
        S = self.s = {}
        ttk.Label(t, text="Write many models at once, one .xyz file each, plus a summary table "
                          "(models_summary.csv).", wraplength=330).grid(row=0, column=0, sticky="w")
        f = ttk.LabelFrame(t, text="Tetrahedra (zinc blende)", padding=6)
        f.grid(row=1, column=0, sticky="we", pady=6)
        S["tet"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Include", variable=S["tet"], command=self.count_series).grid(row=0, column=0, sticky="w")
        S["n1"], S["n2"] = tk.IntVar(value=8), tk.IntVar(value=11)
        S["tmax"], S["emax"] = tk.IntVar(value=3), tk.IntVar(value=0)
        self._spin(f, 1, "Atoms per edge N, from", S["n1"], 2, 40, cmd=self.count_series)
        self._spin(f, 2, "to", S["n2"], 2, 40, cmd=self.count_series)
        self._spin(f, 3, "Corner truncation, 0 to", S["tmax"], 0, 20, cmd=self.count_series)
        self._spin(f, 4, "Edge truncation, 0 to", S["emax"], 0, 20, cmd=self.count_series)
        S["unequal"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Also corners truncated by different amounts", variable=S["unequal"],
                        command=self.count_series).grid(row=5, column=0, columnspan=3, sticky="w")
        S["both"] = tk.BooleanVar(value=False)
        self.ck_both = ttk.Checkbutton(f, text="Both surface terminations", variable=S["both"],
                                       command=self.count_series)
        self.ck_both.grid(row=6, column=0, columnspan=3, sticky="w")
        f = ttk.LabelFrame(t, text="Spheres", padding=6)
        f.grid(row=2, column=0, sticky="we", pady=6)
        S["sph"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Include", variable=S["sph"], command=self.count_series).grid(row=0, column=0, sticky="w")
        S["d1"], S["d2"], S["dd"] = tk.DoubleVar(value=2.0), tk.DoubleVar(value=3.6), tk.DoubleVar(value=0.4)
        self._spin(f, 1, "Diameter from", S["d1"], 0.4, 12, 0.1, "nm", cmd=self.count_series)
        self._spin(f, 2, "to", S["d2"], 0.4, 12, 0.1, "nm", cmd=self.count_series)
        self._spin(f, 3, "step", S["dd"], 0.05, 5, 0.05, "nm", cmd=self.count_series)
        S["allc"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Centre on each kind of atom in turn", variable=S["allc"],
                        command=self.count_series).grid(row=4, column=0, columnspan=3, sticky="w")
        f = ttk.LabelFrame(t, text="More shapes", padding=6)
        f.grid(row=3, column=0, sticky="we", pady=6)
        S["more"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Include", variable=S["more"], command=self.count_series).grid(row=0, column=0,
                                                                                             sticky="w")
        names = [n for k, n in SHAPES if k in series.VARY]
        S["mshape"] = tk.StringVar(value=dict(SHAPES)["cube"])
        cb = self._row(f, 1, "Shape", lambda p: ttk.Combobox(p, textvariable=S["mshape"], values=names, width=26,
                                                             state="readonly"))
        cb.bind("<<ComboboxSelected>>", lambda e: self.on_series_shape())
        self.series_vary = []
        for k in range(2):
            row0 = 2 + 4 * k
            if k == 1:
                S["vary2_on"] = tk.BooleanVar(value=False)
                ttk.Checkbutton(f, text="Also vary a second number (every combination)", variable=S["vary2_on"],
                                command=self.count_series).grid(row=row0, column=0, columnspan=3, sticky="w",
                                                                pady=(4, 0))
                row0 += 1
            pv = S["vary%d" % k] = tk.StringVar()
            cbv = self._row(f, row0, "Vary", lambda p, v=pv: ttk.Combobox(p, textvariable=v, width=22,
                                                                          state="readonly"))
            cbv.bind("<<ComboboxSelected>>", lambda e, k=k: self.on_series_param(k))
            lo, hi, st_ = tk.DoubleVar(value=2.0), tk.DoubleVar(value=4.0), tk.DoubleVar(value=0.5)
            S["from%d" % k], S["to%d" % k], S["step%d" % k] = lo, hi, st_
            w1 = self._spin(f, row0 + 1, "from", lo, 0, 100, 0.1, cmd=self.count_series)
            self._spin(f, row0 + 2, "to", hi, 0, 100, 0.1, cmd=self.count_series)
            self._spin(f, row0 + 3, "step", st_, 0.01, 50, 0.1, cmd=self.count_series)
            self.series_vary.append((cbv, w1))
        ttk.Label(f, text="Every other number (and the rod material of a dot-in-rod) is taken from the Shape tab.",
                  foreground="#555", wraplength=330).grid(row=12, column=0, columnspan=3, sticky="w", pady=(4, 0))
        S["mod"] = tk.BooleanVar(value=False)
        ttk.Checkbutton(t, text="Apply the Advanced tab (shell, scale, doping, stacking, caps) to every model",
                        variable=S["mod"], command=self.count_series).grid(row=4, column=0, sticky="w")
        self.series_count = ttk.Label(t, text="")
        self.series_count.grid(row=8, column=0, sticky="w", pady=4)
        ttk.Button(t, text="Choose Folder and Write Files…", command=self.run_series, style="Accent.TButton").grid(row=9, column=0, sticky="we")
        ttk.Button(t, text="Write the 15 Models of the Original Script…",
                   command=lambda: self.run_series(original=True)).grid(row=10, column=0, sticky="we", pady=4)
        self.series_bar = ttk.Progressbar(t)
        self.series_bar.grid(row=11, column=0, sticky="we", pady=4)
        self.series_log = tk.Text(t, height=10, width=40, wrap="word", font=("TkFixedFont", 9), relief="flat",
                                  bg=self.root.cget("bg"), highlightthickness=0)
        self.series_log.grid(row=12, column=0, sticky="nswe")
        t.rowconfigure(12, weight=1)
        self.on_series_shape()

    # ------------------------------------------------------------ keys
    def _bind_keys(self):
        r, mod = self.root, self.mod
        r.bind("<%s-o>" % mod, lambda e: self.open_cif())
        r.bind("<%s-s>" % mod, lambda e: self.save_xyz())
        r.bind("<%s-b>" % mod, lambda e: self.show_series())
        r.bind("<%s-e>" % mod, lambda e: self.save_image(False))
        r.bind("<%s-E>" % mod, lambda e: self.save_image(True))
        r.bind("<%s-V>" % mod, lambda e: self.save_svg())
        r.bind("<%s-d>" % mod, lambda e: self.show_pairs())
        r.bind("<%s-t>" % mod, lambda e: self.open_bond_table())
        r.bind("<%s-r>" % mod, lambda e: self.reset_view())
        r.bind("<%s-q>" % mod, lambda e: self.on_close())
        r.bind("<F1>", lambda e: self.open_help(0))
        r.bind("<F5>", lambda e: self.build_now())
        r.bind("<Escape>", lambda e: self.clear_selection())
        r.bind("<%s-z>" % mod, lambda e: self.undo_edit())
        c = self.canvas
        c.bind("<Delete>", lambda e: self.delete_selected())
        c.bind("<BackSpace>", lambda e: self.delete_selected())
        c.bind("<%s-a>" % mod, lambda e: self.select_all())
        step = 5
        c.bind("<Left>", lambda e: self.rotate_screen(-step, 0))
        c.bind("<Right>", lambda e: self.rotate_screen(step, 0))
        c.bind("<Up>", lambda e: self.rotate_screen(0, -step))
        c.bind("<Down>", lambda e: self.rotate_screen(0, step))
        c.bind("<Shift-Left>", lambda e: self.roll_by(-step))
        c.bind("<Shift-Right>", lambda e: self.roll_by(step))
        for k in ("plus", "equal", "KP_Add"):
            c.bind("<%s>" % k, lambda e: self.zoom_by(1.1))
        for k in ("minus", "KP_Subtract"):
            c.bind("<%s>" % k, lambda e: self.zoom_by(1 / 1.1))
        c.bind("f", lambda e: self.fit())
        for i, (key, _n) in enumerate(STYLES):
            c.bind(str(i + 1), lambda e, k=key: (self.v_style.set(k), self.on_display()))

    # ------------------------------------------------------------ structures
    @staticmethod
    def struct_label(path, yours=False):
        """List label: 'CdSe wurtzite (COD 9016056)'. The COD number comes from the file name."""
        stem = Path(path).stem
        cod = cif.cod_id_from_name(path)
        name = cif.COD_RE.sub("", stem).replace("_", " ")
        name = " ".join(name.replace("zincblende", "zinc blende").replace("orthorombic", "orthorhombic").split())
        return (name or stem) + ("  (COD %s)" % cod if cod else "") + ("  (yours)" if yours else "")

    def _sort_structs(self):
        """Keep the list alphabetical (case-insensitive), whatever is added or removed."""
        self.struct_files.sort(key=lambda np_: (np_[0].lower(), np_[1]))

    def _load_bundled(self):
        files = sorted(STRUCT_DIR.glob("*.cif"))
        hidden = set(self.settings.get("hidden_cifs", []))
        for p in files:
            if p.name not in hidden:
                self.struct_files.append((self.struct_label(p), str(p)))
        for p in self.settings.get("recent_cifs", []):
            if os.path.isfile(p) and p not in [q for _, q in self.struct_files]:
                self.struct_files.append((self.struct_label(p, True), p))
        self._sort_structs()
        self._fill_struct_list()
        start = [i for i, (_n, p) in enumerate(self.struct_files) if Path(p).name == DEFAULT_CIF]
        if not self.struct_files:                           # everything was hidden: bring the built-ins back
            self.settings["hidden_cifs"] = []
            return self._load_bundled()
        self.select_struct(start[0] if start else 0)
        self._update_restore_button()
        self.count_series()

    def _fill_struct_list(self):
        self.struct_list.delete(0, "end")
        for name, _p in self.struct_files:
            self.struct_list.insert("end", "  " + name)

    def _update_restore_button(self):
        hidden = self.settings.get("hidden_cifs", [])
        self.btn_restore.config(state="normal" if hidden else "disabled")

    def remove_struct(self):
        sel = self.struct_list.curselection()
        if not sel:
            self.status.set("Click a structure in the list first.")
            return
        i = sel[0]
        if len(self.struct_files) <= 1:
            messagebox.showinfo("Remove structure", "The list must keep at least one structure.", parent=self.root)
            return
        name, path = self.struct_files[i]
        if not messagebox.askyesno("Remove structure", "Remove “%s” from the list?\n\nThe file itself is not "
                                   "deleted. %s" % (name.strip(), "Restore Built-in brings it back."
                                                    if Path(path).parent == STRUCT_DIR else
                                                    "Add CIF… brings it back."), parent=self.root):
            return
        if Path(path).parent == STRUCT_DIR:
            hid = self.settings.setdefault("hidden_cifs", [])
            if Path(path).name not in hid:
                hid.append(Path(path).name)
        else:
            self.settings["recent_cifs"] = [q for q in self.settings.get("recent_cifs", []) if q != path]
        self.struct_files.pop(i)
        self._fill_struct_list()
        self._fill_modify_lists()
        self.select_struct(min(i, len(self.struct_files) - 1))
        self._update_restore_button()
        self._save_settings()
        self.status.set("Removed %s from the list." % name.strip())

    def restore_bundled(self):
        hidden = self.settings.get("hidden_cifs", [])
        if not hidden:
            return
        cur = self.struct_list.curselection()
        cur_path = self.struct_files[cur[0]][1] if cur else None
        self.settings["hidden_cifs"] = []
        own = [(n, p) for n, p in self.struct_files if Path(p).parent != STRUCT_DIR]
        self.struct_files = [(self.struct_label(p), str(p)) for p in sorted(STRUCT_DIR.glob("*.cif"))] + own
        self._sort_structs()
        self._fill_struct_list()
        self._fill_modify_lists()
        paths = [p for _n, p in self.struct_files]
        idx = paths.index(cur_path) if cur_path in paths else 0
        self.struct_list.selection_clear(0, "end")
        self.struct_list.selection_set(idx)
        self._update_restore_button()
        self._save_settings()
        self.status.set("Built-in structures restored.")

    def on_pick_struct(self, _e=None):
        sel = self.struct_list.curselection()
        if sel:
            self.select_struct(sel[0])

    def select_struct(self, idx):
        name, path = self.struct_files[idx]
        try:
            s = cif.read_cif(path)[0]
        except Exception as err:
            messagebox.showerror("Cannot read this CIF file", "%s\n\n%s" % (path, err), parent=self.root)
            return False
        if s is not self.struct and self.struct is not None:
            self.edits = []
        self.struct = s
        self.struct_list.selection_clear(0, "end")
        self.struct_list.selection_set(idx)
        self._show_struct_info()
        for el in s.elements:
            if el not in self.el_style:
                z, col, rad = info(el)
                self.el_style[el] = [tuple(col), rad]
        self._fill_elements()
        els = s.elements
        self.cb_term.config(values=els)
        self.v["term"].set(els[0])
        cats = [e for e in els if not is_anion(e, s.oxidation)] or els
        self.cb_outer.config(values=cats + [e for e in els if e not in cats])
        self.v["outer"].set(cats[0])
        from . import shapes
        self.plate_note.config(text="Layers are counted along %s: one monolayer = %.3f Å (one cation and one anion "
                               "layer). A half number (4.5) puts the chosen element on both faces."
                               % ("[001]" if s.system == "cubic" else "c", shapes.layer_spacing(s)))
        self.poly_els = set(self.default_poly_els(s))
        roles = builder.perovskite_roles(s)
        if roles:
            A, B, X = roles
            vals = ["%s%s surface (AX)" % (A, X), "%s%s2 surface (BX2)" % (B, X)]
            self.cb_pterm.config(values=vals)
            if self.v["pterm"].get() not in vals:
                self.v["pterm"].set(vals[0])
        self._fill_modify_lists()
        centres = ["%s atom (%s)" % (el, label) for label, el, _f, _o in s.sites] + ["Custom point (below)"]
        self.cb_centre.config(values=centres)
        self.v["centre"].set(centres[0])
        zb = bool(s.zincblende())
        key = self.shape_key()
        if roles and key in ("tetra",):
            self.v_shape.set(dict(SHAPES)["pcube"])
        elif not zb and key == "tetra":
            self.v_shape.set(dict(SHAPES)["prism" if s.system == "hexagonal" else "sphere"])
        elif not roles and key == "pcube":
            self.v_shape.set(dict(SHAPES)["tetra" if zb else "sphere"])
        self.ck_both.config(text="Both surface terminations (%s and %s)" % tuple(els[:2]) if len(els) == 2
                            else "Both surface terminations")
        self.on_shape()
        self.count_series()
        return True

    def open_cif(self):
        path = filedialog.askopenfilename(parent=self.root, title="Open a CIF file", initialdir=self._dir("cif_dir"),
                                          filetypes=[("CIF files", "*.cif"), ("All files", "*.*")])
        if not path:
            return
        self.settings["cif_dir"] = os.path.dirname(path)
        known = [p for _n, p in self.struct_files]
        if path not in known:
            self.struct_files.append((self.struct_label(path, True), path))
            self._sort_structs()
            self._fill_struct_list()
            self._fill_modify_lists()
        idx = [p for _n, p in self.struct_files].index(path)
        if self.select_struct(idx):
            rec = [p for p in self.settings.get("recent_cifs", []) if p != path]
            self.settings["recent_cifs"] = ([path] + rec)[:8]
            self.nb.select(self.tab_struct)
        elif path not in known:
            self.struct_files = [(n, q) for n, q in self.struct_files if q != path]
            self._fill_struct_list()
            self._fill_modify_lists()

    def show_unit_cell(self):
        self.v_shape.set(dict(SHAPES)["supercell"])
        for ax in "abc":
            self.v["n" + ax].set(1)
        self.on_shape()

    def _fill_elements(self):
        for w in self.el_frame.winfo_children():
            w.destroy()
        self.el_vars = {}
        els = self.cluster.elements if self.cluster else (self.struct.elements if self.struct else [])
        for r, el in enumerate(els):
            if el not in self.el_style:
                z, col, rad = info(el)
                self.el_style[el] = [tuple(col), rad]
            col, rad = self.el_style[el]
            ttk.Label(self.el_frame, text=el, width=3).grid(row=r, column=0, sticky="w")
            sw = tk.Label(self.el_frame, width=3, relief="flat", bg=hexcol(col), cursor="hand2",
                          highlightthickness=1, highlightbackground=theme.BORDER)
            sw.grid(row=r, column=1, padx=4, pady=2)
            sw.bind("<Button-1>", lambda ev, e=el: self.pick_el_color(e))
            ttk.Label(self.el_frame, text="radius").grid(row=r, column=2)
            var = tk.DoubleVar(value=rad)
            self.el_vars[el] = var
            sp = ttk.Spinbox(self.el_frame, textvariable=var, from_=0.2, to=3.0, increment=0.05, width=4,
                             command=self.on_el_radius)
            sp.grid(row=r, column=3, padx=4)
            sp.bind("<Return>", lambda e: self.on_el_radius())
            sp.bind("<FocusOut>", lambda e: self.on_el_radius())
            ttk.Label(self.el_frame, text="Å").grid(row=r, column=4)
            pv = tk.BooleanVar(value=el in self.poly_els)
            self.el_vars["poly_" + el] = pv
            ttk.Checkbutton(self.el_frame, text="polyhedron", variable=pv,
                            command=lambda e=el: self.toggle_poly(e)).grid(row=r, column=5, padx=(6, 0))
        ttk.Button(self.el_frame, text="Standard colours and sizes",
                   command=self.reset_elements).grid(row=len(els), column=0, columnspan=6, sticky="w", pady=4)

    def pick_el_color(self, el):
        c = colorchooser.askcolor(color=hexcol(self.el_style[el][0]), parent=self.root, title="Colour of %s" % el)
        if c and c[0]:
            self.el_style[el][0] = tuple(int(v) for v in c[0])
            self._fill_elements()
            self.refresh_scene()

    def toggle_poly(self, el):
        if self.el_vars["poly_" + el].get():
            self.poly_els.add(el)
        else:
            self.poly_els.discard(el)
        if self.poly_els and self.opts["style"] != "poly":
            self.v_style.set("poly")
            self.on_display()
        else:
            self.refresh_scene()

    def default_poly_els(self, s):
        cats = [e for e in s.elements if not is_anion(e, s.oxidation)]
        if not cats or len(cats) == len(s.elements):
            return []
        return [min(cats, key=lambda e: COVALENT.get(e, 2.0))]

    def on_el_radius(self):
        for el, var in self.el_vars.items():
            if el.startswith("poly_"):
                continue
            try:
                self.el_style[el][1] = min(3.0, max(0.1, float(var.get())))
            except (tk.TclError, ValueError):
                pass
        self.refresh_scene()

    def reset_elements(self):
        for el in list(self.el_style):
            z, col, rad = info(el)
            self.el_style[el] = [tuple(col), rad]
        self._fill_elements()
        self.refresh_scene()

    def pick_bg(self):
        c = colorchooser.askcolor(color=hexcol(self.opts["bg"]), parent=self.root, title="Background colour")
        if c and c[0]:
            self.opts["bg"] = [int(v) for v in c[0]]
            self.bg_btn.config(bg=hexcol(self.opts["bg"]))
            self.canvas.config(bg=hexcol(self.opts["bg"]))
            self.request_render()

    # ------------------------------------------------------------ shape and build
    def shape_key(self):
        return [k for k, n in SHAPES if n == self.v_shape.get()][0]

    def on_shape(self):
        key = self.shape_key()
        if key == "tetra" and self.struct is not None and not self.struct.zincblende():
            messagebox.showinfo("Tetrahedron", "Exact tetrahedra need a zinc blende structure (cubic, two "
                                "elements). For this structure use a facet-cut shape instead.", parent=self.root)
            key = "sphere"
            self.v_shape.set(dict(SHAPES)[key])
        if key in ("icosa", "deca") and self.struct is not None and len(self.struct.elements) != 1:
            messagebox.showinfo("Icosahedron and decahedron", "These twinned shapes are made for one-element "
                                "metals such as Au, Ag, Pt, Pd or Cu. Pick one of those on the Structure tab.",
                                parent=self.root)
            key = "sphere"
            self.v_shape.set(dict(SHAPES)[key])
        if key == "pcube" and self.struct is not None and not builder.perovskite_roles(self.struct):
            messagebox.showinfo("Perovskite nanocube", "Perovskite cubes need an ABX3 perovskite structure, "
                                "for example CsPbBr3 (cubic or orthorhombic).", parent=self.root)
            key = "sphere"
            self.v_shape.set(dict(SHAPES)[key])
        for k, f in self.frames.items():
            if k == key:
                f.grid(row=0, column=0, sticky="we")
            else:
                f.grid_remove()
        self.shell_unit.config(text="layers" if key in ("tetra", "pcube") else "nm")
        if key in NO_CUT_OPTS:
            self.cut_opts.grid_remove()
        else:
            self.cut_opts.grid()
        self.v_apex.set(key == "tetra")
        self.on_n(build=False)
        self.on_sep(build=False)
        self._fit_next = True
        self.build_now()

    def on_n(self, build=True):
        try:
            N = int(self.v["N"].get())
        except (tk.TclError, ValueError):
            return
        top = builder.tetra_valid_range(N)
        for s in [self.sp_t, self.sp_e] + self.sp_tc:
            s.config(to=top)
        if self.struct is not None:
            a = self.struct.cell[0]
            L = (N - 1) * a / math.sqrt(2)
            self.tetra_note.config(text="Edge of the untruncated tetrahedron: %.2f nm between corner atoms "
                                        "(spacing %.3f Å along the edge)." % (L / 10, a / math.sqrt(2)))
        if build:
            self.schedule_build()

    def on_sep(self, build=True):
        sep = self.v["sep"].get()
        self.sp_t.config(state="disabled" if sep else "normal")
        for s in self.sp_tc:
            s.config(state="normal" if sep else "disabled")
        if sep and build:
            for var in self.v["tc"]:
                var.set(self.v["t"].get())
        if build:
            self.schedule_build()

    def params(self, key=None, modify=True):
        V, key = self.v, key or self.shape_key()
        p = self.modify_params() if (key != "supercell" and modify) else {}
        if key == "tetra":
            p.update(N=int(V["N"].get()), e=int(V["e"].get()), term=V["term"].get(), min_nb=int(V["minnb"].get()[0]))
            p["t"] = tuple(int(x.get()) for x in V["tc"]) if V["sep"].get() else int(V["t"].get())
        elif key == "supercell":
            p.update(na=int(V["na"].get()), nb=int(V["nb"].get()), nc=int(V["nc"].get()), boundary=V["boundary"].get(),
                     neighbours=V["neighbours"].get())
            sc = float(self.m["scale"].get())
            if abs(sc - 100) > 1e-9:
                p["scale"] = sc
        elif key == "icosa":
            p["shells"] = int(V["shells"].get())
        elif key == "deca":
            p["n"] = int(V["dn"].get())
        elif key == "dotrod":
            p.pop("shell", None)
            p.update(diameter=float(V["rdiam"].get()), length=float(V["rlen"].get()), core=float(V["rcore"].get()),
                     pos=float(V["rpos"].get()), rod=V["rod_mat"].get(), prune=2)
        elif key == "pcube":
            vals = list(self.cb_pterm.cget("values"))
            p.update(n=int(V["pn"].get()), pterm="BX2" if vals and V["pterm"].get() == vals[-1] else "AX")
        else:
            p["prune"] = int(V["prune"].get())
            vals = list(self.cb_centre.cget("values"))
            ci = vals.index(V["centre"].get()) if V["centre"].get() in vals else 0
            if ci >= len(self.struct.sites):
                nums = V["cfrac"].get().replace(",", " ").split()
                if len(nums) != 3:
                    raise builder.BuildError("The custom centre needs three numbers: x y z (fractions of the cell).")
                p["centre"] = tuple(float(x) for x in nums)
            else:
                p["centre"] = ci
            if key == "sphere":
                p["diameter"] = float(V["diameter"].get())
            elif key == "cube":
                p["edge"] = float(V["cube_edge"].get())
            elif key == "octa":
                p["edge"] = float(V["octa_edge"].get())
            elif key == "cubo":
                p.update(width=float(V["width"].get()), ratio=float(V["ratio"].get()))
            elif key == "prism":
                p.update(diameter=float(V["pdiam"].get()), length=float(V["plen"].get()))
            elif key == "platelet":
                p.update(ml=float(V["ml"].get()), lx=float(V["lx"].get()), ly=float(V["ly"].get()),
                         outer=V["outer"].get())
            elif key == "wulff":
                p.update(wulff=self.wulff_text.get("1.0", "end"), size=float(V["wsize"].get()))
            elif key == "facets":
                name = "".join(ch for ch in V["fname"].get() if ch.isalnum() or ch in "-.") or "custom"
                p.update(facets=self.facet_text.get("1.0", "end"), symmetry=V["sym"].get(), name=name)
        return key, p

    def modify_params(self):
        """Settings of the Advanced tab as build parameters."""
        M, out = self.m, {}
        if M["shell_mat"].get() not in ("", "None"):
            t = float(M["shell_t"].get())
            if t > 0:
                out["shell"] = t
                out["shell_name"] = M["shell_mat"].get()
        sc = float(M["scale"].get())
        if not 50 <= sc <= 200:
            raise builder.BuildError("The scale must be between 50 and 200 %.")
        if abs(sc - 100) > 1e-9:
            out["scale"] = sc
        frac = float(M["dfrac"].get())
        to = M["dto"].get().strip()
        if frac > 0 and to:
            el = clean_symbol(to)
            if el not in ELEMENTS:
                raise builder.BuildError("'%s' is not an element symbol this app knows." % to)
            where = [k for k, n in WHERE if n == M["dwhere"].get()][0]
            out["dope"] = {"from": M["dfrom"].get(), "to": el, "frac": min(frac, 100) / 100.0,
                           "where": where, "seed": int(M["seed"].get())}
        if M["cap_on"].get():
            caps = {}
            for k, var in (("cation", M["cap_cat"]), ("anion", M["cap_an"])):
                txt = var.get().strip()
                if txt:
                    el = clean_symbol(txt)
                    if el not in ELEMENTS:
                        raise builder.BuildError("'%s' is not an element symbol this app knows." % txt)
                    caps[k] = el
            if caps:
                out["caps"] = caps
        return out

    def _fill_modify_lists(self):
        names = ["None"] + [n for n, _p in self.struct_files]
        self.cb_shell.config(values=names)
        cur = [n for n, p in self.struct_files if self.struct is not None and p == self.struct.source]
        rods = [n for n in names[1:] if n not in cur]
        self.cb_rod.config(values=rods)
        if self.v["rod_mat"].get() not in rods:
            pick = [n for n in rods if n.startswith("CdS wurtzite")] or rods[:1]
            self.v["rod_mat"].set(pick[0] if pick else "")
        if self.m["shell_mat"].get() not in names:
            self.m["shell_mat"].set("None")
        els = self.struct.elements if self.struct else []
        self.cb_dfrom.config(values=els)
        if self.m["dfrom"].get() not in els and els:
            self.m["dfrom"].set(els[0])

    def shell_struct(self):
        name = self.m["shell_mat"].get()
        for n, path in self.struct_files:
            if n == name:
                if path not in self._struct_cache:
                    self._struct_cache[path] = cif.read_cif(path)[0]
                return self._struct_cache[path]
        return None

    def make_table(self, elements=None, oxidation=None):
        t = BondTable(self.table.user)
        if self.struct is not None:
            t.set_context(elements or self.struct.elements, oxidation if oxidation is not None else self.struct.oxidation)
        elif elements:
            t.set_context(elements, oxidation)
        return t

    def _show_struct_info(self):
        if self.struct is None:
            return
        s = self.struct
        w = self.struct_info
        self._set_text(w, s.summary(self.make_table()))
        w.config(state="normal")
        if s.citation:
            w.insert("end", "\n\nSource: " + s.citation)
        if s.cod_id:
            url = cif.cod_url(s.cod_id)
            w.insert("end", "\n\nCrystallography Open Database entry %s. To cite this structure, use this link:\n"
                     % s.cod_id)
            w.insert("end", url, ("link",))
            w.tag_config("link", foreground="#1a5fb4", underline=True)
            w.tag_bind("link", "<Enter>", lambda e: w.config(cursor="hand2"))
            w.tag_bind("link", "<Leave>", lambda e: w.config(cursor=""))
            w.tag_bind("link", "<Button-1>", lambda e, u=url: self.open_link(u))
            w.insert("end", "\n(Clicking opens the page in your web browser. Right-click to copy the link.)")
            w.tag_bind("link", "<Button-3>", lambda e, u=url: self.copy_text(u))
            w.tag_bind("link", "<Button-2>", lambda e, u=url: self.copy_text(u))
        w.config(state="disabled")

    def open_link(self, url):
        import webbrowser
        webbrowser.open(url)
        self.status.set("Opened %s in your web browser." % url)

    def copy_text(self, text):
        self.root.clipboard_clear()
        self.root.clipboard_append(text)
        self.status.set("Copied: %s" % text)

    def schedule_build(self, *_):
        if self._build_job:
            self.root.after_cancel(self._build_job)
        self._build_job = self.root.after(250, self.build_now)

    def build_now(self):
        if self._build_job:
            self.root.after_cancel(self._build_job)
            self._build_job = None
        if self.struct is None:
            return
        try:
            key, p = self.params()
        except (tk.TclError, ValueError):
            self.status.set("Waiting for a complete number…")
            return
        except builder.BuildError as err:
            self.status.set(str(err).split("\n")[0])
            return
        sig = (id(self.struct), key, json.dumps(p, sort_keys=True, default=str), json.dumps(self.table.to_json()),
               self.m["stack"].get().strip().upper() if self.m["stack_on"].get() else "")
        if sig == getattr(self, "_last_sig", None) and self._base is not None:
            self.show_edited()
            return
        self.root.config(cursor="watch")
        self.root.update_idletasks()
        try:
            bs = self.build_struct()
            if key == "dotrod":
                shell = self.rod_struct()
            else:
                shell = self.shell_struct() if p.get("shell") else None
            if shell is not None and len(shell.elements) != len(self.struct.elements):
                raise builder.BuildError("The %s material must have as many elements as the core (%d)."
                                         % ("rod" if key == "dotrod" else "shell", len(self.struct.elements)))
            table = self.make_table()
            c = builder.build(bs, key, p, table, shell)
        except builder.BuildError as err:
            self.status.set("Not built: " + str(err).split("\n")[0])
            self._set_text(self.model_info, "Not built.\n\n%s" % err)
            return
        except Exception as err:
            self.status.set("Not built: %s" % err)
            traceback.print_exc()
            return
        finally:
            self.root.config(cursor="")
        self._last_sig = sig
        self._base, self._base_table, self._base_from_struct = c, table, True
        self._built_struct = bs
        self._base_ox = self.struct.oxidation
        self.show_edited(new_base=True)

    def build_struct(self):
        """The structure the model is cut from: the CIF, or a stacking sequence built from it."""
        seq = self.m["stack"].get().strip() if self.m["stack_on"].get() else ""
        if not seq:
            return self.struct
        from . import shapes
        k = (id(self.struct), seq.upper())
        if getattr(self, "_stack_cache", (None,))[0] != k:
            self._stack_cache = (k, shapes.stacked_structure(self.struct, seq))
        return self._stack_cache[1]

    def lat_struct(self):
        """Structure whose lattice defines (h k l) and [u v w] for the model on screen."""
        if self._base_from_struct and getattr(self, "_built_struct", None) is not None:
            return self._built_struct
        return self.struct

    def rod_struct(self):
        name = self.v["rod_mat"].get()
        for n, path in self.struct_files:
            if n == name:
                return cif.read_cif(path)[0]
        return None

    # ------------------------------------------------------------ deleting atoms
    def plane_normal(self, hkl):
        """Unit normal of the plane (h k l) in model coordinates (Cartesian for an opened .xyz)."""
        if self._base_from_struct and self.struct is not None:
            return builder.hkl_normal(self.lat_struct(), hkl)
        v = np.asarray(hkl, float)
        return v / np.linalg.norm(v)

    def show_edited(self, new_base=False, keep_view=False):
        """Shows the base model with the deletions applied."""
        if self._base is None:
            return
        key = (id(self._base), json.dumps(self.edits))
        if key == self._shown_key and self.cluster is not None and not new_base:
            return
        msg = ""
        if self.edits:
            try:
                c, missing = builder.apply_edits(self._base, self.edits, self.plane_normal, self._base_table)
            except builder.BuildError as err:
                self.edits.pop()
                messagebox.showinfo("Delete atoms", str(err), parent=self.root)
                return self.show_edited(keep_view=True)
            if missing and new_base:
                kept = []
                for ed in self.edits:
                    if ed["type"] != "atoms":
                        kept.append(ed)
                        continue
                    n_missing = builder.apply_edits(self._base, [ed], self.plane_normal, self._base_table)[1]
                    if n_missing == 0:
                        kept.append(ed)
                if len(kept) != len(self.edits):
                    self.edits = kept
                    msg = ("The model changed, so the atoms deleted by hand were restored "
                           "(plane cuts are kept).")
                    return self.show_edited(new_base=True) or self.status.set(msg)
        else:
            c = self._base
        self._shown_key = key
        self.set_cluster(c, getattr(self, "_base_ox", None), keep_view=keep_view)
        self._update_edit_label()
        if msg:
            self.status.set(msg)

    def _update_edit_label(self):
        n_atoms = sum(len(e["keys"]) for e in self.edits if e["type"] == "atoms")
        cuts = [e for e in self.edits if e["type"] == "plane"]
        if not self.edits:
            txt = "No atoms deleted."
        else:
            parts = []
            if n_atoms:
                parts.append("%d atom%s deleted by hand" % (n_atoms, "" if n_atoms == 1 else "s"))
            for e in cuts:
                parts.append("cut %s at %.1f Å (%s)" % ("(%s)" % builder.hkl_label(e["hkl"]), e["d"],
                                                       "beyond removed" if e["side"] == "beyond" else "behind removed"))
            txt = "; ".join(parts) + ". Undo or Restore All bring them back."
        self.edit_label.config(text=txt)

    def delete_selected(self):
        c = self.cluster
        if c is None or not self.selection:
            self.status.set("Select atoms first: click, Shift+click, or Ctrl+drag a box.")
            return
        keys = [[round(float(v), 4) for v in c.xyz[i]] for i in self.selection]
        self.edits.append({"type": "atoms", "keys": keys})
        self.show_edited(keep_view=True)
        self.status.set("%d atom%s deleted. %s+Z undoes it." % (len(keys), "" if len(keys) == 1 else "s", self.acc))

    def cut_plane(self):
        try:
            hkl = builder.parse_hkl(self.m["cut_hkl"].get())
            d = float(self.m["cut_d"].get())
        except (builder.BuildError, ValueError, tk.TclError) as err:
            messagebox.showinfo("Cut along a plane", str(err) or "Check the numbers.", parent=self.root)
            return
        if self._base is None:
            return
        self.edits.append({"type": "plane", "hkl": list(hkl), "d": d, "side": self.m["cut_side"].get()})
        self.show_edited(keep_view=True)

    def cut_at_selected(self):
        if not self.selection or self.cluster is None:
            self.status.set("Click an atom first.")
            return
        try:
            n = self.plane_normal(builder.parse_hkl(self.m["cut_hkl"].get()))
        except builder.BuildError as err:
            self.status.set(str(err))
            return
        self.m["cut_d"].set(round(float(self.cluster.xyz[self.selection[-1]] @ n), 2))

    def undo_edit(self):
        if not self.edits:
            self.status.set("Nothing to undo.")
            return
        self.edits.pop()
        self.show_edited(keep_view=True)

    def restore_all(self):
        if self.edits:
            self.edits = []
            self.show_edited(keep_view=True)
            self.status.set("All deleted atoms restored.")

    def show_cut_tools(self):
        self.nb.select(self._mod_scroll)
        self.root.update_idletasks()
        self._mod_scroll.canvas.yview_moveto(1.0)

    def select_all(self):
        self.selection = [int(i) for i in self.scene_idx]
        self.show_measure()
        self.request_render()

    def select_surface(self):
        c = self.cluster
        if c is None:
            return
        vis = set(int(i) for i in self.scene_idx)
        full = {e: max([c.coord[i] for i, x in enumerate(c.els) if x == e and c.real[i]], default=0)
                for e in c.elements}
        self.selection = [i for i in range(len(c.els)) if i in vis and c.real[i] and c.coord[i] < full[c.els[i]]]
        self.show_measure()
        self.request_render()

    def model_oxidation(self, given=None):
        """Oxidation states for the charge count: the file's, else common states that make the
        bulk crystal neutral (shell / rod material, dopants and capping atoms added)."""
        from .bonds import assumed_oxidation, COMMON_OX
        if self.struct is None:
            return given, ""
        ox, src = assumed_oxidation(self.struct.elements, self.struct.oxidation, self.struct.els)
        ox = dict(ox)
        sh = self.shell_struct() if self.m["shell_mat"].get() not in ("", "None") else None
        if self.shape_key() == "dotrod":
            sh = self.rod_struct()
        if sh is not None:
            o2, s2 = assumed_oxidation(sh.elements, sh.oxidation, sh.els)
            for e, q in o2.items():
                ox.setdefault(e, q)
        for e in (given or {}):
            ox.setdefault(e, given[e])
        for e in (self.cluster.elements if self.cluster else []):
            if e not in ox and e in COMMON_OX:
                ox[e] = COMMON_OX[e][0]
        return ox, src

    def set_cluster(self, c, oxidation=None, fit=None, keep_view=False):
        first = self.cluster is None
        old_extent = self.scene.extent if self.scene else None
        self.cluster = c
        self.selection = []
        if self.struct is not None:                         # dopant / shell elements follow their host
            ox = dict(self.struct.oxidation)
            for e in c.elements:
                if e in self.struct.elements or e in self.poly_els:
                    continue
                same = [h for h in self.poly_els if is_anion(h, ox) == is_anion(e, ox)]
                if same:
                    self.poly_els.add(e)
        text = "File name:\n%s\n\n%s" % (c.filename(), c.stats(*self.model_oxidation(oxidation)))
        self._set_text(self.model_info, text)
        self._fill_elements()
        self.on_apex(render=False)
        self.refresh_scene(render=False)
        if fit or first or getattr(self, "_fit_next", False) or (
                not keep_view and old_extent and abs(self.scene.extent - old_extent) > 0.25 * old_extent):
            self._fit_next = False
            self.fit(render=False)
        self.status.set("%s   %d atoms" % (c.formula(), len(c.real_els)))
        self.bond_label.config(text=c.bond_text or "")
        self.request_render()

    def open_xyz(self):
        path = filedialog.askopenfilename(parent=self.root, title="Open an XYZ file to look at",
                                          initialdir=self._dir("xyz_dir"),
                                          filetypes=[("XYZ files", "*.xyz"), ("All files", "*.*")])
        if not path:
            return
        try:
            c = builder.read_xyz(path)
            c.xyz = c.xyz - c.xyz.mean(0)
            t = BondTable(self.table.user)
            t.set_context(c.elements)
            c.set_bonds(t)
        except Exception as err:
            messagebox.showerror("Cannot read this file", str(err), parent=self.root)
            return
        self.settings["xyz_dir"] = os.path.dirname(path)
        self._last_sig = None
        self._base, self._base_table, self._base_from_struct = c, t, False
        self._base_ox = self.struct.oxidation if self.struct else None
        self.edits = []
        self._fit_next = True
        self.show_edited(new_base=True)
        self.status.set("Viewing %s   (%d atoms). Change any shape setting to go back to building."
                        % (os.path.basename(path), len(c.els)))

    # ------------------------------------------------------------ scene
    def on_display(self, fast=False):
        if not hasattr(self, "v_labels"):
            return
        o = self.opts
        o["style"] = self.v_style.get()
        self.v_stylename.set(dict(STYLES)[o["style"]])
        for k, var in self.dv.items():
            o[k] = round(float(var.get()), 3)
        for k, var in self.dc.items():
            o[k] = bool(var.get())
        o["bond_color"] = self.v_bondcol.get()
        o["labels"] = self.v_labels.get()
        try:
            o["poly_min"] = int(self.v_polymin.get())
        except (tk.TclError, ValueError):
            pass
        self.refresh_scene(fast=fast)
        if fast:
            self._settle()

    def reset_display(self):
        self.opts = dict(DEFAULTS)
        self.v_style.set(self.opts["style"])
        for k, var in self.dv.items():
            var.set(self.opts[k])
        for k, var in self.dc.items():
            var.set(self.opts[k])
        self.v_bondcol.set(self.opts["bond_color"])
        self.v_labels.set(self.opts["labels"])
        self.v_polymin.set(self.opts["poly_min"])
        self.bg_btn.config(bg=hexcol(self.opts["bg"]))
        self.canvas.config(bg=hexcol(self.opts["bg"]))
        self.reset_elements()
        self.on_display()

    def on_apex(self, render=True):
        if self.cluster is not None and self.v_apex.get() and len(self.cluster.xyz) > 1:
            self.M = rd.apex_matrix(self.cluster.xyz)
        else:
            self.M = np.eye(3)
        if render:
            self.refresh_scene()

    def refresh_scene(self, render=True, fast=False):
        c = self.cluster
        if c is None:
            return
        o = self.opts
        n = len(c.els)
        xyz = c.xyz @ self.M.T
        style = o["style"]
        base = np.array([self.el_style.get(e, [None, info(e)[2]])[1] for e in c.els])
        if style == "space":
            radii = base
        elif style == "stick":
            radii = np.full(n, o["bond_radius"])
        elif style == "poly":
            radii = base * o["atom_scale"] * 0.7
        else:
            radii = base * o["atom_scale"]
        colors = [tuple(self.el_style.get(e, [info(e)[1]])[0]) for e in c.els]
        if o["highlight"] and len(c.coord) == n:
            full = {e: max([c.coord[i] for i, x in enumerate(c.els) if x == e and c.real[i]], default=0)
                    for e in c.elements}
            for i in range(n):
                cn = int(c.coord[i])
                if c.real[i] and cn < full[c.els[i]]:
                    colors[i] = CN_COLORS.get(cn, CN_COLORS[0])
        labels = None
        if o["labels"] == "Element":
            labels = list(c.els)
        elif o["labels"] == "Atom number":
            labels = [str(i + 1) if c.real[i] else "" for i in range(n)]
        elif o["labels"] == "Number of bonds":
            labels = [str(int(v)) for v in c.coord]
        polys, hidden = [], set()
        if style == "poly" and len(c.pairs) and self.poly_els:
            faces, hidden = self.polyhedra(c)
            for idx, ctr in faces:
                el = c.els[ctr]
                polys.append((idx, tuple(self.el_style.get(el, [info(el)[1]])[0]), ctr))
        if self.struct is not None and self._last_sig is not None:
            axes, names = self.lat_struct().lattice @ self.M.T, "abc"
        else:
            axes, names = np.eye(3) @ self.M.T, "xyz"
        cell = c.cell_lines @ self.M.T if len(c.cell_lines) else None
        vis = self.slice_mask(c)
        idx = np.arange(n) if vis is None else np.where(vis)[0]
        pairs = c.pairs
        if vis is not None:
            new = -np.ones(n, int)
            new[idx] = np.arange(len(idx))
            okp = vis[pairs[:, 0]] & vis[pairs[:, 1]] if len(pairs) else np.zeros(0, bool)
            old_k = np.where(okp)[0]
            remap = {int(k): m for m, k in enumerate(old_k)}
            pairs = new[pairs[okp]] if len(pairs) else pairs
            hidden = {remap[k] for k in hidden if k in remap}
            byc = {}
            for f, col, ctr in polys:
                byc.setdefault(ctr, []).append((f, col))
            polys = []
            for ctr, fl in byc.items():
                if vis[ctr] and all(vis[q] for f, _c in fl for q in f):
                    polys += [([int(new[q]) for q in f], col, int(new[ctr])) for f, col in fl]
            xyz, radii = xyz[idx], radii[idx]
            colors = [colors[i] for i in idx]
            labels = [labels[i] for i in idx] if labels else None
        self.scene_idx = idx
        self.scene = rd.Scene(xyz, colors, radii, pairs, cell, polys, labels, axes, names)
        self.scene.hidden_bonds = hidden
        if render:
            self.request_render(fast=fast)

    def slice_normal(self):
        M = self.m
        txt = M["slice_plane"].get()
        try:
            hkl = builder.parse_hkl(M["slice_hkl"].get() if txt.startswith("custom") else txt)
        except builder.BuildError:
            return None
        return self.plane_normal(hkl)

    def slice_mask(self, c):
        """Which atoms stay visible with the slice; None = all."""
        M = self.m
        if not M["slice_on"].get() or c is None:
            return None
        n = self.slice_normal()
        if n is None:
            return None
        try:
            pos, t = float(M["slice_pos"].get()), float(M["slice_t"].get())
        except (tk.TclError, ValueError):
            return None
        d = c.xyz @ n
        if M["slice_mode"].get() == "slab":
            vis = np.abs(d - pos) <= max(t, 0.1) / 2
        else:
            vis = d <= pos + 1e-3
        if not vis.any():
            return None
        return vis

    def on_slice(self):
        self.selection = []
        self.refresh_scene()
        if self.m["slice_on"].get():
            n = int(len(self.scene_idx))
            self.status.set("Slice: showing %d of %d atoms (the saved model is unchanged)."
                            % (n, len(self.cluster.els) if self.cluster else 0))

    def look_at_slice(self):
        n = self.slice_normal()
        if n is None:
            return
        if not self.m["slice_on"].get():
            self.m["slice_on"].set(True)
            self.on_slice()
        self._face(n)

    def slice_at_selected(self):
        if not self.selection or self.cluster is None:
            self.status.set("Click an atom first.")
            return
        n = self.slice_normal()
        if n is None:
            return
        self.m["slice_pos"].set(round(float(self.cluster.xyz[self.selection[-1]] @ n), 2))
        self.m["slice_on"].set(True)
        self.on_slice()

    def polyhedra(self, c):
        """Faces [(atom indices, centre index)] and the bonds hidden inside them; cached."""
        try:
            pmin = max(3, min(12, int(self.v_polymin.get())))
        except (tk.TclError, ValueError):
            pmin = 4
        key = (id(c), len(c.els), tuple(sorted(self.poly_els)), pmin)
        if self._poly_cache and self._poly_cache[0] == key:
            return self._poly_cache[1], self._poly_cache[2]
        n = len(c.els)
        nbrs = [[] for _ in range(n)]
        pair_of = {}
        for k, (i, j) in enumerate(c.pairs):
            nbrs[i].append(j)
            nbrs[j].append(i)
            pair_of.setdefault(i, []).append(k)
            pair_of.setdefault(j, []).append(k)
        faces, hidden = [], set()
        env_cache = {}                                      # polyhedra of identical surroundings are worked out once
        for k, (i, j) in enumerate(c.pairs):                # bonds between atoms without polyhedra
            if c.els[i] not in self.poly_els and c.els[j] not in self.poly_els:
                hidden.add(k)
        for i in range(n):
            if c.els[i] not in self.poly_els or not pmin <= len(nbrs[i]) <= 14:
                continue
            idx = list(nbrs[i])
            if len(idx) == 3:
                idx.append(i)                               # 3 ligands: close the shape with the centre atom
            rel = np.round(c.xyz[idx] - c.xyz[i], 2)
            order = np.lexsort(rel.T[::-1])                 # same surroundings -> same key, whatever the order
            idx = [idx[q] for q in order]
            key_env = rel[order].tobytes()
            got = env_cache.get(key_env)
            if got is None:
                pts = c.xyz[idx]
                got = [] if np.linalg.matrix_rank(pts - pts.mean(0), tol=0.05) < 3 else rd.polyhedron_faces(pts)
                env_cache[key_env] = got
            if not got:
                continue
            for f in got:
                faces.append(([idx[q] for q in f], i))
            hidden.update(pair_of.get(i, []))
        self._poly_cache = (key, faces, hidden)
        return faces, hidden

    # ------------------------------------------------------------ drawing
    def request_render(self, fast=False):
        self._fast = fast
        if self._render_job is None:
            self._render_job = self.root.after_idle(self._render)

    def _render(self):
        self._render_job = None
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        if w < 20 or h < 20:
            return
        self.canvas.delete("all")
        if self.scene is None:
            return
        o = dict(self.opts, px=1.0)
        img = rd.render(self.scene, self.R, self.zoom, self.pan, (w, h), o, bg=tuple(self.opts["bg"]),
                        fast=self._fast and len(self.scene.xyz) > 1500, selection=self._scene_selection())
        self._photo = ImageTk.PhotoImage(img)
        self.canvas.create_image(0, 0, anchor="nw", image=self._photo)
        az, el, ro = rd.view_angles(self.R)
        try:
            focus = self.root.focus_get()
        except KeyError:
            focus = None
        if focus not in self.angle_entries:
            for var, val in ((self.v_az, az), (self.v_el, el), (self.v_ro, ro)):
                var.set("%.0f" % (round(val) + 0.0))

    def _scene_selection(self):
        pos = {int(i): k for k, i in enumerate(self.scene_idx)}
        return [pos[i] for i in self.selection if i in pos]

    def _settle(self):
        """Full-quality redraw shortly after the last quick one."""
        if getattr(self, "_settle_job", None):
            self.root.after_cancel(self._settle_job)
        self._settle_job = self.root.after(180, lambda: self.request_render(False))

    def fit(self, render=True):
        if self.scene is None:
            return
        w, h = max(self.canvas.winfo_width(), 200), max(self.canvas.winfo_height(), 200)
        sc = self.scene
        if len(sc.xyz) == 0:
            return
        # Frame what is visible in the current orientation (atoms, cell edges), with a margin.
        P = sc.xyz @ self.R.T
        r = sc.radii if len(sc.radii) else np.zeros(len(P))
        lo = np.min(P[:, :2] - r[:, None], axis=0)
        hi = np.max(P[:, :2] + r[:, None], axis=0)
        if len(sc.cell_lines):
            C = sc.cell_lines.reshape(-1, 3) @ self.R.T
            lo, hi = np.minimum(lo, C[:, :2].min(0)), np.maximum(hi, C[:, :2].max(0))
        span = np.maximum(hi - lo, 1.0)
        self.zoom = min(0.86 * w / span[0], 0.86 * h / span[1], 2000.0)
        mid = (lo + hi) / 2
        self.pan = [float(-mid[0] * self.zoom), float(mid[1] * self.zoom)]
        if render:
            self.request_render()

    def reset_view(self):
        self.R = rd.view_matrix(35, 15)
        self.fit()

    def apply_angles(self):
        try:
            az, el, ro = float(self.v_az.get()), float(self.v_el.get()), float(self.v_ro.get() or 0)
        except ValueError:
            self.status.set("AZIM, ELEV and ROLL must be numbers (degrees).")
            return
        self.R = rd.view_matrix(az, max(-90, min(90, el)), ro)
        self.canvas.focus_set()
        self.request_render()

    def view_along(self, name):
        if self.struct is not None and self._last_sig is not None:
            L = self.lat_struct().lattice
        else:
            L = np.eye(3)
        inv = np.linalg.inv(L)
        if name in ("a", "b", "c"):
            d = L["abc".index(name)]
        elif name == "111":
            d = L.sum(0)
        else:
            d = inv[:, "abc".index(name[0])]
        up = L[2] if name not in ("c", "c*") else L[1]
        self.R = rd.look_along(self.M @ d, self.M @ up)
        self.request_render()

    def _face(self, n):
        """Turn the view so that the direction n (model coordinates) points at the viewer."""
        L = self.lat_struct().lattice if (self.struct is not None and self._base_from_struct) else np.eye(3)
        up = L[2] if abs(L[2] @ n) < 0.95 * np.linalg.norm(L[2]) else L[1]
        self.R = rd.look_along(self.M @ n, self.M @ up)
        self.request_render()

    def view_plane(self, text):
        try:
            hkl = builder.parse_hkl(text)
        except builder.BuildError as err:
            self.status.set(str(err))
            return
        self._face(self.plane_normal(hkl))
        self.status.set("Looking straight at the (%s) plane." % builder.hkl_label(hkl))

    def _view_choices(self):
        own = [v for v in self.settings.get("custom_views", []) if v not in VIEW_CHOICES]
        return VIEW_CHOICES + own

    def view_choice(self):
        """The View along box: [u v w] = a direction, (h k l) or plain numbers = a plane."""
        text = self.v_vhkl.get().strip()
        if not text:
            return
        try:
            nums = builder.parse_hkl(text)
        except builder.BuildError as err:
            self.status.set(str(err))
            return
        is_dir = text.startswith("[")
        label = ("[%s]" if is_dir else "(%s)") % builder.hkl_label(nums)
        if is_dir:
            L = self.lat_struct().lattice if (self.struct is not None and self._base_from_struct) else np.eye(3)
            d = np.asarray(nums, float) @ L
            self._face(d / np.linalg.norm(d))
            self.status.set("Looking along the [%s] direction." % builder.hkl_label(nums))
        else:
            self._face(self.plane_normal(nums))
            self.status.set("Looking straight at the (%s) plane." % builder.hkl_label(nums))
        self.v_vhkl.set(label)
        if label not in self._view_choices():
            own = [label] + [v for v in self.settings.get("custom_views", []) if v != label]
            self.settings["custom_views"] = own[:8]
            self.cb_view.config(values=self._view_choices())
        self.canvas.focus_set()

    def ask_view_plane(self):
        from tkinter import simpledialog
        t = simpledialog.askstring("Face a plane", "Plane h k l (for example 1 1 0 or 2 -1 0):",
                                   initialvalue="1 1 0", parent=self.root)
        if t:
            self.v_vhkl.set(t if t.strip().startswith(("(", "[")) else "(%s)" % t.strip())
            self.view_choice()

    def rotate_screen(self, dx, dy):
        self.R = rd.rot_axis((0, 1, 0), dx) @ rd.rot_axis((1, 0, 0), dy) @ self.R
        self.request_render(fast=True)
        self._settle()

    def roll_by(self, deg):
        self.R = rd.rot_axis((0, 0, 1), deg) @ self.R
        self.request_render(fast=True)
        self._settle()

    def zoom_by(self, f):
        self.zoom = min(max(self.zoom * f, 1.0), 2000.0)
        self.request_render(fast=True)
        self._settle()

    # ---- mouse
    def on_press(self, e):
        self.canvas.focus_set()
        self._drag = [e.x, e.y, False]

    def _moved(self, e):
        if self._drag is None:
            self._drag = [e.x, e.y, True]
        dx, dy = e.x - self._drag[0], e.y - self._drag[1]
        if not self._drag[2] and abs(dx) + abs(dy) < 4:
            return None
        self._drag = [e.x, e.y, True]
        return dx, dy

    def on_drag(self, e):
        d = self._moved(e)
        if d:
            self.R = rd.rot_axis((0, 1, 0), d[0] * 0.45) @ rd.rot_axis((1, 0, 0), d[1] * 0.45) @ self.R
            self.request_render(fast=True)

    def on_roll(self, e):
        d = self._moved(e)
        if d:
            self.R = rd.rot_axis((0, 0, 1), -d[0] * 0.45) @ self.R
            self.request_render(fast=True)

    def on_pan(self, e):
        d = self._moved(e)
        if d:
            self.pan[0] += d[0]
            self.pan[1] += d[1]
            self.request_render(fast=True)

    def on_release(self, e):
        if self._box:
            return self.on_box_end(e)
        drag, self._drag = self._drag, None
        if drag and not drag[2] and e.num == 1:
            self.pick(e.x, e.y, add=bool(getattr(e, "state", 0) & 0x0001))
        self.request_render(False)

    # ---- box selection (Ctrl / Cmd + drag)
    def on_box_start(self, e):
        self.canvas.focus_set()
        self._box = [e.x, e.y, e.x, e.y]
        self._box_id = self.canvas.create_rectangle(e.x, e.y, e.x, e.y, outline="#e600a0", dash=(4, 2), width=2)
        return "break"

    def on_box_move(self, e):
        if self._box:
            self._box[2:] = [e.x, e.y]
            self.canvas.coords(self._box_id, *self._box)
        return "break"

    def on_box_end(self, e):
        if not self._box or self.scene is None:
            return "break"
        x0, y0, x1, y1 = self._box
        self._box = None
        self.canvas.delete(self._box_id)
        x0, x1 = sorted((x0, x1))
        y0, y1 = sorted((y0, y1))
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        sx, sy, _sz, _sf = rd.project(self.scene, self.R, self.zoom, self.pan, (w, h), self.opts["persp"])
        inside = np.where((sx >= x0) & (sx <= x1) & (sy >= y0) & (sy <= y1))[0]
        cur = set(self.selection)
        for k in inside:
            i = int(self.scene_idx[k])
            if i not in cur:
                self.selection.append(i)
                cur.add(i)
        self.show_measure()
        self.request_render()
        return "break"

    def on_wheel(self, e):
        self.zoom_by(1.1 if e.delta > 0 else 1 / 1.1)

    # ---- measuring
    def pick(self, x, y, add=False):
        s = self.scene
        if s is None:
            return
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        sx, sy, sz, sf = rd.project(s, self.R, self.zoom, self.pan, (w, h), self.opts["persp"])
        r = np.maximum(s.radii * self.zoom * sf, 5)
        hit = np.where((sx - x) ** 2 + (sy - y) ** 2 <= r ** 2)[0]
        if not len(hit):
            if not add:
                self.clear_selection()
            return
        i = int(self.scene_idx[int(hit[np.argmax(sz[hit])])])
        if i in self.selection:
            self.selection.remove(i)
        else:
            if len(self.selection) >= 4 and not add:
                self.selection = []
            self.selection.append(i)
        self.show_measure()
        self.request_render()

    def clear_selection(self):
        self.selection = []
        self.measure.set(HINT)
        self.request_render()

    def show_measure(self):
        c, s = self.cluster, self.selection
        if not s:
            return self.clear_selection()
        if len(s) > 4:
            self.measure.set("%d atoms selected. Press Delete to remove them, Esc to clear." % len(s))
            return
        P = c.xyz[s]
        name = lambda i: ("%s%d" % (c.els[i], i + 1)) if c.real[i] else ("%s (outside the cell)" % c.els[i])
        if len(s) == 1:
            i = s[0]
            p = c.xyz[i]
            txt = "%s   x y z = %.3f %.3f %.3f Å   bonds: %d   from centre: %.2f Å" % (
                name(i), p[0], p[1], p[2], int(c.coord[i]) if len(c.coord) else 0, np.linalg.norm(p))
        elif len(s) == 2:
            txt = "Distance %s–%s = %.3f Å" % (name(s[0]), name(s[1]), np.linalg.norm(P[0] - P[1]))
        elif len(s) == 3:
            u, v = P[0] - P[1], P[2] - P[1]
            ang = math.degrees(math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
            txt = "Angle %s–%s–%s = %.2f°" % (name(s[0]), name(s[1]), name(s[2]), ang)
        else:
            b1, b2, b3 = P[1] - P[0], P[2] - P[1], P[3] - P[2]
            n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
            m = np.cross(n1, b2 / max(np.linalg.norm(b2), 1e-9))
            ang = math.degrees(math.atan2(m @ n2, n1 @ n2))
            txt = "Torsion %s = %.2f°" % ("–".join(name(i) for i in s), ang)
        self.measure.set(txt)

    def copy_angles(self):
        az, el, ro = rd.view_angles(self.R)
        text = "AZIM, ELEV = %.0f, %.0f" % (az, el) + ("   # ROLL = %.0f" % ro if abs(ro) > 0.5 else "")
        self._copy(text)
        self.status.set("Copied: " + text)

    def copy_summary(self):
        if self.cluster:
            self._copy(self.model_info.get("1.0", "end").strip())
            self.status.set("Model summary copied.")

    def _copy(self, text):
        self.root.clipboard_clear()
        self.root.clipboard_append(text)

    # ------------------------------------------------------------ saving
    def save_xyz(self):
        c = self.cluster
        if c is None:
            return
        path = filedialog.asksaveasfilename(parent=self.root, title="Save the model as an XYZ file",
                                            initialdir=self._dir("xyz_dir"), initialfile=c.filename(),
                                            defaultextension=".xyz", filetypes=[("XYZ files", "*.xyz")])
        if not path:
            return
        try:
            c.write_xyz(path)
        except OSError as err:
            messagebox.showerror("Could not save", str(err), parent=self.root)
            return
        self.settings["xyz_dir"] = os.path.dirname(path)
        self.status.set("Saved %s" % path)

    def save_image(self, transparent):
        if self.scene is None:
            return
        dlg = ImageDialog(self.root, transparent, self.settings.get("img_px", 3600))
        if dlg.result is None:
            return
        px, transparent, crop = dlg.result
        self.settings["img_px"] = px
        name = os.path.splitext(self.cluster.filename())[0].replace(".", "p") + ".png"
        path = filedialog.asksaveasfilename(parent=self.root, title="Save the picture", initialdir=self._dir("img_dir"),
                                            initialfile=name, defaultextension=".png",
                                            filetypes=[("PNG image", "*.png")])
        if not path:
            return
        self.root.config(cursor="watch")
        self.status.set("Drawing the picture…")
        self.root.update_idletasks()
        try:
            img = self.picture(px, transparent, crop)
            img.save(path, dpi=(600, 600))
        except Exception as err:
            messagebox.showerror("Could not save", str(err), parent=self.root)
            return
        finally:
            self.root.config(cursor="")
        self.settings["img_dir"] = os.path.dirname(path)
        self.status.set("Saved %s   (%d × %d pixels)" % (path, img.width, img.height))

    def picture(self, px, transparent, crop=True):
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        k = px / float(max(w, h))
        size = (max(int(round(w * k)), 8), max(int(round(h * k)), 8))
        o = dict(self.opts, px=max(k, 1.0))
        bg = tuple(self.opts["bg"])
        img = rd.render_image(self.scene, self.R, self.zoom * k, (self.pan[0] * k, self.pan[1] * k), size, o,
                              bg=bg, ss=2 if px <= 4000 else 1, transparent=transparent)
        if crop:
            if transparent:
                box = img.getchannel("A").getbbox()
            else:
                diff = np.abs(np.asarray(img, int) - np.array(bg)).sum(2) > 6
                ys, xs = np.where(diff)
                box = (xs.min(), ys.min(), xs.max() + 1, ys.max() + 1) if len(xs) else None
            if box:
                m = int(0.012 * px) + 2
                box = (max(box[0] - m, 0), max(box[1] - m, 0), min(box[2] + m, img.width), min(box[3] + m, img.height))
                img = img.crop(box)
        return img

    # ------------------------------------------------------------ series
    def show_series(self):
        self.nb.select(self._series_scroll)

    def series_jobs(self):
        S, s = self.s, self.struct
        jobs = []
        if s is None:
            return jobs
        if S["tet"].get() and s.zincblende():
            terms = s.elements if S["both"].get() else [self.v["term"].get() or s.elements[0]]
            jobs += series.tetra_series(s, S["n1"].get(), S["n2"].get(), S["tmax"].get(), S["emax"].get(),
                                        terms, S["unequal"].get(), int(self.v["minnb"].get()[0]))
        if S["sph"].get():
            centres = range(len(s.sites)) if S["allc"].get() else (0,)
            jobs += series.sphere_series(float(S["d1"].get()), float(S["d2"].get()), float(S["dd"].get()),
                                         centres, int(self.v["prune"].get()))
        if S["more"].get():
            key = [k for k, n in SHAPES if n == S["mshape"].get()][0]
            base = self.params(key, modify=False)[1]
            ranges = []
            for k in range(2):
                if k == 1 and not S["vary2_on"].get():
                    break
                lab = S["vary%d" % k].get()
                opts = series.VARY.get(key, [])
                par = [o for o in opts if o[1] == lab]
                if par:
                    ranges.append((par[0], float(S["from%d" % k].get()), float(S["to%d" % k].get()),
                                   float(S["step%d" % k].get())))
            jobs += series.vary_series(key, base, ranges)
        if S["mod"].get():
            extra = self.modify_params()
            jobs = [(k, dict(p, **extra)) for k, p in jobs]
        return jobs

    def on_series_shape(self):
        key = [k for k, n in SHAPES if n == self.s["mshape"].get()][0]
        opts = series.VARY.get(key, [])
        for k, (cbv, _w) in enumerate(self.series_vary):
            cbv.config(values=[o[1] for o in opts])
            pick = opts[min(k, len(opts) - 1)] if opts else None
            if pick:
                self.s["vary%d" % k].set(pick[1])
                self.on_series_param(k, count=False)
        self.s["vary2_on"].set(False) if len(opts) < 2 else None
        self.count_series()

    def on_series_param(self, k, count=True):
        key = [kk for kk, n in SHAPES if n == self.s["mshape"].get()][0]
        par = [o for o in series.VARY.get(key, []) if o[1] == self.s["vary%d" % k].get()]
        if par:
            _key, _lab, lo, hi, step, _int = par[0]
            self.s["from%d" % k].set(lo)
            self.s["to%d" % k].set(hi)
            self.s["step%d" % k].set(step)
        if count:
            self.count_series()

    def count_series(self):
        try:
            n = len(self.series_jobs())
        except (tk.TclError, ValueError):
            return
        note = ""
        if self.struct is not None and not self.struct.zincblende() and self.s["tet"].get():
            note = "  (no tetrahedra: not zinc blende)"
        self.series_count.config(text="%d models with these settings%s" % (n, note))

    def run_series(self, original=False):
        if self.struct is None or self._busy:
            return
        try:
            if original:
                if not self.struct.zincblende():
                    messagebox.showinfo("Series", "The original set needs a zinc blende structure.", parent=self.root)
                    return
                jobs = series.original_set(self.struct)
            else:
                jobs = self.series_jobs()
        except (tk.TclError, ValueError):
            messagebox.showinfo("Series", "Please complete the numbers first.", parent=self.root)
            return
        if not jobs:
            messagebox.showinfo("Series", "Nothing to write with these settings.", parent=self.root)
            return
        if len(jobs) > 400 and not messagebox.askyesno("Series", "This will build %d models, which can take a "
                                                       "few minutes. Continue?" % len(jobs), parent=self.root):
            return
        out = filedialog.askdirectory(parent=self.root, title="Folder for the XYZ files (for example 'models')",
                                      initialdir=self._dir("series_dir"))
        if not out:
            return
        self.settings["series_dir"] = out
        self._busy = True
        self.series_bar.config(maximum=len(jobs), value=0)
        self._set_text(self.series_log, "Working…")

        def progress(k, n):
            self.series_bar.config(value=k)
            if k % 3 == 0:
                self.root.update()

        try:
            st = self.build_struct() if self.s["mod"].get() else self.struct
            rows, skipped = series.write_series(st, jobs, out, progress, table_maker=self.make_table,
                                                shell_struct=self.shell_struct(), rod_struct=self.rod_struct())
        except Exception as err:
            messagebox.showerror("Series", "Stopped: %s" % err, parent=self.root)
            self._busy = False
            return
        self._busy = False
        lines = ["%d files written to\n%s\n" % (len(rows), out)]
        lines += ["%-34s %5d atoms" % (r[0][:-4], r[2]) for r in rows]
        if skipped:
            lines.append("\nLeft out (%d):" % len(skipped))
            lines += ["%s\n   %s" % s for s in skipped]
        self._set_text(self.series_log, "\n".join(lines))
        self.status.set("%d XYZ files and models_summary.csv written to %s" % (len(rows), out))

    # ------------------------------------------------------------ bond table, structure editor
    def open_bond_table(self):
        from .editor import BondTableDialog
        if self.struct is None:
            return
        els = list(dict.fromkeys(self.struct.elements + (self.cluster.elements if self.cluster else [])))
        ox = dict(self.struct.oxidation)
        sh = self.shell_struct()
        if sh is not None:
            ox = dict(sh.oxidation, **ox)
        self.table.set_context(els, ox)

        def applied():
            self._last_sig = None
            self._poly_cache = None
            self._show_struct_info()
            self.build_now()
            self._save_settings()
        BondTableDialog(self.root, self.table, els, applied)

    def edit_structure(self):
        from .editor import StructureEditor
        if self.struct is None:
            return

        StructureEditor(self.root, self.struct, self._dir("cif_dir"), self._open_new_cif)

    def _open_new_cif(self, path):
        """Adds a CIF file just written by the app to the list and opens it."""
        self.struct_files = [(n, q) for n, q in self.struct_files if q != path]
        self.struct_files.append((self.struct_label(path, True), path))
        self._sort_structs()
        self._fill_struct_list()
        self._fill_modify_lists()
        rec = [q for q in self.settings.get("recent_cifs", []) if q != path]
        self.settings["recent_cifs"] = ([path] + rec)[:8]
        self.settings["cif_dir"] = os.path.dirname(path)
        self.select_struct([q for _n, q in self.struct_files].index(path))
        self.nb.select(self.tab_struct)
        self.status.set("Saved and opened %s" % path)

    def new_from_prototype(self):
        from .prototypes import PrototypeDialog
        PrototypeDialog(self.root, self._dir("cif_dir"), self._open_new_cif)

    # ------------------------------------------------------------ export, animation, sessions
    def export_model(self):
        c = self.cluster
        if c is None:
            return
        types = [(n, "*" + e) for n, e in export.FORMATS]
        path = filedialog.asksaveasfilename(parent=self.root, title="Export the model",
                                            initialdir=self._dir("xyz_dir"),
                                            initialfile=os.path.splitext(c.filename())[0] + ".pdb",
                                            filetypes=types)
        if not path:
            return
        if os.path.splitext(path)[1].lower() not in [e for _n, e in export.FORMATS]:
            path += ".pdb"
        q = self.formal_charge(c)
        try:
            export.write(c, path, charge=q or 0)
        except Exception as err:
            messagebox.showerror("Could not export", str(err), parent=self.root)
            return
        self.settings["xyz_dir"] = os.path.dirname(path)
        msg = "Exported %s" % path
        if os.path.splitext(path)[1].lower() in (".gjf", ".inp", ".cp2k"):
            msg += "  (charge %+d from the formal oxidation states; method and basis are placeholders)" % (q or 0)
        self.status.set(msg)

    def formal_charge(self, c):
        """Net formal charge of the model, or None when the oxidation states are unknown."""
        ox, _src = self.model_oxidation()
        els = c.real_els
        if not ox or any(e not in ox for e in set(els)):
            return None
        return int(round(sum(ox[e] for e in els)))

    def save_svg(self):
        if self.scene is None:
            return
        dlg = ImageDialog(self.root, False, 0, vector=True)
        if dlg.result is None:
            return
        _px, transparent, trim = dlg.result
        name = os.path.splitext(self.cluster.filename())[0].replace(".", "p") + ".svg"
        path = filedialog.asksaveasfilename(parent=self.root, title="Save a vector image",
                                            initialdir=self._dir("img_dir"), initialfile=name,
                                            defaultextension=".svg", filetypes=[("SVG vector image", "*.svg")])
        if not path:
            return
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        try:
            svg = rd.render_svg(self.scene, self.R, self.zoom, self.pan, (w, h), self.opts,
                                bg=tuple(self.opts["bg"]), transparent=transparent, trim=trim)
            Path(path).write_text(svg, encoding="utf-8")
        except Exception as err:
            messagebox.showerror("Could not save", str(err), parent=self.root)
            return
        self.settings["img_dir"] = os.path.dirname(path)
        self.status.set("Saved %s (vector image)" % path)

    def save_gif(self):
        if self.scene is None:
            return
        g = dict(GIF_DEFAULTS, **self.settings.get("gif", {}))
        dlg = GifDialog(self.root, g)
        if dlg.result is None:
            return
        g = dlg.result
        self.settings["gif"] = g
        name = os.path.splitext(self.cluster.filename())[0].replace(".", "p") + ".gif"
        path = filedialog.asksaveasfilename(parent=self.root, title="Save a rotating animation",
                                            initialdir=self._dir("img_dir"), initialfile=name,
                                            defaultextension=".gif", filetypes=[("GIF animation", "*.gif")])
        if not path:
            return
        self.root.config(cursor="watch")
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        k = float(g["size"]) / max(w, h)
        size = (max(int(w * k), 16), max(int(h * k), 16))
        n = int(g["frames"])
        step = 360.0 / n * (-1 if g["reverse"] else 1)
        axis = (0, 1, 0) if g["axis"] == "vertical" else (1, 0, 0)
        delay = max(int(round(100.0 * float(g["seconds"]) / n)) * 10, 20)   # GIF stores 1/100 s steps
        frames = []
        try:
            for f in range(n):
                self.status.set("Drawing frame %d of %d…" % (f + 1, n))
                self.root.update_idletasks()
                R = rd.rot_axis(axis, f * step) @ self.R
                img = rd.render_image(self.scene, R, self.zoom * k, (self.pan[0] * k, self.pan[1] * k), size,
                                      dict(self.opts, px=max(k, 1.0)), bg=tuple(self.opts["bg"]), ss=2)
                frames.append(img.convert("P", palette=Image.ADAPTIVE, colors=255))
            frames[0].save(path, save_all=True, append_images=frames[1:], duration=delay, loop=0,
                           optimize=False, disposal=1)
        except Exception as err:
            messagebox.showerror("Could not save", str(err), parent=self.root)
            return
        finally:
            self.root.config(cursor="")
        self.settings["img_dir"] = os.path.dirname(path)
        self.status.set("Saved %s (%d frames, one turn in %.1f s)" % (path, n, n * delay / 1000.0))

    def _var_values(self, d):
        out = {}
        for k, v in d.items():
            try:
                out[k] = [x.get() for x in v] if isinstance(v, list) else v.get()
            except tk.TclError:
                pass
        return out

    def _set_vars(self, d, values):
        for k, v in values.items():
            if k not in d:
                continue
            try:
                if isinstance(d[k], list):
                    for var, x in zip(d[k], v):
                        var.set(x)
                else:
                    d[k].set(v)
            except tk.TclError:
                pass

    def save_session(self):
        if self.struct is None:
            return
        path = filedialog.asksaveasfilename(parent=self.root, title="Save the session",
                                            initialdir=self._dir("session_dir"), initialfile="session.ncb",
                                            defaultextension=".ncb", filetypes=[("Nanocrystal Builder session", "*.ncb")])
        if not path:
            return
        cur = self.struct_list.curselection()
        data = {"app": APP_NAME, "version": __version__,
                "structure": self.struct_files[cur[0]][1] if cur else self.struct.source,
                "shape": self.shape_key(), "shape_vars": self._var_values(self.v),
                "facets": self.facet_text.get("1.0", "end"), "wulff": self.wulff_text.get("1.0", "end"), "modify": self._var_values(self.m),
                "series": self._var_values(self.s), "opts": self.opts,
                "elements": {e: [list(c), r] for e, (c, r) in self.el_style.items()},
                "poly_els": sorted(self.poly_els), "apex": self.v_apex.get(),
                "bond_table": self.table.to_json(), "edits": self.edits,
                "view": {"R": self.R.tolist(), "zoom": self.zoom, "pan": list(self.pan)}}
        try:
            Path(path).write_text(json.dumps(data, indent=1), encoding="utf-8")
        except OSError as err:
            messagebox.showerror("Could not save", str(err), parent=self.root)
            return
        self.settings["session_dir"] = os.path.dirname(path)
        self.status.set("Session saved: %s" % path)

    def open_session(self):
        path = filedialog.askopenfilename(parent=self.root, title="Open a session", initialdir=self._dir("session_dir"),
                                          filetypes=[("Nanocrystal Builder session", "*.ncb"), ("All files", "*.*")])
        if not path:
            return
        try:
            d = json.loads(Path(path).read_text(encoding="utf-8"))
            sp = d["structure"]
        except Exception as err:
            messagebox.showerror("Cannot open the session", str(err), parent=self.root)
            return
        if not os.path.isfile(sp):
            alt = STRUCT_DIR / Path(sp).name
            if alt.exists():
                sp = str(alt)
            else:
                messagebox.showerror("Cannot open the session", "The structure file is missing:\n%s" % sp,
                                     parent=self.root)
                return
        paths = [q for _n, q in self.struct_files]
        if sp not in paths:
            self.struct_files.append((self.struct_label(sp, True), sp))
            self._sort_structs()
            self._fill_struct_list()
            self._fill_modify_lists()
            paths = [q for _n, q in self.struct_files]
        self.settings["session_dir"] = os.path.dirname(path)
        self.table = BondTable(d.get("bond_table"))
        if not self.select_struct(paths.index(sp)):
            return
        for e, (col, rad) in d.get("elements", {}).items():
            self.el_style[e] = [tuple(col), float(rad)]
        self.opts.update({k: v for k, v in d.get("opts", {}).items() if k in DEFAULTS})
        self._set_vars(self.v, d.get("shape_vars", {}))
        self._set_vars(self.m, d.get("modify", {}))
        self._set_vars(self.s, d.get("series", {}))
        self.facet_text.delete("1.0", "end")
        self.facet_text.insert("1.0", d.get("facets", "").rstrip("\n") + "\n")
        if d.get("wulff"):
            self.wulff_text.delete("1.0", "end")
            self.wulff_text.insert("1.0", d["wulff"].rstrip("\n") + "\n")
        self.v_shape.set(dict(SHAPES).get(d.get("shape"), SHAPES[0][1]))
        self.on_shape()
        self.poly_els = set(d.get("poly_els", []))
        self.v_apex.set(d.get("apex", self.v_apex.get()))
        self.v_style.set(self.opts["style"])
        for k, var in self.dv.items():
            var.set(self.opts[k])
        for k, var in self.dc.items():
            var.set(self.opts[k])
        self.v_bondcol.set(self.opts["bond_color"])
        self.v_labels.set(self.opts["labels"])
        self.v_polymin.set(self.opts.get("poly_min", 4))
        self.bg_btn.config(bg=hexcol(self.opts["bg"]))
        self.canvas.config(bg=hexcol(self.opts["bg"]))
        self._last_sig = None
        self.edits = list(d.get("edits", []))
        self.build_now()
        self._fill_elements()
        self.on_apex(render=False)
        self.on_display()
        v = d.get("view")
        if v:
            self.R, self.zoom, self.pan = np.array(v["R"]), float(v["zoom"]), list(v["pan"])
        self.count_series()
        self.request_render()
        self.status.set("Session opened: %s" % path)

    # ------------------------------------------------------------ other windows
    def show_pairs(self):
        self.show_scattering()

    def show_scattering(self):
        if self.cluster is None:
            return
        w = getattr(self, "scatter_window", None)
        if w is not None and w.winfo_exists():
            w.lift()
            w.use_current_model()
            return
        from .scatter_window import ScatterWindow
        self.scatter_window = ScatterWindow(self)

    def show_analysis(self):
        if self.cluster is None:
            return
        from . import analysis
        c = self.cluster
        st = self.lat_struct() if self._base_from_struct else None
        table = self._base_table if self._base_from_struct else None
        try:
            text, rows = analysis.analyse(c, st, table, self.formal_charge(c) if st is not None else None)
        except Exception as err:
            messagebox.showerror("Analyse model", str(err), parent=self.root)
            return
        top = tk.Toplevel(self.root)
        top.title("Analyse Model — %s" % c.filename())
        top.geometry("720x560")
        tx = tk.Text(top, wrap="none", font=("TkFixedFont", 10))
        sb = ttk.Scrollbar(top, orient="vertical", command=tx.yview)
        tx.config(yscrollcommand=sb.set)
        bt = ttk.Frame(top, padding=6)
        bt.pack(side="bottom", fill="x")
        sb.pack(side="right", fill="y")
        tx.pack(fill="both", expand=True)
        tx.insert("1.0", text)
        tx.config(state="disabled")

        def save_csv():
            import csv
            path = filedialog.asksaveasfilename(parent=top, title="Save the atom table", initialdir=self._dir("xyz_dir"),
                                                initialfile=os.path.splitext(c.filename())[0] + "_atoms.csv",
                                                defaultextension=".csv", filetypes=[("CSV", "*.csv")])
            if path:
                with open(path, "w", newline="", encoding="utf-8") as f:
                    csv.writer(f).writerows(rows)
                self.status.set("Saved %s" % path)

        ttk.Button(bt, text="Copy Report", command=lambda: self.copy_text(text)).pack(side="left")
        ttk.Button(bt, text="Save Atom Table (CSV)…", command=save_csv).pack(side="left", padx=6)
        ttk.Button(bt, text="Close", command=top.destroy).pack(side="right")
        self.analysis_window = top

    def make_shortcut(self):
        from . import shortcuts
        try:
            where = shortcuts.create_shortcut()
        except Exception as err:
            messagebox.showerror("Desktop shortcut", "The shortcut could not be created.\n\n%s\n\n"
                                 "See Help > Troubleshooting." % err, parent=self.root)
            return
        messagebox.showinfo("Desktop shortcut", "A shortcut for %s was created %s." % (APP_NAME, where),
                            parent=self.root)

    def open_help(self, page=0):
        from .help_window import HelpWindow
        HelpWindow.show(self.root, page)

    def open_packages(self):
        from .help_window import PackagesWindow
        PackagesWindow(self.root)

    def show_about(self):
        from .help_window import AboutWindow
        AboutWindow(self.root, lambda: self.open_help_title("Privacy & Safety"))

    def open_help_title(self, title):
        from .manual import PAGES
        self.open_help([t for t, _ in PAGES].index(title))

    def _set_text(self, widget, text):
        widget.config(state="normal")
        widget.delete("1.0", "end")
        widget.insert("1.0", text)
        if widget is not self.series_log:
            widget.config(state="disabled")

    def on_close(self):
        self._save_settings()
        if sys.platform.startswith("win"):
            winshell.clear_window_identity(self._taskbar_hwnd())
        self.root.destroy()


class ImageDialog(tk.Toplevel):
    def __init__(self, parent, transparent, px, vector=False):
        super().__init__(parent)
        self.title("Save vector image" if vector else "Save image")
        self.resizable(False, False)
        self.result = None
        f = ttk.Frame(self, padding=14)
        f.pack()
        self.px = tk.StringVar(value=str(px or 0))
        if vector:
            ttk.Label(f, text="An SVG image stays sharp at any size. Atoms, bonds, polyhedra and labels are\n"
                              "separate shapes you can edit in Inkscape, Illustrator or PowerPoint.",
                      foreground="#555").grid(row=0, column=0, columnspan=3, sticky="w", pady=(0, 8))
        else:
            ttk.Label(f, text="Longest side of the picture").grid(row=0, column=0, sticky="w")
            ttk.Combobox(f, textvariable=self.px, width=8, values=["1200", "2400", "3600", "4800", "6000"]).grid(
                row=0, column=1, padx=6, sticky="w")
            ttk.Label(f, text="pixels").grid(row=0, column=2, sticky="w")
            ttk.Label(f, text="3600 pixels = 6 inches at 600 dpi, as in the original draw_cluster.py.",
                      foreground="#555").grid(row=1, column=0, columnspan=3, sticky="w", pady=(2, 8))

        self.tr = tk.BooleanVar(value=transparent)
        ttk.Checkbutton(f, text="Transparent background", variable=self.tr).grid(row=2, column=0, columnspan=3, sticky="w")
        self.crop = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Trim empty space around the model", variable=self.crop).grid(
            row=3, column=0, columnspan=3, sticky="w")
        b = ttk.Frame(f)
        b.grid(row=4, column=0, columnspan=3, sticky="e", pady=(12, 0))
        ttk.Button(b, text="Cancel", command=self.destroy).pack(side="right", padx=4)
        ttk.Button(b, text="Choose File…", command=self.ok).pack(side="right")
        self.bind("<Return>", lambda e: self.ok())
        self.bind("<Escape>", lambda e: self.destroy())
        self.transient(parent)
        self.grab_set()
        self.wait_window()

    def ok(self):
        try:
            px = int(float(self.px.get()))
        except ValueError:
            return
        self.result = (min(max(px, 200), 8000), self.tr.get(), self.crop.get())
        self.destroy()

class GifDialog(tk.Toplevel):
    """Speed, smoothness, size and direction of the rotating animation."""

    def __init__(self, parent, g):
        super().__init__(parent)
        self.title("Save rotating animation")
        self.resizable(False, False)
        self.result = None
        f = ttk.Frame(self, padding=14)
        f.pack()
        self.v_sec = tk.DoubleVar(value=g["seconds"])
        self.v_frames = tk.IntVar(value=g["frames"])
        self.v_size = tk.IntVar(value=g["size"])
        self.v_axis = tk.StringVar(value=g["axis"])
        self.v_rev = tk.BooleanVar(value=g["reverse"])
        rows = [("Time for one full turn", self.v_sec, 0.5, 60, 0.5, "seconds  (larger = slower)"),
                ("Frames per turn", self.v_frames, 8, 180, 4, "(more = smoother, bigger file)"),
                ("Longest side", self.v_size, 200, 1600, 40, "pixels")]
        for r, (label, var, lo, hi, inc, unit) in enumerate(rows):
            ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", pady=2)
            sp = ttk.Spinbox(f, textvariable=var, from_=lo, to=hi, increment=inc, width=7, command=self.update_info)
            sp.grid(row=r, column=1, sticky="w", padx=6, pady=2)
            sp.bind("<KeyRelease>", lambda e: self.update_info())
            ttk.Label(f, text=unit, foreground="#555").grid(row=r, column=2, sticky="w")
        row = ttk.Frame(f)
        row.grid(row=3, column=0, columnspan=3, sticky="w", pady=(6, 0))
        ttk.Label(row, text="Turn around the").pack(side="left")
        ttk.Radiobutton(row, text="vertical axis", value="vertical", variable=self.v_axis).pack(side="left", padx=4)
        ttk.Radiobutton(row, text="horizontal axis", value="horizontal", variable=self.v_axis).pack(side="left")
        ttk.Checkbutton(f, text="Turn the other way", variable=self.v_rev).grid(row=4, column=0, columnspan=3,
                                                                               sticky="w", pady=(4, 0))
        self.info = ttk.Label(f, text="", foreground="#555")
        self.info.grid(row=5, column=0, columnspan=3, sticky="w", pady=(8, 0))
        b = ttk.Frame(f)
        b.grid(row=6, column=0, columnspan=3, sticky="we", pady=(12, 0))
        ttk.Button(b, text="Defaults", command=self.defaults).pack(side="left")
        ttk.Button(b, text="Cancel", command=self.destroy).pack(side="right", padx=4)
        ttk.Button(b, text="Choose File…", command=self.ok).pack(side="right")
        self.update_info()
        self.bind("<Return>", lambda e: self.ok())
        self.bind("<Escape>", lambda e: self.destroy())
        self.transient(parent)
        self.grab_set()
        self.wait_window()

    def values(self):
        sec = min(max(float(self.v_sec.get()), 0.5), 60.0)
        frames = min(max(int(self.v_frames.get()), 8), 180)
        size = min(max(int(self.v_size.get()), 200), 1600)
        return sec, frames, size

    def update_info(self):
        try:
            sec, frames, _s = self.values()
        except (tk.TclError, ValueError):
            self.info.config(text="")
            return
        delay = max(int(round(100.0 * sec / frames)) * 10, 20)
        self.info.config(text="Each frame shows for %d ms (%.1f frames per second); one turn takes %.1f s."
                         % (delay, 1000.0 / delay, delay * frames / 1000.0))

    def defaults(self):
        self.v_sec.set(GIF_DEFAULTS["seconds"])
        self.v_frames.set(GIF_DEFAULTS["frames"])
        self.v_size.set(GIF_DEFAULTS["size"])
        self.v_axis.set(GIF_DEFAULTS["axis"])
        self.v_rev.set(GIF_DEFAULTS["reverse"])
        self.update_info()

    def ok(self):
        try:
            sec, frames, size = self.values()
        except (tk.TclError, ValueError):
            return
        self.result = {"seconds": sec, "frames": frames, "size": size, "axis": self.v_axis.get(),
                       "reverse": bool(self.v_rev.get())}
        self.destroy()



def main():
    winshell.set_process_id()                # before the first window, so the taskbar never shows Python
    root = tk.Tk()
    try:
        theme.apply(root)
    except Exception:                       # never let the look stop the app from starting
        traceback.print_exc()
    App(root)
    root.mainloop()
    return 0
