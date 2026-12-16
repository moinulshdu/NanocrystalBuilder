"""Tools › Scattering and PDF: one window, a list to choose the plot.

All curves are simulated from the model (or from the bulk crystal of its CIF);
nothing is fitted and no measured data are read. The heavy part (pair
distances) runs in the background, so the window never freezes."""
from __future__ import annotations

import math
import os
import queue
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
from PIL import ImageTk

from . import __version__, plotting, scatter

PLOTS = [("iq", "I(Q) – scattered intensity"), ("sq", "S(Q) – total scattering structure function"),
         ("fq", "F(Q) – reduced structure function"), ("gr", "G(r) – pair distribution function"),
         ("xrd", "Powder pattern – intensity vs 2θ"), ("xrdq", "Powder pattern – intensity vs Q"),
         ("det", "2D detector image"), ("proj", "Projection image (HAADF-STEM-like)")]
SOURCES_FROM = ["This model (Debye equation)", "Bulk crystal (Bragg peaks from the CIF)", "Both"]
DQ = 0.005


class ScatterWindow(tk.Toplevel):
    def __init__(self, app):
        super().__init__(app.root)
        self.app = app
        self.title("Scattering and PDF")
        self.geometry("1180x760")
        self.minsize(900, 600)
        self.pd = None                  # PairData of the model in use
        self.pd_key = None
        self.model = None
        self.result = None
        self._job = None
        self._q = queue.Queue()
        self._worker = None
        self._cancel = threading.Event()
        self._photo = None
        self._axes = None
        self._last_img = None
        self.v = {}
        self._build_ui()
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.after(60, self._poll)
        self.after(500, self._watch_model)
        self.use_current_model()

    # ------------------------------------------------------------ interface
    def _build_ui(self):
        from .app import ScrollFrame
        V = self.v
        col = ttk.Frame(self)
        col.pack(side="left", fill="y")
        sf = ScrollFrame(col, padding=10)
        sf.canvas.config(width=400)
        sf.pack(side="top", fill="both", expand=True)
        left = sf.inner
        right = ttk.Frame(self, padding=(0, 10, 10, 10))
        right.pack(side="left", fill="both", expand=True)

        V["plot"] = tk.StringVar(value=PLOTS[3][1])
        ttk.Label(left, text="Plot", font=("", 11, "bold")).grid(row=0, column=0, sticky="w")
        cb = ttk.Combobox(left, textvariable=V["plot"], values=[n for _, n in PLOTS], state="readonly", width=38)
        cb.grid(row=1, column=0, sticky="we", pady=(2, 8))
        cb.bind("<<ComboboxSelected>>", lambda e: self.on_plot())

        f = self.f_rad = ttk.LabelFrame(left, text="Radiation", padding=6)
        f.grid(row=2, column=0, sticky="we")
        V["kind"] = tk.StringVar(value="xray")
        row = ttk.Frame(f)
        row.grid(row=0, column=0, columnspan=3, sticky="w")
        ttk.Radiobutton(row, text="X-rays", value="xray", variable=V["kind"], command=self.changed).pack(side="left")
        ttk.Radiobutton(row, text="Neutrons", value="neutron", variable=V["kind"],
                        command=self.changed).pack(side="left", padx=10)
        V["source"] = tk.StringVar(value=scatter.SOURCES[0][0])
        self._row(f, 1, "Source", ttk.Combobox(f, textvariable=V["source"], values=[n for n, _ in scatter.SOURCES],
                                               state="readonly", width=28), bind="<<ComboboxSelected>>",
                  cmd=self.on_source)
        V["lam"] = tk.DoubleVar(value=1.5406)
        self.lam_entry = self._num(f, 2, "Wavelength", V["lam"], "Å")
        self.energy = ttk.Label(f, text="", foreground="#5f6b7a")
        self.energy.grid(row=3, column=0, columnspan=3, sticky="w")

        f = self.f_tot = ttk.LabelFrame(left, text="Total scattering", padding=6)
        f.grid(row=3, column=0, sticky="we", pady=(8, 0))
        V["qmin"], V["qmax"] = tk.DoubleVar(value=1.0), tk.DoubleVar(value=25.0)
        V["uiso"], V["qdamp"] = tk.DoubleVar(value=0.005), tk.DoubleVar(value=0.0)
        V["rmax"] = tk.DoubleVar(value=30.0)
        self._num(f, 0, "Qmin", V["qmin"], "1/Å")
        self._num(f, 1, "Qmax", V["qmax"], "1/Å")
        self._num(f, 2, "Uiso (all atoms)", V["uiso"], "Å²")
        self._num(f, 3, "Qdamp (instrument)", V["qdamp"], "1/Å")
        self._num(f, 4, "r up to", V["rmax"], "Å")
        V["partial"], V["lorch"] = tk.BooleanVar(value=False), tk.BooleanVar(value=False)
        ttk.Checkbutton(f, text="Show partials (each pair of elements)", variable=V["partial"],
                        command=self.changed).grid(row=5, column=0, columnspan=3, sticky="w")
        ttk.Checkbutton(f, text="Lorch window (smaller ripples, broader peaks)", variable=V["lorch"],
                        command=self.changed).grid(row=6, column=0, columnspan=3, sticky="w")

        f = self.f_xrd = ttk.LabelFrame(left, text="Powder pattern", padding=6)
        f.grid(row=4, column=0, sticky="we", pady=(8, 0))
        V["from"] = tk.StringVar(value=SOURCES_FROM[0])
        self._row(f, 0, "Calculate from", ttk.Combobox(f, textvariable=V["from"], values=SOURCES_FROM, width=28,
                                                       state="readonly"), bind="<<ComboboxSelected>>")
        V["t1"], V["t2"] = tk.DoubleVar(value=10.0), tk.DoubleVar(value=90.0)
        V["fwhm"], V["size"] = tk.DoubleVar(value=0.1), tk.DoubleVar(value=0.0)
        self._num(f, 1, "2θ from", V["t1"], "°")
        self._num(f, 2, "2θ to", V["t2"], "°")
        self._num(f, 3, "Instrument FWHM (bulk)", V["fwhm"], "° 2θ")
        self._num(f, 4, "Crystal size (bulk, 0 = large)", V["size"], "nm")
        V["pol"], V["logy"], V["hkl"] = tk.BooleanVar(value=True), tk.BooleanVar(value=False), tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Polarization factor (laboratory X-ray tube)", variable=V["pol"],
                        command=self.changed).grid(row=5, column=0, columnspan=3, sticky="w")
        ttk.Checkbutton(f, text="Logarithmic intensity", variable=V["logy"],
                        command=self.changed).grid(row=6, column=0, columnspan=3, sticky="w")
        ttk.Checkbutton(f, text="Label the strongest bulk peaks (h k l)", variable=V["hkl"],
                        command=self.changed).grid(row=7, column=0, columnspan=3, sticky="w")

        f = self.f_det = ttk.LabelFrame(left, text="Detector", padding=6)
        f.grid(row=5, column=0, sticky="we", pady=(8, 0))
        V["dist"], V["dsize"] = tk.DoubleVar(value=200.0), tk.DoubleVar(value=400.0)
        V["npix"] = tk.IntVar(value=600)
        self._num(f, 0, "Sample–detector distance", V["dist"], "mm")
        self._num(f, 1, "Detector width", V["dsize"], "mm")
        self._num(f, 2, "Pixels across (picture)", V["npix"], "")
        V["dlog"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(f, text="Logarithmic scale", variable=V["dlog"], command=self.changed).grid(
            row=3, column=0, columnspan=3, sticky="w")
        self.det_note = ttk.Label(f, text="", foreground="#5f6b7a", wraplength=300)
        self.det_note.grid(row=4, column=0, columnspan=3, sticky="w")

        f = self.f_proj = ttk.LabelFrame(left, text="Projection", padding=6)
        f.grid(row=6, column=0, sticky="we", pady=(8, 0))
        V["res"], V["zpow"] = tk.DoubleVar(value=1.0), tk.DoubleVar(value=1.7)
        self._num(f, 0, "Resolution (probe size)", V["res"], "Å")
        self._num(f, 1, "Contrast ∝ Z to the power", V["zpow"], "")
        ttk.Label(f, text="Looks along the current view of the main window. Each atom adds a Gaussian spot "
                          "weighted by Z^power (incoherent, HAADF-like); no electron-wave calculation.",
                  foreground="#5f6b7a", wraplength=300).grid(row=2, column=0, columnspan=3, sticky="w")

        bottom = ttk.Frame(col, padding=(10, 4, 10, 10))
        bottom.pack(side="bottom", fill="x")
        V["follow"] = tk.BooleanVar(value=True)
        ttk.Checkbutton(bottom, text="Follow the model in the main window", variable=V["follow"]).pack(anchor="w")
        bt = ttk.Frame(bottom)
        bt.pack(fill="x", pady=(6, 0))
        ttk.Button(bt, text="Save Data…", command=self.save_data).pack(side="left")
        ttk.Button(bt, text="Save Picture…", command=self.save_picture).pack(side="left", padx=6)
        ttk.Button(bt, text="Close", command=self.close).pack(side="right")

        head = ttk.Frame(right)
        head.pack(fill="x")
        self.model_label = ttk.Label(head, text="", foreground="#5f6b7a")
        self.model_label.pack(side="left")
        self.bar = ttk.Progressbar(head, length=160, mode="determinate", maximum=1.0)
        self.bar.pack(side="right")
        self.status = ttk.Label(head, text="", foreground="#5f6b7a")
        self.status.pack(side="right", padx=8)
        self.canvas = tk.Canvas(right, bg="white", highlightthickness=1, highlightbackground="#c4cdd9")
        self.canvas.pack(fill="both", expand=True, pady=(6, 4))
        self.readout = ttk.Label(right, text=" ", foreground="#5f6b7a")
        self.readout.pack(anchor="w")
        self.canvas.bind("<Configure>", lambda e: self.redraw())
        self.canvas.bind("<Motion>", self._motion)
        self.canvas.bind("<Leave>", lambda e: self.readout.config(text=" "))
        self.on_source(recalc=False)
        self.on_plot(recalc=False)

    def _row(self, f, r, label, widget, bind="<Return>", cmd=None):
        ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", pady=2, padx=(0, 6))
        widget.grid(row=r, column=1, columnspan=2, sticky="we", pady=2)
        widget.bind(bind, lambda e: (cmd or self.changed)())
        return widget

    def _num(self, f, r, label, var, unit):
        ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", pady=2, padx=(0, 6))
        e = ttk.Entry(f, textvariable=var, width=8)
        e.grid(row=r, column=1, sticky="w", pady=2)
        ttk.Label(f, text=unit).grid(row=r, column=2, sticky="w", padx=(4, 0))
        e.bind("<Return>", lambda ev: self.changed())
        e.bind("<FocusOut>", lambda ev: self.changed())
        return e

    def key(self):
        return [k for k, n in PLOTS if n == self.v["plot"].get()][0]

    def on_plot(self, recalc=True):
        k = self.key()
        show = {"f_rad": k != "proj", "f_tot": k in ("iq", "sq", "fq", "gr", "xrd", "xrdq", "det"),
                "f_xrd": k in ("xrd", "xrdq", "det"), "f_det": k == "det", "f_proj": k == "proj"}
        for name, on in show.items():
            w = getattr(self, name)
            w.grid() if on else w.grid_remove()
        if recalc:
            self.changed(now=True)

    def on_source(self, recalc=True):
        lam = dict(scatter.SOURCES).get(self.v["source"].get())
        if lam:
            self.v["lam"].set(lam)
            self.v["pol"].set("lab" in self.v["source"].get())
        self.lam_entry.config(state="disabled" if lam else "normal")
        self._energy_text()
        if recalc:
            self.changed()

    def _energy_text(self):
        try:
            lam = float(self.v["lam"].get())
            self.energy.config(text="= %.2f keV;  largest Q reachable: %.1f 1/Å" % (scatter.KEV_A / lam,
                                                                                      4 * math.pi / lam))
        except (tk.TclError, ValueError, ZeroDivisionError):
            self.energy.config(text="")

    # ------------------------------------------------------------ model and background work
    def use_current_model(self):
        c = self.app.cluster
        if c is None:
            return
        self.model = c
        self.model_label.config(text="Model: %s  (%d atoms)" % (c.filename(), len(c.real_els)))
        key = (id(c), len(c.real_els))
        if key != self.pd_key:
            self.pd, self.pd_key = None, key
            longest = c.longest()
            self.v["rmax"].set(round(min(max(10.0, longest + 5), 60.0), 1))
        self.changed(now=True)

    def _watch_model(self):
        if not self.winfo_exists():
            return
        try:
            if self.v["follow"].get() and self.app.cluster is not None and self.app.cluster is not self.model:
                self.use_current_model()
        finally:
            self.after(500, self._watch_model)

    def changed(self, now=False):
        self._energy_text()
        if self._job:
            self.after_cancel(self._job)
        self._job = self.after(10 if now else 350, self.recalc)

    def params(self):
        V = self.v
        p = {k: V[k].get() for k in ("kind", "lam", "qmin", "qmax", "uiso", "qdamp", "rmax", "partial", "lorch",
                                     "from", "t1", "t2", "fwhm", "size", "pol", "logy", "hkl", "dist", "dsize",
                                     "npix", "dlog", "res", "zpow")}
        if not 0.05 < p["lam"] < 5:
            raise ValueError("The wavelength must be between 0.05 and 5 Å.")
        if not 0 <= p["qmin"] < p["qmax"] <= 60:
            raise ValueError("Use 0 ≤ Qmin < Qmax ≤ 60 1/Å.")
        if p["uiso"] < 0 or p["qdamp"] < 0 or p["rmax"] <= 0:
            raise ValueError("Uiso, Qdamp and r must not be negative.")
        if not 0 < p["t1"] < p["t2"] < 180:
            raise ValueError("2θ must go from more than 0° to less than 180°.")
        p["npix"] = int(min(max(p["npix"], 100), 2000))
        return p

    def recalc(self):
        self._job = None
        if self.model is None:
            return
        try:
            p = self.params()
        except (tk.TclError, ValueError) as err:
            self.status.config(text=str(err) if isinstance(err, ValueError) else "Complete the numbers first.")
            return
        k = self.key()
        if self._worker and self._worker.is_alive():
            self._cancel.set()
            self.after(80, self.recalc)
            return
        self._cancel = threading.Event()
        model, struct = self.model, (self.app.lat_struct() if self.app._base_from_struct else None)
        R = np.array(self.app.R @ self.app.M) if k == "proj" else None
        need_pd = k != "proj" and not (k in ("xrd", "xrdq", "det") and p["from"] == SOURCES_FROM[1])
        self.status.config(text="Calculating…")
        self.bar.config(value=0)
        cancel = self._cancel

        def work():
            try:
                if need_pd and self.pd is None:
                    self._q.put(("status", "Pair distances of %d atoms…" % len(model.real_els)))
                    pd = scatter.PairData(model.real_els, model.real_xyz,
                                          progress=lambda f: self._q.put(("progress", 0.8 * f)),
                                          cancelled=cancel.is_set)
                    self._q.put(("pd", (id(model), len(model.real_els), pd)))
                    self.pd = pd
                res = self.compute(k, p, model, struct, R, cancel)
                self._q.put(("done", (k, p, res)))
            except scatter.Cancelled:
                self._q.put(("cancelled", None))
            except Exception as err:                       # shown in the window, never a crash
                import traceback
                traceback.print_exc()
                self._q.put(("error", str(err)))

        self._worker = threading.Thread(target=work, daemon=True)
        self._worker.start()

    def _poll(self):
        if not self.winfo_exists():
            return
        try:
            while True:
                kind, val = self._q.get_nowait()
                if kind == "progress":
                    self.bar.config(value=val)
                elif kind == "status":
                    self.status.config(text=val)
                elif kind == "pd":
                    if (val[0], val[1]) == self.pd_key:
                        self.pd = val[2]
                elif kind == "done":
                    self.result = val
                    self.bar.config(value=1.0)
                    self.status.config(text="Ready")
                    self.redraw()
                elif kind == "error":
                    self.bar.config(value=0)
                    self.status.config(text="Not calculated: %s" % val)
                elif kind == "cancelled":
                    pass
        except queue.Empty:
            pass
        self.after(60, self._poll)

    # ------------------------------------------------------------ the calculations
    def compute(self, k, p, model, struct, R, cancel):
        lam, kind = p["lam"], p["kind"]
        if k == "proj":
            img, pix = scatter.projection_image(model.real_els, model.real_xyz, R, p["res"], 0.15, p["zpow"])
            return {"img": img, "pixel": pix}
        pd = self.pd
        if k in ("iq", "sq", "fq", "gr"):
            q0 = DQ if k == "iq" else max(DQ, min(p["qmin"], 0.5))
            Q = np.arange(q0, p["qmax"] + DQ / 2, DQ)
            if k == "gr":
                Q = np.arange(DQ, p["qmax"] + DQ / 2, DQ)
            d = scatter.debye(pd, Q, kind, p["uiso"], partial=p["partial"])
            if cancel.is_set():
                raise scatter.Cancelled()
            out = {"Q": Q, "d": d}
            if k == "gr":
                r = np.arange(0.01, p["rmax"] + 1e-9, 0.01)
                F = d["F"] if not p["partial"] else np.vstack([d["F"], d["F_partial"]])
                out["r"] = r
                out["G"] = scatter.fourier(Q, F, r, p["qmin"], p["qmax"], p["qdamp"], p["lorch"])
            return out
        # powder pattern and detector
        if k == "det":
            half = p["dsize"] / 2
            tmax = math.degrees(math.atan2(half * math.sqrt(2), p["dist"]))
            Q = np.arange(DQ, float(scatter.q_from_tth(tmax, lam)) + DQ, DQ)
        else:
            tth = np.arange(p["t1"], p["t2"] + 1e-9, 0.01 if k == "xrd" else 0.02)
            Q = scatter.q_from_tth(tth, lam) if k == "xrd" else np.arange(
                float(scatter.q_from_tth(p["t1"], lam)), float(scatter.q_from_tth(p["t2"], lam)), DQ)
        out = {"Q": Q}
        f = p["from"]
        if f != SOURCES_FROM[1]:
            out["model"] = scatter.debye(pd, Q, kind, p["uiso"])["I"]
        if f != SOURCES_FROM[0]:
            if struct is None:
                raise ValueError("The bulk crystal needs a model built from a CIF (not an opened .xyz file).")
            peaks = scatter.bragg_peaks(struct, float(Q.max()) + 0.5, kind, p["uiso"])
            c = struct.els
            fav = sum(scatter.form_factor(e, Q, kind) ** 2 for e in c) / len(c)
            bulk = scatter.bragg_pattern(peaks, Q, lam, p["fwhm"], p["size"], len(c), struct.volume)
            out["bulk"] = bulk + fav * (1 - np.exp(-Q ** 2 * p["uiso"]))
            out["peaks"] = peaks
        if k == "det":
            I = out.get("model", out.get("bulk"))
            img, qe, qc = scatter.detector_image(Q, I, lam, p["dist"], p["dsize"], p["npix"], p["pol"])
            out.update(img=img, qedge=qe, qcorner=qc)
        return out

    # ------------------------------------------------------------ drawing
    def redraw(self):
        if self.result is None:
            return
        k, p, res = self.result
        w, h = max(300, self.canvas.winfo_width() - 2), max(240, self.canvas.winfo_height() - 2)
        try:
            im, self._axes, self._data = self.figure(k, p, res, w, h)
        except Exception as err:
            import traceback
            traceback.print_exc()
            self.status.config(text="Cannot draw: %s" % err)
            return
        self._last_img = im
        self._photo = ImageTk.PhotoImage(im)
        self.canvas.delete("all")
        self.canvas.create_image(1, 1, anchor="nw", image=self._photo)

    def figure(self, k, p, res, w, h):
        """(PIL image, axes for the read-out, (header, columns) for Save Data)."""
        rad = "X-ray" if p["kind"] == "xray" else "neutron"
        name = self.model.filename() if self.model else ""
        if k in ("iq", "sq", "fq"):
            Q, d = res["Q"], res["d"]
            y = {"iq": d["I"], "sq": d["S"], "fq": d["F"]}[k]
            series = [(Q, y, "total" if p["partial"] else "", "#1d4ed8", 1.8)]
            cols = [("Q_1/A", Q), (k, y)]
            if p["partial"] and k != "iq":
                part = d["F_partial"] if k == "fq" else d["S_partial"]
                for lab, yy in zip(d["labels"], part):
                    series.append((Q, yy + (0 if k == "fq" else 0), lab, None, 1.2))
                    cols.append((k + "_" + lab.replace("–", "-"), yy))
            ylab = {"iq": "I(Q) per atom (electron units²)" if p["kind"] == "xray" else "I(Q) per atom (fm²)",
                    "sq": "S(Q)", "fq": "F(Q)  (1/Å)"}[k]
            logy = k == "iq"
            note = "%s, Uiso %.4g Å²" % (rad, p["uiso"])
            im, ax = plotting.line_plot(w, h, series, "Q (1/Å)", ylab, dict(PLOTS)[k] + "  ·  " + name,
                                        logy=logy, note=note)
            return im, ax, (self._header(p, k), cols)
        if k == "gr":
            r, G = res["r"], res["G"]
            series = [(r, G[0], "total" if p["partial"] else "", "#1d4ed8", 1.8)]
            cols = [("r_A", r), ("G_1/A2", G[0])]
            if p["partial"]:
                labs = res["d"]["labels"]
                for lab, g in zip(labs, G[1:]):
                    series.append((r, g, lab, None, 1.2))
                    cols.append(("G_" + lab.replace("–", "-"), g))
            note = "%s, Q %.3g–%.3g 1/Å, Uiso %.4g Å², Qdamp %.3g" % (rad, p["qmin"], p["qmax"], p["uiso"],
                                                                      p["qdamp"])
            im, ax = plotting.line_plot(w, h, series, "r (Å)", "G(r)  (1/Å²)", "G(r)  ·  " + name, note=note)
            return im, ax, (self._header(p, k), cols)
        if k in ("xrd", "xrdq"):
            Q = res["Q"]
            x = scatter.tth_from_q(Q, p["lam"]) if k == "xrd" else Q
            pol = scatter.polarization(scatter.tth_from_q(Q, p["lam"])) if p["pol"] and p["kind"] == "xray" else 1
            series, cols = [], [("2theta_deg" if k == "xrd" else "Q_1/A", x)]
            top = 0
            for key_, lab, col in (("model", "this model (Debye)", "#1d4ed8"), ("bulk", "bulk crystal (Bragg)",
                                                                               "#e4572e")):
                if key_ in res:
                    y = res[key_] * pol
                    top = max(top, float(np.nanmax(y)))
                    series.append([x, y, lab, col, 1.6])
                    cols.append((key_, y))
            for s in series:
                s[1] = s[1] / (np.nanmax(s[1]) or 1) * 100
            cols = [cols[0]] + [(n, y / (np.nanmax(y) or 1) * 100) for n, y in cols[1:]]
            marks = []
            if "peaks" in res and p["hkl"]:
                strong = sorted(res["peaks"], key=lambda t: -t[1] / t[0] ** 2)[:10]
                for q0, _i, hkl, _m in sorted(strong):
                    xx = float(scatter.tth_from_q(q0, p["lam"])) if k == "xrd" else q0
                    marks.append((xx, "".join(str(abs(v)) if v >= 0 else "-%d" % abs(v) for v in hkl)))
            xl = "2θ (degrees), λ = %.4g Å" % p["lam"] if k == "xrd" else "Q (1/Å)"
            im, ax = plotting.line_plot(w, h, [tuple(s) for s in series], xl, "Intensity (strongest peak of each curve = 100)",
                                        "Powder pattern  ·  " + name, logy=p["logy"], marks=marks,
                                        note=rad + (", polarization" if p["pol"] and p["kind"] == "xray" else ""))
            return im, ax, (self._header(p, k, res.get("peaks")), cols)
        if k == "det":
            src = "model" if "model" in res else "bulk"
            cap = "Distance %g mm, width %g mm, λ = %.4g Å: Q up to %.1f 1/Å at the edge, %.1f at the corner (%s)" % (
                p["dist"], p["dsize"], p["lam"], res["qedge"], res["qcorner"],
                "this model" if src == "model" else "bulk crystal")
            self.det_note.config(text="Q at the detector edge: %.1f 1/Å; corner: %.1f 1/Å." % (res["qedge"],
                                                                                                 res["qcorner"]))
            im, info = plotting.image_plot(w, h, res["img"], "2D detector image  ·  " + name, cap, log=p["dlog"])
            return im, ("img", info, p), (None, res["img"])
        if k == "proj":
            img, pix = res["img"], res["pixel"]
            width_nm = img.shape[1] * pix / 10
            nm = max([v for v in (0.2, 0.5, 1, 2, 5, 10, 20, 50) if v <= width_nm / 4] or [0.2])
            im, info = plotting.image_plot(w, h, img, "Projection (HAADF-like)  ·  " + name,
                                           "Along the current view; resolution %.2g Å; contrast ∝ Z^%.2g"
                                           % (p["res"], p["zpow"]), log=False, gray=True,
                                           scalebar=(nm * 10 / pix, "%g nm" % nm), cbar_label="signal")
            return im, None, (None, img)
        raise ValueError(k)

    def _header(self, p, k, peaks=None):
        c = self.model
        lines = ["Simulated with Nanocrystal Builder %s (no experimental data)" % __version__,
                 "model: %s  (%d atoms)" % (c.filename(), len(c.real_els)),
                 "radiation: %s, wavelength %.5g A" % ("X-ray" if p["kind"] == "xray" else "neutron", p["lam"]),
                 "Uiso %.5g A^2 for every atom" % p["uiso"]]
        if k == "gr":
            lines.append("Qmin %.4g 1/A, Qmax %.4g 1/A, Qdamp %.4g 1/A, Lorch window %s" % (
                p["qmin"], p["qmax"], p["qdamp"], "yes" if p["lorch"] else "no"))
            lines.append("G(r) = (2/pi) int F(Q) sin(Qr) dQ; F(Q) from the Debye equation")
        if peaks:
            lines.append("bulk Bragg peaks (Q 1/A, 2theta deg, h k l, number of equivalent reflections):")
            for q0, _i, hkl, m in peaks[:60]:
                lines.append("  %.4f  %.3f  %d %d %d  %d" % (q0, float(scatter.tth_from_q(q0, p["lam"])), *hkl, m))
        return lines

    def _motion(self, e):
        ax = self._axes
        if ax is None:
            self.readout.config(text=" ")
            return
        if isinstance(ax, tuple) and ax[0] == "img":
            _t, (x0, y0, pw, ph, shape), p = ax
            if x0 <= e.x <= x0 + pw and y0 <= e.y <= y0 + ph:
                half = p["dsize"] / 2
                X = (e.x - x0) / pw * p["dsize"] - half
                Y = half - (e.y - y0) / ph * p["dsize"]
                R = math.hypot(X, Y)
                tth = math.degrees(math.atan2(R, p["dist"]))
                q = float(scatter.q_from_tth(tth, p["lam"]))
                self.readout.config(text="x %.1f mm, y %.1f mm   2θ = %.2f°   Q = %.3f 1/Å   d = %.4f Å" % (
                    X, Y, tth, q, 2 * math.pi / q if q > 0 else float("inf")))
            else:
                self.readout.config(text=" ")
            return
        d = ax.data(e.x, e.y)
        if d:
            self.readout.config(text="x = %.4g    y = %.4g" % d)
        else:
            self.readout.config(text=" ")

    # ------------------------------------------------------------ saving
    def save_data(self):
        if self.result is None or self._last_img is None:
            return
        k = self.result[0]
        header, data = self._data
        stem = os.path.splitext(self.model.filename())[0] + "_" + k
        if header is None:                      # images: 32-bit TIFF
            path = filedialog.asksaveasfilename(parent=self, title="Save the image data", initialfile=stem + ".tif",
                                                defaultextension=".tif", filetypes=[("32-bit TIFF", "*.tif")])
            if path:
                from PIL import Image
                Image.fromarray(np.nan_to_num(np.asarray(data, np.float32))).save(path)
                self.status.config(text="Saved %s" % path)
            return
        ext = {"gr": ".gr", "xrd": ".xy", "xrdq": ".xy"}.get(k, ".csv")
        types = [("Text with columns", "*" + ext), ("CSV", "*.csv")] if ext != ".csv" else [("CSV", "*.csv")]
        path = filedialog.asksaveasfilename(parent=self, title="Save the curve", initialfile=stem + ext,
                                            defaultextension=ext, filetypes=types)
        if not path:
            return
        names = [n for n, _ in data]
        arr = np.column_stack([np.asarray(c, float) for _, c in data])
        csv = path.lower().endswith(".csv")
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            for ln in header:
                f.write("# %s\n" % ln)
            f.write(("," if csv else " ").join(names) + "\n" if csv else "# " + " ".join(names) + "\n")
            np.savetxt(f, arr, fmt="%.6g", delimiter="," if csv else " ")
        self.status.config(text="Saved %s" % path)

    def save_picture(self):
        if self.result is None:
            return
        k, p, res = self.result
        stem = os.path.splitext(self.model.filename())[0] + "_" + k
        path = filedialog.asksaveasfilename(parent=self, title="Save the picture", initialfile=stem + ".png",
                                            defaultextension=".png", filetypes=[("PNG", "*.png")])
        if not path:
            return
        im, _a, _d = self.figure(k, p, res, 1800, 1200)
        im.save(path, dpi=(300, 300))
        self.status.config(text="Saved %s" % path)

    def close(self):
        self._cancel.set()
        self.app.scatter_window = None
        self.destroy()
