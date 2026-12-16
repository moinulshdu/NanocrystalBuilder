"""Bond table dialog and structure editor."""
from __future__ import annotations

import os
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np

from . import cif
from .bonds import default_rule


class BondTableDialog(tk.Toplevel):
    """Edit the bond rules of the element pairs in the current model."""

    def __init__(self, parent, table, elements, on_apply):
        super().__init__(parent)
        self.title("Bond table")
        self.resizable(False, False)
        self.table, self.on_apply = table, on_apply
        self.elements = list(elements)
        f = ttk.Frame(self, padding=12)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="Two atoms are bonded when their distance lies between Min and Max\n"
                          "and the pair is ticked. Bonds decide what is drawn, the coordination numbers,\n"
                          "polyhedra and which atoms the 'fewer than … bonds' rule removes.",
                  justify="left").grid(row=0, column=0, columnspan=5, sticky="w", pady=(0, 8))
        for k, h in enumerate(("Pair", "Bonded", "Min (Å)", "Max (Å)", "Default")):
            ttk.Label(f, text=h, font=("", 9, "bold")).grid(row=1, column=k, padx=6, sticky="w")
        self.rows = []
        for r, (a, b) in enumerate(table.pairs(self.elements), start=2):
            on, lo, hi = table.rule(a, b)
            v_on, v_lo, v_hi = tk.BooleanVar(value=on), tk.StringVar(value="%.2f" % lo), tk.StringVar(value="%.2f" % hi)
            ttk.Label(f, text="%s – %s" % (a, b)).grid(row=r, column=0, sticky="w", padx=6)
            ttk.Checkbutton(f, variable=v_on).grid(row=r, column=1)
            ttk.Entry(f, textvariable=v_lo, width=7).grid(row=r, column=2, padx=4, pady=1)
            ttk.Entry(f, textvariable=v_hi, width=7).grid(row=r, column=3, padx=4, pady=1)
            d = default_rule(a, b, table.elements or self.elements, table.oxidation)
            ttk.Label(f, text=("%.2f" % d[2]) if d[0] else "off", foreground="#555").grid(row=r, column=4)
            self.rows.append((a, b, v_on, v_lo, v_hi))
        bar = ttk.Frame(f)
        bar.grid(row=len(self.rows) + 3, column=0, columnspan=5, sticky="we", pady=(12, 0))
        ttk.Button(bar, text="Restore Defaults", command=self.defaults).pack(side="left")
        ttk.Button(bar, text="Close", command=self.destroy).pack(side="right")
        ttk.Button(bar, text="Apply", command=self.apply).pack(side="right", padx=6)
        self.bind("<Return>", lambda e: self.apply())
        self.bind("<Escape>", lambda e: self.destroy())
        self.transient(parent)

    def apply(self):
        for a, b, v_on, v_lo, v_hi in self.rows:
            try:
                lo, hi = float(v_lo.get()), float(v_hi.get())
            except ValueError:
                messagebox.showerror("Bond table", "Min and Max of %s–%s must be numbers." % (a, b), parent=self)
                return
            if hi <= lo:
                messagebox.showerror("Bond table", "Max must be larger than Min for %s–%s." % (a, b), parent=self)
                return
            d = default_rule(a, b, self.table.elements or self.elements, self.table.oxidation)
            if [bool(v_on.get()), lo, hi] != [d[0], round(d[1], 2), round(d[2], 2)]:
                self.table.set_rule(a, b, v_on.get(), lo, hi)
            else:
                self.table.reset([(a, b)])
        self.on_apply()

    def defaults(self):
        self.table.reset([(a, b) for a, b, *_ in self.rows])
        for a, b, v_on, v_lo, v_hi in self.rows:
            on, lo, hi = self.table.rule(a, b)
            v_on.set(on)
            v_lo.set("%.2f" % lo)
            v_hi.set("%.2f" % hi)
        self.on_apply()


class StructureEditor(tk.Toplevel):
    """Edit cell and atom positions; saves a corrected copy as a new CIF file."""

    def __init__(self, parent, struct, start_dir, on_saved):
        super().__init__(parent)
        self.title("Edit structure – %s" % struct.name)
        self.resizable(False, False)
        self.struct, self.on_saved, self.start_dir = struct, on_saved, start_dir
        f = ttk.Frame(self, padding=12)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="Change the cell or the atom positions (fractions of the cell). The symmetry "
                          "operations stay the same.\nThe original file is not changed: Save as New CIF writes "
                          "a copy and adds it to the structure list.", justify="left").pack(anchor="w")
        cf = ttk.LabelFrame(f, text="Unit cell", padding=8)
        cf.pack(fill="x", pady=8)
        self.cell = []
        for k, (name, val) in enumerate(zip(("a (Å)", "b (Å)", "c (Å)", "α (°)", "β (°)", "γ (°)"), struct.cell)):
            v = tk.StringVar(value="%.5g" % val)
            ttk.Label(cf, text=name).grid(row=k // 3, column=2 * (k % 3), sticky="e", padx=(8, 2))
            ttk.Entry(cf, textvariable=v, width=10).grid(row=k // 3, column=2 * (k % 3) + 1, pady=2)
            self.cell.append(v)
        sf = ttk.LabelFrame(f, text="Atom sites", padding=8)
        sf.pack(fill="x")
        for k, h in enumerate(("Label", "Element", "x", "y", "z", "Occupancy")):
            ttk.Label(sf, text=h, font=("", 9, "bold")).grid(row=0, column=k, padx=4)
        self.sites = []
        for r, (label, el, fr, occ) in enumerate(struct.sites, start=1):
            vs = [tk.StringVar(value=label), tk.StringVar(value=el)] + \
                 [tk.StringVar(value="%.5f" % x) for x in fr] + [tk.StringVar(value="%.3f" % occ)]
            for k, v in enumerate(vs):
                ttk.Entry(sf, textvariable=v, width=8 if k > 1 else 7).grid(row=r, column=k, padx=2, pady=1)
            self.sites.append(vs)
        self.ideal = struct.wurtzite_ideal_z()
        bar = ttk.Frame(f)
        bar.pack(fill="x", pady=(10, 0))
        if self.ideal:
            ttk.Button(bar, text="Ideal Wurtzite Position (%s z = %.4f)" % (self.ideal[0], self.ideal[1]),
                       command=self.idealize).pack(side="left")
        ttk.Button(bar, text="Cancel", command=self.destroy).pack(side="right")
        ttk.Button(bar, text="Save as New CIF…", command=self.save).pack(side="right", padx=6)
        self.bind("<Escape>", lambda e: self.destroy())
        self.transient(parent)
        self.grab_set()

    def idealize(self):
        a, c = float(self.cell[0].get()), float(self.cell[2].get())
        z1 = float(self.sites[0][4].get())
        self.sites[1][4].set("%.5f" % ((z1 + 0.25 + (a / c) ** 2 / 3) % 1.0))

    def save(self):
        try:
            cell = [float(v.get()) for v in self.cell]
            sites = []
            for vs in self.sites:
                label, el = vs[0].get().strip() or "X", vs[1].get().strip().title()
                fr = np.array([float(v.get()) for v in vs[2:5]])
                sites.append((label, el, fr, float(vs[5].get())))
        except ValueError:
            messagebox.showerror("Edit structure", "Every cell value and coordinate must be a number.", parent=self)
            return
        s = self.struct
        new = cif.Structure(s.name + " (edited)", cell, sites, s.symops, s.spacegroup, s.oxidation, [], "")
        base = Path(s.source).stem if s.source else "structure"
        path = filedialog.asksaveasfilename(parent=self, title="Save the edited structure",
                                            initialdir=self.start_dir, initialfile=base + "_edited.cif",
                                            defaultextension=".cif", filetypes=[("CIF files", "*.cif")])
        if not path:
            return
        if s.source and os.path.abspath(path) == os.path.abspath(s.source):
            messagebox.showerror("Edit structure", "Please choose a new name; the original file is kept "
                                 "unchanged.", parent=self)
            return
        cif.write_cif(new, path, "Edited copy of %s, made with Nanocrystal Builder." % (s.source or s.name))
        self.destroy()
        self.on_saved(path)
