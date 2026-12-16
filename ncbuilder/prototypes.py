"""New structures from common prototypes (Tools › New Structure from Prototype).

Use it when no CIF file is at hand: type the elements and the lattice
constants from a paper or handbook, and the app writes a CIF file.
"""
from __future__ import annotations

import math
import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np

from .bonds import COVALENT
from .cif import Structure, write_cif
from .elements import ELEMENTS, clean_symbol

FCC = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]

# key: (title, element roles, needs c, needs u, space group)
PROTOTYPES = {
    "fcc": ("fcc metal (Cu type)", ["Metal"], False, False, "F m -3 m"),
    "bcc": ("bcc metal (W type)", ["Metal"], False, False, "I m -3 m"),
    "hcp": ("hcp metal (Mg type)", ["Metal"], True, False, "P 63/m m c"),
    "diamond": ("Diamond (Si, Ge)", ["Element"], False, False, "F d -3 m"),
    "zb": ("Zinc blende (sphalerite, AB)", ["Cation", "Anion"], False, False, "F -4 3 m"),
    "wz": ("Wurtzite (AB)", ["Cation", "Anion"], True, True, "P 63 m c"),
    "rs": ("Rock salt (NaCl type, AB)", ["Cation", "Anion"], False, False, "F m -3 m"),
    "cscl": ("Caesium chloride (CsCl type, AB)", ["Cation", "Anion"], False, False, "P m -3 m"),
    "fluorite": ("Fluorite (CaF2 type, AX2)", ["Cation", "Anion"], False, False, "F m -3 m"),
    "perovskite": ("Cubic perovskite (ABX3)", ["A cation", "B cation", "Anion"], False, False, "P m -3 m"),
}
ORDER = ["fcc", "bcc", "hcp", "diamond", "zb", "wz", "rs", "cscl", "fluorite", "perovskite"]


def estimate(key, els):
    """Rough lattice constants (a, c, u) from covalent radii: a starting point only."""
    r = [COVALENT.get(e, 1.4) for e in els]
    if key == "fcc":
        a = 2 * r[0] * math.sqrt(2)
    elif key == "bcc":
        a = 4 * r[0] / math.sqrt(3)
    elif key == "hcp":
        a = 2 * r[0]
    elif key == "diamond":
        a = 8 * r[0] / math.sqrt(3)
    elif key in ("zb", "fluorite"):
        a = 4 * (r[0] + r[1]) / math.sqrt(3)
    elif key == "wz":
        a = (r[0] + r[1]) * math.sqrt(8 / 3)
    elif key == "rs":
        a = 2 * (r[0] + r[1])
    elif key == "cscl":
        a = 2 * (r[0] + r[1]) / math.sqrt(3)
    else:
        a = 2 * (r[1] + r[2])
    return round(a, 3), round(a * math.sqrt(8 / 3), 3), 0.375


def _signed_perms():
    import itertools
    out = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            M = np.zeros((3, 3))
            for i, j in enumerate(perm):
                M[i, j] = signs[i]
            out.append(M)
    return out


def _cubic_ops(point, centring):
    ops = _signed_perms()
    if point == "Td":
        tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
        keep = lambda M: all(any(np.allclose(M @ v, w) for w in tet) for v in tet)
        ops = [M for M in ops if keep(M)]
    return [(M, np.array(t, float)) for t in centring for M in ops]


HEX_P63MC = ["x,y,z", "-y,x-y,z", "-x+y,-x,z", "-x,-y,z+1/2", "y,-x+y,z+1/2", "x-y,x,z+1/2",
             "-y,-x,z", "-x+y,y,z", "x,x-y,z", "y,x,z+1/2", "x-y,-y,z+1/2", "-x,-x+y,z+1/2"]


def _ops(kind):
    from .cif import parse_symop
    if kind == "hex":
        return [parse_symop(t) for t in HEX_P63MC]
    point, cent = kind
    centring = {"P": [(0, 0, 0)], "I": [(0, 0, 0), (.5, .5, .5)], "F": FCC}[cent]
    return _cubic_ops(point, centring)


def make(key, els, a, c=None, u=0.375, name=""):
    """A Structure (asymmetric unit plus symmetry operations) for the prototype `key`."""
    title, roles, needs_c, _needs_u, sg = PROTOTYPES[key]
    if len(els) != len(roles):
        raise ValueError("This prototype needs %d element(s)." % len(roles))
    if a <= 0 or (needs_c and (not c or c <= 0)):
        raise ValueError("Lattice constants must be larger than zero.")
    cell = (a, a, a, 90.0, 90.0, 90.0)
    if key == "fcc":
        ops, asu = ("Oh", "F"), [(0, (0, 0, 0))]
    elif key == "bcc":
        ops, asu = ("Oh", "I"), [(0, (0, 0, 0))]
    elif key == "hcp":
        ops, asu = "hex", [(0, (1 / 3, 2 / 3, .25))]
    elif key == "diamond":
        ops, asu = ("Td", "F"), [(0, (0, 0, 0)), (0, (.25, .25, .25))]
    elif key == "zb":
        ops, asu = ("Td", "F"), [(0, (0, 0, 0)), (1, (.25, .25, .25))]
    elif key == "wz":
        ops, asu = "hex", [(0, (1 / 3, 2 / 3, 0)), (1, (1 / 3, 2 / 3, u))]
    elif key == "rs":
        ops, asu = ("Oh", "F"), [(0, (0, 0, 0)), (1, (.5, 0, 0))]
    elif key == "cscl":
        ops, asu = ("Oh", "P"), [(0, (0, 0, 0)), (1, (.5, .5, .5))]
    elif key == "fluorite":
        ops, asu = ("Oh", "F"), [(0, (0, 0, 0)), (1, (.25, .25, .25))]
    else:
        ops, asu = ("Oh", "P"), [(0, (0, 0, 0)), (1, (.5, .5, .5)), (2, (.5, .5, 0))]
    if key in ("hcp", "wz"):
        cell = (a, a, c, 90.0, 90.0, 120.0)
    sites, used = [], {}
    for k, f in asu:
        el = els[k]
        used[el] = used.get(el, 0) + 1
        sites.append(("%s%d" % (el, used[el]), el, np.array(f, float), 1.0))
    if all(n == 1 for n in used.values()):
        sites = [(el, el, f, o) for _l, el, f, o in sites]
    nm = name or "%s %s" % ("".join(els), title.split(" (")[0].lower())
    return Structure(nm, cell, sites, _ops(ops), sg)


class PrototypeDialog(tk.Toplevel):
    """Pick a prototype, type the elements and lattice constants, save as CIF."""

    def __init__(self, master, start_dir, on_saved):
        super().__init__(master)
        self.title("New Structure from Prototype")
        self.transient(master)
        self.resizable(False, False)
        self.on_saved, self.start_dir = on_saved, start_dir
        f = ttk.Frame(self, padding=12)
        f.pack(fill="both", expand=True)
        self.v_proto = tk.StringVar(value=PROTOTYPES["zb"][0])
        ttk.Label(f, text="Prototype").grid(row=0, column=0, sticky="w")
        cb = ttk.Combobox(f, textvariable=self.v_proto, values=[PROTOTYPES[k][0] for k in ORDER], width=34,
                          state="readonly")
        cb.grid(row=0, column=1, columnspan=3, sticky="w", pady=2)
        cb.bind("<<ComboboxSelected>>", lambda e: self.on_proto())
        self.el_vars, self.el_labels, self.el_entries = [], [], []
        for i in range(3):
            lab = ttk.Label(f, text="")
            lab.grid(row=1 + i, column=0, sticky="w")
            v = tk.StringVar(value=["Cd", "Se", "Br"][i])
            e = ttk.Entry(f, textvariable=v, width=6)
            e.grid(row=1 + i, column=1, sticky="w", pady=2)
            self.el_vars.append(v)
            self.el_labels.append(lab)
            self.el_entries.append(e)
        self.v_a, self.v_c, self.v_u = tk.StringVar(value="6.077"), tk.StringVar(value=""), tk.StringVar(value="0.375")
        self.row_c, self.row_u = [], []
        for r, (txt, var, unit, store) in enumerate((("a", self.v_a, "Å", None), ("c", self.v_c, "Å", self.row_c),
                                                     ("u (anion z)", self.v_u, "", self.row_u))):
            lab = ttk.Label(f, text=txt)
            lab.grid(row=4 + r, column=0, sticky="w")
            e = ttk.Entry(f, textvariable=var, width=10)
            e.grid(row=4 + r, column=1, sticky="w", pady=2)
            un = ttk.Label(f, text=unit)
            un.grid(row=4 + r, column=2, sticky="w")
            if store is not None:
                store += [lab, e, un]
        ttk.Button(f, text="Estimate from Radii", command=self.fill_estimate).grid(row=4, column=3, sticky="w",
                                                                                  padx=(8, 0))
        ttk.Label(f, text="Type lattice constants from a paper or handbook. The estimate from covalent radii is "
                          "only a rough start (often several % off). The new file holds the "
                          "symmetry operations of the prototype's space group.", foreground="#555", wraplength=380).grid(
            row=7, column=0, columnspan=4, sticky="w", pady=(6, 0))
        bt = ttk.Frame(f)
        bt.grid(row=8, column=0, columnspan=4, sticky="e", pady=(10, 0))
        ttk.Button(bt, text="Cancel", command=self.destroy).pack(side="right")
        ttk.Button(bt, text="Save CIF and Open…", command=self.save).pack(side="right", padx=6)
        self.on_proto()
        self.grab_set()

    def key(self):
        return [k for k in ORDER if PROTOTYPES[k][0] == self.v_proto.get()][0]

    def on_proto(self):
        _t, roles, needs_c, needs_u, _sg = PROTOTYPES[self.key()]
        for i in range(3):
            show = i < len(roles)
            self.el_labels[i].config(text=roles[i] if show else "")
            for w in (self.el_labels[i], self.el_entries[i]):
                w.grid() if show else w.grid_remove()
        for w in self.row_c:
            w.grid() if needs_c else w.grid_remove()
        for w in self.row_u:
            w.grid() if needs_u else w.grid_remove()

    def elements(self):
        n = len(PROTOTYPES[self.key()][1])
        out = []
        for v in self.el_vars[:n]:
            e = clean_symbol(v.get().strip())
            if e not in ELEMENTS:
                raise ValueError("'%s' is not an element symbol." % v.get().strip())
            out.append(e)
        return out

    def fill_estimate(self):
        try:
            a, c, u = estimate(self.key(), self.elements())
        except ValueError as err:
            messagebox.showerror("New structure", str(err), parent=self)
            return
        self.v_a.set("%g" % a)
        self.v_c.set("%g" % (c if self.key() == "wz" else round(a * 1.633, 3)))
        self.v_u.set("%g" % u)

    def save(self):
        key = self.key()
        try:
            els = self.elements()
            a = float(self.v_a.get())
            c = float(self.v_c.get()) if PROTOTYPES[key][2] else None
            u = float(self.v_u.get()) if PROTOTYPES[key][3] else 0.375
            s = make(key, els, a, c, u)
        except ValueError as err:
            messagebox.showerror("New structure", str(err), parent=self)
            return
        stem = "%s_%s" % ("".join(els), key)
        path = filedialog.asksaveasfilename(parent=self, title="Save the new structure", initialdir=self.start_dir,
                                            initialfile=stem + ".cif", defaultextension=".cif",
                                            filetypes=[("CIF files", "*.cif")])
        if not path:
            return
        note = ("Made with Nanocrystal Builder from the %s prototype.\na = %g A%s%s\n"
                "Check the lattice constants against the literature before publishing results."
                % (PROTOTYPES[key][0], a, "   c = %g A" % c if c else "", "   u = %g" % u if key == "wz" else ""))
        try:
            write_cif(s, path, note)
        except OSError as err:
            messagebox.showerror("Could not save", str(err), parent=self)
            return
        self.destroy()
        self.on_saved(os.path.abspath(path))
