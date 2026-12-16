"""Builds nanocrystal models (lists of atoms) from a crystal structure.

Shapes
  tetra     exact zinc-blende tetrahedron, N atoms per edge, with vertex and
            edge truncation (same construction as the original make_models script)
  pcube     perovskite (ABX3) nanocube, n octahedra per edge, AX or BX2 surface
  sphere    sphere cut from the bulk crystal
  cube, octa, cubo, prism, facets
            cut from the bulk crystal by facet planes
  supercell na x nb x nc unit cells (VESTA-style display atoms around it)

Extras applied to any model: core/shell, lattice scaling, random doping.
"""
from __future__ import annotations

import copy
import itertools
import math
import os

import numpy as np

from .bonds import coordination, find_pairs, is_anion, table_for
from .elements import info

MAX_ATOMS = 30000


class BuildError(Exception):
    pass


class Cluster:
    """A model. Atoms with real == False are display-only (unit-cell views:
    copies on the far cell faces and bonded neighbours outside the cell);
    they are never written to files and never counted."""

    def __init__(self, els, xyz, tag, cell_lines=None, note="", real=None):
        self.els = list(els)
        self.xyz = np.asarray(xyz, float).reshape(-1, 3)
        self.tag = tag
        self.cell_lines = cell_lines if cell_lines is not None else np.zeros((0, 2, 3))
        self.note = note
        self.real = np.ones(len(self.els), bool) if real is None else np.asarray(real, bool)
        self.shell = np.zeros(len(self.els), bool)          # True = shell atom (core/shell)
        self.cap = np.zeros(len(self.els), bool)            # True = capping atom added on a dangling bond
        self.pairs = np.zeros((0, 2), int)
        self.coord = np.zeros(len(self.els), int)
        self.box = None                                      # lattice of a unit-cell model (rows a, b, c)
        self.bond_text = ""

    def subset(self, keep):
        keep = np.asarray(keep, bool)
        cap = self._cap()
        self.els = [e for e, k in zip(self.els, keep) if k]
        self.xyz = self.xyz[keep]
        self.real = self.real[keep]
        self.shell = self.shell[keep]
        self.cap = cap[keep]

    def _cap(self):
        cap = getattr(self, "cap", None)
        return cap if cap is not None and len(cap) == len(self.els) else np.zeros(len(self.els), bool)

    # ---- composition (real atoms only)
    @property
    def real_els(self):
        return [e for e, r in zip(self.els, self.real) if r]

    @property
    def real_xyz(self):
        return self.xyz[self.real]

    @property
    def elements(self):
        seen = []
        for e in self.els:
            if e not in seen:
                seen.append(e)
        return seen

    @property
    def real_elements(self):
        seen = []
        for e in self.real_els:
            if e not in seen:
                seen.append(e)
        return seen

    def formula(self):
        r = self.real_els
        return "".join("%s%d" % (e, r.count(e)) for e in self.real_elements)

    def filename(self):
        return "%s_%s.xyz" % (self.tag, self.formula())

    def longest(self):
        """Largest atom-atom distance, exact. Only atoms far enough from the centre to be one end of
        the longest pair are compared, so this stays fast for big models. Cached until atoms change."""
        p = self.real_xyz
        key = (len(p), float(p.sum()) if len(p) else 0.0)
        if getattr(self, "_longest", (None,))[0] == key:
            return self._longest[1]
        n = len(p)
        if n < 2:
            return 0.0
        ctr = p.mean(0)
        dist = np.linalg.norm(p - ctr, axis=1)
        rmax = float(dist.max())
        # a first guess from the extreme atoms along many directions
        k = np.arange(200) + 0.5
        phi, th = np.arccos(1 - 2 * k / 200), np.pi * (1 + 5 ** 0.5) * k
        dirs = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
        proj = (p - ctr) @ dirs.T
        cand = np.unique(np.r_[proj.argmax(0), proj.argmin(0)])
        q = p[cand]
        best = float(np.sqrt(((q[:, None] - q[None]) ** 2).sum(2)).max())
        # any pair longer than `best` needs both atoms at least best - rmax from the centre
        far = np.where(dist >= best - rmax - 1e-9)[0]
        q = p[far]
        for s in range(0, len(q), 1000):
            d2 = ((q[s:s + 1000, None] - q[None]) ** 2).sum(2)
            best = max(best, float(np.sqrt(d2.max())))
        self._longest = (key, best)
        return best

    def set_bonds(self, table):
        self.pairs = find_pairs(self.xyz, self.els, table)
        self.coord = coordination(len(self.els), self.pairs)
        self.bond_text = table.summary(self.elements)

    def stats(self, oxidation=None, ox_source=""):
        els, r = self.real_elements, self.real_els
        n = len(r)
        lines = ["%s   (%d atoms)" % (self.formula(), n)]
        if (~self.real).any():
            lines[0] += "  + %d shown around the cell" % int((~self.real).sum())
        if len(els) == 2:
            a, b = r.count(els[0]), r.count(els[1])
            if b:
                lines.append("%s : %s = %.3f" % (els[0], els[1], a / b))
        lines.append("Longest distance: %.2f Å  (%.2f nm)" % (self.longest(), self.longest() / 10))
        from .bonds import assumed_oxidation
        if oxidation and all(e in oxidation for e in els):
            ox, src = oxidation, ox_source or "file"
        else:
            ox, src = assumed_oxidation(els, oxidation, r)
        if ox and all(e in ox for e in els) and any(v < 0 for v in ox.values()):
            q = sum(ox[e] * r.count(e) for e in els)
            lines.append("Net formal charge: %+.4g   (%s oxidation states: %s)" % (
                q, src, ", ".join("%s %+.3g" % (e, ox[e]) for e in els)))
        cap = self._cap()[self.real]
        if cap.any():
            ce = [e for e, k in zip(r, cap) if k]
            lines.append("Capping atoms: %s" % ", ".join("%d %s" % (ce.count(e), e) for e in dict.fromkeys(ce)))
        if self.shell.any():
            lines.append("Shell atoms: %d   core atoms: %d" % (int(self.shell[self.real].sum()),
                                                               int((~self.shell[self.real]).sum())))
        lines.append("Bonds: %d   (%s)" % (len(self.pairs), self.bond_text))
        for e in els:
            idx = [i for i, x in enumerate(self.els) if x == e and self.real[i]]
            cn = self.coord[idx]
            parts = ["%d×CN%d" % (int((cn == k).sum()), k) for k in sorted(set(cn.tolist()), reverse=True)]
            lines.append("%s coordination: %s" % (e, ", ".join(parts)))
        if self.note:
            lines.append(self.note)
        return "\n".join(lines)

    def write_xyz(self, path):
        """Same format as the original script: centred at the origin."""
        p, els = self.real_xyz, self.real_els
        p = p - p.mean(0) if len(p) else p
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("%d\n%s %s\n" % (len(p), self.formula(), self.tag))
            for el, q in zip(els, p):
                f.write("%s %12.6f %12.6f %12.6f\n" % (el, q[0], q[1], q[2]))


def read_xyz(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    try:
        n = int(lines[0].split()[0])
    except (ValueError, IndexError):
        raise BuildError("This does not look like an .xyz file (the first line must be the number of atoms).")
    els, xyz = [], []
    for line in lines[2:2 + n]:
        t = line.split()
        if len(t) < 4:
            continue
        els.append(t[0].title())
        xyz.append([float(v) for v in t[1:4]])
    if not els:
        raise BuildError("No atoms were found in this file.")
    tag = os.path.splitext(os.path.basename(path))[0]
    c = Cluster(els, xyz, tag)
    form = c.formula()
    if tag.endswith("_" + form):
        c.tag = tag[:-len(form) - 1]
    return c


def prune_mask(els, xyz, table, min_bonds):
    """Keeps removing atoms with fewer than min_bonds neighbours. Returns a keep mask."""
    keep = np.ones(len(els), bool)
    if min_bonds <= 0:
        return keep
    pairs = find_pairs(xyz, list(els), table)            # removing atoms only removes bonds, so one search
    while keep.any():
        live = pairs[keep[pairs[:, 0]] & keep[pairs[:, 1]]] if len(pairs) else pairs
        cn = coordination(len(els), live)
        bad = keep & (cn < min_bonds)
        if not bad.any():
            break
        keep[bad] = False
    return keep


# ------------------------------------------------------------------ exact tetrahedron
def tetra_valid_range(N):
    """Largest vertex truncation that still leaves atoms."""
    return max(0, (3 * (N - 1)) // 4)


def _tetra_points(struct, N, t, e, term, min_nb):
    zb = struct.zincblende()
    if not zb:
        raise BuildError("Exact tetrahedra need a zinc-blende type structure "
                         "(cubic, two elements). Choose a zinc blende CIF, or use a facet-cut shape.")
    ea, eb = struct.elements
    term = term or ea
    other = eb if term == ea else ea
    sign = zb[term]
    a = struct.cell[0]
    E = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]) * a
    OFF = np.array([.25, .25, .25]) * a
    N, e = int(N), int(e)
    if N < 2:
        raise BuildError("The edge length must be at least 2 atoms.")
    M = N - 1
    lim = [M - int(x) for x in t]
    p_idx = []
    for i, j, k in itertools.product(range(N), repeat=3):
        l = M - i - j - k
        if l < 0:
            continue
        b = (i, j, k, l)
        if any(b[v] > lim[v] for v in range(4)):
            continue
        if e > 0 and any(b[u] + b[v] > M - e for u in range(4) for v in range(u + 1, 4)):
            continue
        p_idx.append((i, j, k))
    if not p_idx:
        raise BuildError("This truncation removes every atom. Use a smaller truncation depth.")
    pset = set(p_idx)
    q_idx = []
    for i, j, k in itertools.product(range(-1, N), repeat=3):
        nb = ((i, j, k), (i + 1, j, k), (i, j + 1, k), (i, j, k + 1))
        if sum(n in pset for n in nb) >= min_nb:
            q_idx.append((i, j, k))
    P = np.array(p_idx, float) @ E
    Q = (np.array(q_idx, float) @ E + OFF) if q_idx else np.zeros((0, 3))
    xyz = np.vstack([P, Q]) * sign
    els = [term] * len(P) + [other] * len(Q)
    return els, xyz, E.sum(0) * sign


def build_tetra(struct, N, t=(0, 0, 0, 0), e=0, term=None, min_nb=4, shell=0):
    """Tetrahedron with {111} faces and N atoms of the terminating element
    per edge. t = truncation depth at each of the four vertices (atom layers),
    e = edge truncation depth, min_nb = how many of its 4 neighbours a
    second-element atom needs to be included (4 = original script).
    shell > 0: the tetrahedron grows by `shell` layers on every face; the
    atoms of the original (core) tetrahedron are marked, the rest is shell."""
    if isinstance(t, int):
        t = (t,) * 4
    ea = struct.elements[0]
    term = term or ea
    tu = tuple(int(x) for x in t)
    N, e, s = int(N), int(e), int(shell)
    if s > 0:
        t_out = tuple(x + 2 * s if x > 0 else 0 for x in tu)
        e_out = e + s if e > 0 else 0
        els, xyz, step = _tetra_points(struct, N + 4 * s, t_out, e_out, term, min_nb)
        cels, cxyz, _ = _tetra_points(struct, N, tu, e, term, min_nb)
        core = {tuple(np.round(p, 2)) for p in cxyz + s * step}
        is_shell = np.array([tuple(np.round(p, 2)) not in core for p in xyz])
    else:
        els, xyz, _ = _tetra_points(struct, N, tu, e, term, min_nb)
        is_shell = np.zeros(len(els), bool)
    order = sorted(range(len(els)), key=lambda n: (els[n] != ea, n))
    xyz, els, is_shell = xyz[order], [els[n] for n in order], is_shell[order]
    if tu == (0, 0, 0, 0) and e == 0:
        tag = "tetra_N%d" % N
    elif len(set(tu)) == 1:
        tag = "trunc_N%d_t%d" % (N, tu[0])
    else:
        tag = "trunc_N%d_t%d-%d-%d-%d" % ((N,) + tu)
    if e:
        tag += "_e%d" % e
    if term != ea:
        tag += "_%sterm" % term
    if min_nb != 4:
        tag += "_m%d" % min_nb
    c = Cluster(els, xyz, tag)
    c.shell = is_shell
    return c


# ------------------------------------------------------------------ cuts from the bulk
def _bulk(struct, centre, radius, with_site=False):
    """All atoms of the crystal within `radius` of `centre` (Cartesian), relative to centre.
    With with_site=True, also returns the CIF site index of each atom."""
    L = struct.lattice
    inv = np.linalg.inv(L)
    est = 4.19 * radius ** 3 / struct.volume * len(struct.els)
    if est > MAX_ATOMS * 2.5:
        raise BuildError("This would need about %d atoms, which is too large. Choose a smaller size." % est)
    cf = centre @ inv
    rng = []
    for ax in range(3):
        spacing = 1.0 / np.linalg.norm(inv[:, ax])
        n = int(math.ceil(radius / spacing)) + 1
        base = int(math.floor(cf[ax]))
        rng.append(np.arange(base - n, base + n + 1))
    cells = np.array(np.meshgrid(*rng, indexing="ij")).reshape(3, -1).T
    xyz_parts, el_parts, site_parts = [], [], []
    for f, el, si in zip(struct.frac, struct.els, struct.site_of):
        p = (cells + f) @ L - centre
        keep = np.einsum("ij,ij->i", p, p) <= (radius + 1e-6) ** 2
        xyz_parts.append(p[keep])
        el_parts += [el] * int(keep.sum())
        site_parts += [si] * int(keep.sum())
    if with_site:
        return el_parts, np.vstack(xyz_parts), site_parts
    return el_parts, np.vstack(xyz_parts)


def centre_cart(struct, centre):
    """centre = site index, or a fractional (x, y, z) tuple."""
    if isinstance(centre, (int, np.integer)):
        if not 0 <= centre < len(struct.sites):
            centre = 0
        return struct.cart(struct.sites[centre][2])
    return struct.cart(np.array(centre, float))


def _centre_label(struct, centre):
    if isinstance(centre, (int, np.integer)):
        return "" if centre == 0 else "_c%s" % struct.sites[centre][1]
    return "_c%.3g-%.3g-%.3g" % tuple(centre)


def hkl_normal(struct, hkl):
    n = np.linalg.inv(struct.lattice) @ np.asarray(hkl, float)
    return n / np.linalg.norm(n)


def equivalent_hkl(struct, hkl):
    """Symmetry-equivalent Miller indices (point-group part of the symops)."""
    out = []
    h = np.asarray(hkl, float)
    for R, _t in struct.symops:
        try:
            g = h @ np.linalg.inv(R)
        except np.linalg.LinAlgError:
            continue
        g = np.round(g, 6) + 0.0
        if not any(np.allclose(g, o, atol=1e-4) for o in out):
            out.append(g)
    return out


_SPHERE_DIRS = None


def _bounded(normals):
    global _SPHERE_DIRS
    if _SPHERE_DIRS is None:
        k = np.arange(3000) + 0.5
        phi = np.arccos(1 - 2 * k / 3000)
        th = np.pi * (1 + 5 ** 0.5) * k
        _SPHERE_DIRS = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    return bool(((_SPHERE_DIRS @ np.asarray(normals).T).max(1) > 1e-6).all())


def poly_vertices(normals, dists):
    normals, dists = np.asarray(normals, float), np.asarray(dists, float)
    verts = []
    for i, j, k in itertools.combinations(range(len(normals)), 3):
        A = normals[[i, j, k]]
        if abs(np.linalg.det(A)) < 1e-8:
            continue
        v = np.linalg.solve(A, dists[[i, j, k]])
        if (normals @ v <= dists + 1e-6).all():
            verts.append(v)
    return np.array(verts)


def cut_planes(struct, centre, normals, dists, tol=1e-4):
    normals, dists = np.asarray(normals, float), np.asarray(dists, float)
    if len(normals) < 4 or not _bounded(normals):
        raise BuildError("These facets do not enclose a volume. Add more facets "
                         "(or tick 'add symmetry-equivalent facets').")
    if (dists <= 0).any():
        raise BuildError("Facet distances must be larger than zero.")
    verts = poly_vertices(normals, dists)
    if len(verts) < 4:
        raise BuildError("These facets do not enclose a volume.")
    radius = float(np.linalg.norm(verts, axis=1).max())
    els, xyz = _bulk(struct, centre, radius)
    keep = (xyz @ normals.T <= dists + tol).all(1)
    return [e for e, k in zip(els, keep) if k], xyz[keep]


def parse_facets(text):
    """Lines of 'h k l distance' (distance in Angstrom from the centre)."""
    out = []
    for raw in text.replace(";", "\n").splitlines():
        line = raw.split("#")[0].replace(",", " ").replace("(", " ").replace(")", " ").strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 4:
            raise BuildError("Each facet line needs four numbers: h k l distance.\nProblem line: %r" % raw.strip())
        try:
            h, k, l, d = [float(p) for p in parts]
        except ValueError:
            raise BuildError("Cannot read this facet line: %r" % raw.strip())
        if h == k == l == 0:
            raise BuildError("(0 0 0) is not a valid facet.")
        out.append(((h, k, l), d))
    if not out:
        raise BuildError("Type at least one facet line: h k l distance.")
    return out


def _fmt(x):
    s = ("%.2f" % x).rstrip("0").rstrip(".")
    return s if "." in s else s + ".0"


def _cut(struct, shape, p, c, grow=0.0):
    """Atoms of a cut shape; `grow` (Angstrom) moves every face outward."""
    fam = lambda hkl: [hkl_normal(struct, g) for g in equivalent_hkl(struct, hkl)]
    if shape == "sphere":
        R = float(p["diameter"]) * 10 / 2 + grow
        if R <= 0:
            raise BuildError("The diameter must be larger than zero.")
        els, xyz = _bulk(struct, c, R)
        tag = "sphere_D%snm" % _fmt(float(p["diameter"]))
    elif shape == "cube":
        h = float(p["edge"]) * 10 / 2 + grow
        n = [hkl_normal(struct, v) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
        els, xyz = cut_planes(struct, c, n, [h] * 6)
        tag = "cube_L%snm" % _fmt(float(p["edge"]))
    elif shape == "octa":
        d = float(p["edge"]) * 10 / math.sqrt(6) + grow
        n = [hkl_normal(struct, v) for v in itertools.product((1, -1), repeat=3)]
        els, xyz = cut_planes(struct, c, n, [d] * 8)
        tag = "octa_L%snm" % _fmt(float(p["edge"]))
    elif shape == "cubo":
        h = float(p["width"]) * 10 / 2
        ratio = float(p["ratio"])
        n = [hkl_normal(struct, v) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
        n += [hkl_normal(struct, v) for v in itertools.product((1, -1), repeat=3)]
        els, xyz = cut_planes(struct, c, n, [h + grow] * 6 + [h * ratio + grow] * 8)
        tag = "cubo_W%snm_r%s" % (_fmt(float(p["width"])), _fmt(ratio))
    elif shape == "prism":
        r = float(p["diameter"]) * 10 / 2 + grow
        half = float(p["length"]) * 10 / 2 + grow
        L = struct.lattice
        if struct.system == "cubic":
            axis = np.array([1.0, 1.0, 1.0]) / math.sqrt(3)
            v0 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2)
        else:
            axis = L[2] / np.linalg.norm(L[2])
            v0 = hkl_normal(struct, (1, 0, 0))
            v0 = v0 - axis * (v0 @ axis)
            v0 /= np.linalg.norm(v0)
        w = np.cross(axis, v0)
        n = [math.cos(a) * v0 + math.sin(a) * w for a in np.radians(np.arange(0, 360, 60))]
        n += [axis, -axis]
        els, xyz = cut_planes(struct, c, n, [r] * 6 + [half] * 2)
        tag = "prism_D%snm_L%snm" % (_fmt(float(p["diameter"])), _fmt(float(p["length"])))
    elif shape == "facets":
        normals, dists = [], []
        for hkl, d in parse_facets(p["facets"]):
            for nn in (fam(hkl) if p.get("symmetry", True) else [hkl_normal(struct, hkl)]):
                normals.append(nn)
                dists.append(d + grow)
        els, xyz = cut_planes(struct, c, normals, dists)
        tag = "facets_%s" % (p.get("name") or "custom")
    elif shape == "platelet":
        from . import shapes
        els, xyz, tag = shapes.platelet(struct, p, c)
        if grow > 0:
            raise BuildError("Core/shell is not available for platelets; use a sphere, rod or facet shape.")
    elif shape == "wulff":
        from . import shapes
        els, xyz, tag = shapes.wulff(struct, p, c, grow)
    else:
        raise BuildError("Unknown shape: %s" % shape)
    return els, xyz, tag


def build_cut(struct, shape, p, centre=0, shell=0.0):
    """Shapes cut from the bulk. Sizes in p are in nanometres unless noted.
    shell (Angstrom) > 0: the shape is enlarged by `shell` on every face and
    the atoms outside the original shape are marked as shell."""
    c = centre_cart(struct, centre)
    els, xyz, tag = _cut(struct, shape, p, c, grow=shell)
    is_shell = np.zeros(len(els), bool)
    if shell > 0:
        cels, cxyz, _ = _cut(struct, shape, p, c)
        core = {tuple(np.round(q, 2)) for q in cxyz}
        is_shell = np.array([tuple(np.round(q, 2)) not in core for q in xyz])
    _check_size(len(els))
    order = {e: k for k, e in enumerate(struct.elements)}
    idx = sorted(range(len(els)), key=lambda n: order[els[n]])
    cl = Cluster([els[n] for n in idx], xyz[idx], tag + _centre_label(struct, centre))
    cl.shell = is_shell[idx]
    return cl


def _check_size(n):
    if n > MAX_ATOMS:
        raise BuildError("This model would have %d atoms (limit %d). Choose a smaller size." % (n, MAX_ATOMS))
    if n == 0:
        raise BuildError("No atoms fall inside this shape. Choose a larger size.")


# ------------------------------------------------------------------ perovskite nanocube
def perovskite_roles(struct):
    """(A, B, X) element names if this is an ABX3 perovskite-type structure, else None."""
    els = struct.elements
    if len(els) != 3:
        return None
    cnt = {e: struct.els.count(e) for e in els}
    m = min(cnt.values())
    xs = [e for e in els if cnt[e] == 3 * m]
    rest = [e for e in els if cnt[e] == m]
    if len(xs) != 1 or len(rest) != 2:
        return None
    X = xs[0]
    near = {}
    for e in rest:
        f = struct.frac[struct.els.index(e)]
        ee, pp = _bulk(struct, struct.cart(f), 5.5)
        d = [np.linalg.norm(q) for q, x in zip(pp, ee) if x == X]
        near[e] = min(d) if d else 99
    B = min(rest, key=lambda e: near[e])
    A = [e for e in rest if e != B][0]
    return A, B, X


def build_pcube(struct, n, term="AX", shell=0):
    """Perovskite nanocube with n BX6 octahedra per edge.
    term 'AX'  : outer layer is AX (CsBr): A atoms on the surface.
    term 'BX2' : outer layer is BX2 (PbBr2): the octahedra are outermost.
    Works for cubic and for tilted (orthorhombic, tetragonal) perovskites;
    the cube follows the pseudo-cubic B-B directions."""
    roles = perovskite_roles(struct)
    if not roles:
        raise BuildError("Perovskite cubes need an ABX3 perovskite structure (three elements, 1:1:3).")
    A, B, X = roles
    n, s = int(n), int(shell)
    if n < 1:
        raise BuildError("The cube needs at least 1 octahedron per edge.")
    nt = n + 2 * s
    fB = struct.frac[struct.els.index(B)]
    c0 = struct.cart(fB)
    ee, pp = _bulk(struct, c0, 9.0)
    bb = np.array([q for q, e in zip(pp, ee) if e == B and np.linalg.norm(q) > 0.5])
    d = np.linalg.norm(bb, axis=1)
    near = bb[d < d.min() * 1.25]
    v1 = near[0]
    rest = [v for v in near if abs(v @ v1) < 0.5 * np.linalg.norm(v) * np.linalg.norm(v1)]
    if len(rest) < 2:
        raise BuildError("Could not find the pseudo-cubic B–B directions of this structure.")
    v2 = rest[0]
    v3 = [v for v in rest if abs(v @ v2) < 0.5 * np.linalg.norm(v) * np.linalg.norm(v2)][0]
    H = np.array([v1, v2, v3]).T / 2.0                      # columns: half B-B vectors
    centre = c0 + (H.sum(1) if nt % 2 == 0 else 0)
    radius = (nt + 2) * d.min() * math.sqrt(3) / 2 + 2
    els, xyz = _bulk(struct, centre, radius)
    q = np.rint(np.linalg.solve(H, xyz.T).T).astype(int)
    m = np.abs(q).max(1)
    lim_B = nt - 1
    keep = np.zeros(len(els), bool)
    for i, e in enumerate(els):
        if e == B:
            keep[i] = m[i] <= lim_B
        elif e == X:
            keep[i] = m[i] <= nt
        else:
            keep[i] = m[i] <= (nt if term == "AX" else nt - 2)
    els = [e for e, k in zip(els, keep) if k]
    xyz, q = xyz[keep], q[keep]
    is_shell = np.zeros(len(els), bool)
    if s > 0:
        mm = np.abs(q).max(1)
        for i, e in enumerate(els):
            lim = n - 1 if e == B else (n if e == X else (n if term == "AX" else n - 2))
            is_shell[i] = mm[i] > lim
    _check_size(len(els))
    order = {e: k for k, e in enumerate(struct.elements)}
    idx = sorted(range(len(els)), key=lambda k: order[els[k]])
    cl = Cluster([els[k] for k in idx], xyz[idx], "pcube_n%d_%s%sterm" % (n, *(
        (A, X) if term == "AX" else (B, X + "2"))))
    cl.shell = is_shell[idx]
    return cl


# ------------------------------------------------------------------ unit cells
def build_supercell(struct, na, nb, nc, table, boundary=True, neighbours=True):
    """na x nb x nc cells. Real atoms: exactly the cell contents.
    Display-only atoms (like VESTA): copies on the far faces, edges and
    corners (boundary) and atoms outside bonded to atoms inside (neighbours)."""
    na, nb, nc = int(na), int(nb), int(nc)
    if min(na, nb, nc) < 1:
        raise BuildError("The number of cells must be at least 1.")
    n = np.array([na, nb, nc])
    if len(struct.els) * na * nb * nc > MAX_ATOMS:
        raise BuildError("This supercell is too large.")
    L = struct.lattice
    tol = 1e-3
    els, frac, kind = [], [], []                            # kind 0 real, 1 boundary, 2 outside
    for i, j, k in itertools.product(range(-1, na + 1), range(-1, nb + 1), range(-1, nc + 1)):
        for f, el in zip(struct.frac, struct.els):
            g = f + (i, j, k)
            if ((g >= -tol) & (g < n - tol)).all():
                kd = 0
            elif ((g >= -tol) & (g <= n + tol)).all():
                kd = 1
            else:
                kd = 2
            els.append(el)
            frac.append(g)
            kind.append(kd)
    xyz = np.array(frac) @ L
    kind = np.array(kind)
    show = kind == 0
    if boundary:
        show |= kind == 1
    if neighbours:
        pairs = find_pairs(xyz, els, table)
        inner = show.copy()
        for a, b in pairs:
            if inner[a] and kind[b] != 0:
                show[b] = True
            if inner[b] and kind[a] != 0:
                show[a] = True
    lines = []
    for ax in range(3):
        o1, o2 = [(ax + 1) % 3, (ax + 2) % 3]
        for u in range(n[o1] + 1):
            for v in range(n[o2] + 1):
                start = u * L[o1] + v * L[o2]
                lines.append([start, start + n[ax] * L[ax]])
    order = {e: k for k, e in enumerate(struct.elements)}
    idx = [m for m in sorted(range(len(els)), key=lambda m: (kind[m] != 0, order[els[m]])) if show[m]]
    c = Cluster([els[m] for m in idx], xyz[idx], "cell_%dx%dx%d" % (na, nb, nc), np.array(lines),
                real=kind[idx] == 0)
    c.box = L * n[:, None]
    return c


# ------------------------------------------------------------------ extras
def apply_shell_elements(c, struct, shell_struct):
    """Renames shell atoms: cation -> shell cation, anion -> shell anion
    (or by element order if the oxidation states are not known)."""
    if not c.shell.any():
        return
    core_els = struct.elements
    sh_els = shell_struct.elements
    if len(core_els) != len(sh_els):
        raise BuildError("The shell structure must have as many elements as the core (%d)." % len(core_els))

    def roles(els, ox):
        an = [e for e in els if is_anion(e, ox)]
        ca = [e for e in els if not is_anion(e, ox)]
        return ca + an if len(an) and len(ca) else list(els)

    m = dict(zip(roles(core_els, struct.oxidation), roles(sh_els, shell_struct.oxidation)))
    c.els = [m[e] if s else e for e, s in zip(c.els, c.shell)]
    rank = {e: k for k, e in enumerate(list(dict.fromkeys(core_els + sh_els)))}
    idx = sorted(range(len(c.els)), key=lambda k: (rank[c.els[k]], k))
    c.els, c.xyz = [c.els[k] for k in idx], c.xyz[idx]
    c.real, c.shell = c.real[idx], c.shell[idx]


def apply_doping(c, dope_from, dope_to, fraction, where="all", seed=1):
    """Replaces a random `fraction` of the `dope_from` atoms by `dope_to`.
    where: all, surface, interior, core, shell."""
    if not dope_from or not dope_to or fraction <= 0:
        return 0
    cand = np.array([i for i, e in enumerate(c.els) if e == dope_from and c.real[i]], int)
    if not len(cand):
        raise BuildError("There is no %s in this model to replace." % dope_from)
    if where in ("surface", "interior"):
        full = int(c.coord[cand].max()) if len(c.coord) else 0
        surf = c.coord[cand] < full
        cand = cand[surf] if where == "surface" else cand[~surf]
    elif where == "core":
        cand = cand[~c.shell[cand]]
    elif where == "shell":
        cand = cand[c.shell[cand]]
    k = int(round(fraction * len(cand)))
    if k == 0:
        return 0
    rng = np.random.default_rng(int(seed))
    for i in rng.choice(cand, size=k, replace=False):
        c.els[i] = dope_to
    return k


def build(struct, shape, p, table=None, shell_struct=None):
    """One entry point for the app. p is a dict of parameters."""
    table = table or table_for(struct)
    shell = p.get("shell", 0) if shell_struct is not None else 0
    if shape == "tetra":
        c = build_tetra(struct, p["N"], p.get("t", 0), p.get("e", 0), p.get("term"), int(p.get("min_nb", 4)),
                        shell=int(shell))
    elif shape == "pcube":
        c = build_pcube(struct, p["n"], p.get("pterm", "AX"), shell=int(shell))
    elif shape == "supercell":
        c = build_supercell(struct, p["na"], p["nb"], p["nc"], table, p.get("boundary", True),
                            p.get("neighbours", True))
    elif shape in ("icosa", "deca"):
        from . import shapes
        els, xyz, tag = (shapes.icosahedron(struct, p["shells"]) if shape == "icosa"
                         else shapes.decahedron(struct, p["n"]))
        _check_size(len(els))
        c = Cluster(els, xyz, tag)
        shell = 0
    elif shape == "dotrod":
        from . import shapes
        c = shapes.dot_in_rod(struct, shell_struct, p)
        _check_size(len(c.els))
        table.set_context(list(dict.fromkeys(struct.elements + shell_struct.elements)),
                          dict(shell_struct.oxidation, **struct.oxidation))
        shell = 0
    else:
        c = build_cut(struct, shape, p, p.get("centre", 0), shell=float(shell) * 10)
    if getattr(struct, "stacking", ""):
        c.tag += "_stack" + struct.stacking
    if shell and c.shell.any():
        apply_shell_elements(c, struct, shell_struct)
        c.tag += "_shell%s%s" % ("".join(shell_struct.elements),
                                 ("%dML" % int(shell)) if shape in ("tetra", "pcube") else (_fmt(float(shell)) + "nm"))
        table.set_context(list(dict.fromkeys(struct.elements + shell_struct.elements)),
                          dict(shell_struct.oxidation, **struct.oxidation))
    mb = int(p.get("prune", 0))
    if mb > 0 and shape not in ("supercell",):
        before = len(c.els)
        keep = prune_mask(c.els, c.xyz, table, mb)
        c.subset(keep)
        if not c.els:
            raise BuildError("Every atom was removed by the 'minimum bonds' rule. Lower it or enlarge the shape.")
        if before != len(c.els):
            c.note = "%d under-coordinated atoms removed." % (before - len(c.els))
    cp = p.get("caps")
    if cp and (cp.get("cation") or cp.get("anion")):
        from . import shapes
        k = shapes.passivate(c, struct, table, cp.get("cation", ""), cp.get("anion", ""))
        if k:
            c.tag += "_cap" + "".join(x for x in (cp.get("cation", ""), cp.get("anion", "")) if x)
            els = list(dict.fromkeys(table.elements + [e for e in (cp.get("cation"), cp.get("anion")) if e]))
            table.set_context(els, table.oxidation)
            c.note = (c.note + "\n" if c.note else "") + "%d capping atoms added on dangling bonds." % k
    shift = c.real_xyz.mean(0)
    c.xyz = c.xyz - shift
    c.origin = -shift                                       # where the cell origin went
    if len(c.cell_lines):
        c.cell_lines = c.cell_lines - shift
    sc = float(p.get("scale", 100.0))
    if abs(sc - 100.0) > 1e-9:
        c.xyz *= sc / 100.0
        c.cell_lines = c.cell_lines * sc / 100.0
        if c.box is not None:
            c.box = c.box * sc / 100.0
            c.origin = c.origin * sc / 100.0
        txt = _fmt(sc)
        c.tag += "_x" + (txt[:-2] if txt.endswith(".0") else txt)
    c.set_bonds(table)
    dp = p.get("dope")
    if dp and dp.get("to") and float(dp.get("frac", 0)) > 0:
        k = apply_doping(c, dp["from"], dp["to"], float(dp["frac"]), dp.get("where", "all"), dp.get("seed", 1))
        if k:
            c.tag += "_%s%s%spc" % (dp["to"], "" if dp.get("where", "all") == "all" else dp["where"][:4],
                                    _fmt(100 * float(dp["frac"])).replace(".0", ""))
            if dp.get("seed", 1) != 1:
                c.tag += "_seed%d" % int(dp["seed"])
            els = list(dict.fromkeys(table.elements + [dp["to"]]))
            table.set_context(els, table.oxidation)
            c.set_bonds(table)
            c.note = (c.note + "\n" if c.note else "") + "%d %s replaced by %s (random, seed %d)." % (
                k, dp["from"], dp["to"], int(dp.get("seed", 1)))
    return c


# ------------------------------------------------------------------ deleting atoms
def parse_hkl(text):
    """'1 1 0', '110', '(1 -1 0)', '1,1,0' or '1-10' -> (h, k, l) floats."""
    import re
    t = str(text).strip()
    nums = re.findall(r"-?\d+(?:\.\d+)?", t.replace(",", " "))
    if len(nums) != 3:
        nums = re.findall(r"-?\d", t)
    if len(nums) != 3:
        raise BuildError("Type a plane as three numbers h k l, for example 1 1 0 or 1-10.")
    hkl = tuple(float(x) for x in nums)
    if not any(hkl):
        raise BuildError("(0 0 0) is not a plane.")
    return hkl


def hkl_label(hkl):
    return "".join(("%d" % v if float(v).is_integer() else "%g" % v) for v in hkl)


def apply_edits(base, edits, normal_of, table):
    """Applies a list of deletions to a copy of `base`.
    edits: {"type": "atoms", "keys": [[x, y, z], ...]}   delete these atoms
           {"type": "plane", "hkl": [h, k, l], "d": dist, "side": "beyond" | "behind"}
               delete every atom beyond (n.r > d) or behind (n.r < d) the plane,
               d in Angstrom from the model centre.
    Returns (cluster, number of listed atoms that were not found)."""
    c = copy.deepcopy(base)
    n = len(c.els)
    keep = np.ones(n, bool)
    index = {tuple(np.round(q, 2)): i for i, q in enumerate(c.xyz)}
    missing, n_del, cuts = 0, 0, []
    for ed in edits:
        if ed["type"] == "atoms":
            for k in ed["keys"]:
                i = index.get(tuple(np.round(np.asarray(k, float), 2)))
                if i is None or not keep[i]:
                    missing += 1
                    continue
                keep[i] = False
                n_del += int(c.real[i])
        elif ed["type"] == "plane":
            nv = normal_of(ed["hkl"])
            d = c.xyz @ nv
            gone = (d > ed["d"] + 1e-3) if ed.get("side", "beyond") == "beyond" else (d < ed["d"] - 1e-3)
            gone &= keep
            keep &= ~gone
            dtxt = _fmt(float(ed["d"]))
            dtxt = dtxt[:-2] if dtxt.endswith(".0") else dtxt
            cuts.append("%s%sat%sA" % ("" if ed.get("side", "beyond") == "beyond" else "back",
                                      hkl_label(ed["hkl"]), dtxt))
    if not (keep & c.real).any():
        raise BuildError("These deletions would remove every atom.")
    removed = int((~keep & c.real).sum())
    c.subset(keep)
    if n_del:
        c.tag += "_del%d" % n_del
    for ct in cuts:
        c.tag += "_cut" + ct
    c.set_bonds(table)
    if removed:
        c.note = (c.note + "\n" if c.note else "") + "%d atoms deleted by hand or by plane cuts." % removed
    return c, missing


# ------------------------------------------------------------------ pair distances
def pair_distribution(cluster, rmax=30.0, dr=0.02, sigma=0.08):
    """Broadened pair-distance distribution, weighted by atomic numbers.
    A quick look at where the peaks fall - not a substitute for a real PDF
    calculation (no baseline, no Q-resolution or termination effects)."""
    xyz = cluster.real_xyz
    z = np.array([max(info(e)[0], 1) for e in cluster.real_els], float)
    n = len(xyz)
    edges = np.arange(0, rmax + dr, dr)
    hist = np.zeros(len(edges) - 1)
    for s in range(0, n, 300):
        d = np.linalg.norm(xyz[s:s + 300, None] - xyz[None], axis=2)
        w = z[s:s + 300, None] * z[None]
        m = (d > 0.1) & (d < rmax)
        h, _ = np.histogram(d[m], bins=edges, weights=w[m])
        hist += h
    r = 0.5 * (edges[1:] + edges[:-1])
    k = np.arange(-int(4 * sigma / dr), int(4 * sigma / dr) + 1) * dr
    g = np.exp(-0.5 * (k / sigma) ** 2)
    g /= g.sum() * dr
    y = np.convolve(hist, g, mode="same") / (n * z.mean() ** 2) / r
    return r, y
