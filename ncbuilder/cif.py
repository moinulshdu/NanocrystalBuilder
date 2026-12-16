"""A small CIF reader: unit cell, symmetry operations and atom sites.
No third-party crystallography package is needed."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .elements import clean_symbol

_TOKEN = re.compile(r"""\s*(?:'((?:[^']|'(?=\S))*)'(?=\s|$)|"((?:[^"]|"(?=\S))*)"(?=\s|$)|(\#.*)|(\S+))""")


class CifError(Exception):
    pass


def _tokens(text):
    out, lines, i = [], text.splitlines(), 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            out.append(("q", " ".join(s.strip() for s in buf).strip()))
            i += 1
            continue
        pos = 0
        while True:
            m = _TOKEN.match(line, pos)
            if not m:
                break
            pos = m.end()
            if m.group(3) is not None:
                break
            if m.group(4) is not None:
                out.append(("w", m.group(4)))
            else:
                out.append(("q", m.group(1) if m.group(1) is not None else m.group(2)))
        i += 1
    return out


def _is_tag(tok):
    return tok[0] == "w" and tok[1].startswith("_")


def _is_break(tok):
    return tok[0] == "w" and (tok[1].startswith("_") or tok[1].lower() == "loop_"
                              or tok[1].lower().startswith("data_"))


def parse_blocks(text):
    """Returns [(block name, {tag: value or list of values})]."""
    toks = _tokens(text)
    blocks, cur, i = [], None, 0
    while i < len(toks):
        kind, t = toks[i]
        low = t.lower()
        if kind == "w" and low.startswith("data_"):
            cur = {}
            blocks.append((t[5:], cur))
            i += 1
        elif cur is None:
            i += 1
        elif kind == "w" and low == "loop_":
            i += 1
            tags = []
            while i < len(toks) and _is_tag(toks[i]):
                tags.append(toks[i][1].lower())
                i += 1
            vals = []
            while i < len(toks) and not _is_break(toks[i]):
                vals.append(toks[i][1])
                i += 1
            if tags:
                n = len(vals) // len(tags)
                for k, tag in enumerate(tags):
                    cur[tag] = [vals[r * len(tags) + k] for r in range(n)]
        elif _is_tag(toks[i]):
            if i + 1 < len(toks) and not _is_break(toks[i + 1]):
                cur[low] = toks[i + 1][1]
                i += 2
            else:
                i += 1
        else:
            i += 1
    return blocks


def _num(s, default=None):
    if isinstance(s, list):
        s = s[0] if s else None
    if s is None:
        return default
    s = s.split("(")[0].strip()
    if s in (".", "?", ""):
        return default
    try:
        return float(s)
    except ValueError:
        if "/" in s:
            a, b = s.split("/")
            return float(a) / float(b)
        return default


_TERM = re.compile(r"([+-]?)(\d*\.?\d*(?:/\d+)?)\*?([xyz]?)")


def parse_symop(text):
    """'x-y, -y, z+1/2' -> (3x3 rotation, translation)."""
    parts = text.lower().replace(" ", "").split(",")
    if len(parts) != 3:
        raise CifError("Cannot read symmetry operation: %r" % text)
    R, t = np.zeros((3, 3)), np.zeros(3)
    for r, comp in enumerate(parts):
        for m in _TERM.finditer(comp):
            if not m.group(0):
                continue
            sign = -1.0 if m.group(1) == "-" else 1.0
            num, var = m.group(2), m.group(3)
            val = 1.0
            if num:
                if "/" in num:
                    a, b = num.split("/")
                    val = float(a) / float(b)
                else:
                    val = float(num)
            if var:
                R[r, "xyz".index(var)] += sign * val
            elif num:
                t[r] += sign * val
    return R, t


class Structure:
    """A crystal structure read from one CIF data block."""

    def __init__(self, name, cell, sites, symops, spacegroup="", oxidation=None, warnings=None, source=""):
        self.name = name
        self.cell = tuple(cell)                     # a, b, c, alpha, beta, gamma
        self.sites = sites                          # [(label, element, frac(3), occupancy)]
        self.symops = symops
        self.spacegroup = spacegroup
        self.oxidation = oxidation or {}
        self.warnings = warnings or []
        self.source = source
        self.cod_id = ""                            # COD entry number, from the file name or the file
        self.citation = ""                          # the paper the file comes from, as one line
        a, b, c, al, be, ga = self.cell
        al, be, ga = np.radians([al, be, ga])
        cx = c * np.cos(be)
        cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
        cz = np.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
        self.lattice = np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0], [cx, cy, cz]])
        self.lattice[np.abs(self.lattice) < 1e-12] = 0.0
        self.volume = float(abs(np.linalg.det(self.lattice)))
        self._expand()

    # ---- unit-cell contents
    def _expand(self):
        frac, els, site_of = [], [], []
        for si, (_label, el, f, _occ) in enumerate(self.sites):
            mine = []
            for R, t in self.symops:
                p = (R @ f + t) % 1.0
                p[p > 1 - 2e-3] = 0.0
                dup = False
                for q in mine:
                    d = np.abs(p - q)
                    d = np.minimum(d, 1 - d)
                    if d.max() < 2e-3:
                        dup = True
                        break
                if not dup:
                    mine.append(p)
            frac += mine
            els += [el] * len(mine)
            site_of += [si] * len(mine)
        self.frac = np.array(frac).reshape(-1, 3)
        self.els = els
        self.site_of = site_of

    @property
    def elements(self):
        seen = []
        for e in self.els:
            if e not in seen:
                seen.append(e)
        return seen

    @property
    def system(self):
        a, b, c, al, be, ga = self.cell
        eq = lambda x, y: abs(x - y) < 1e-3 * max(x, y)
        r90 = lambda x: abs(x - 90) < 0.05
        if r90(al) and r90(be) and r90(ga):
            if eq(a, b) and eq(b, c):
                return "cubic"
            if eq(a, b):
                return "tetragonal"
            return "orthorhombic"
        if r90(al) and r90(be) and abs(ga - 120) < 0.05 and eq(a, b):
            return "hexagonal"
        return "other"

    def formula(self):
        return " ".join("%s%d" % (e, self.els.count(e)) for e in self.elements)

    def cart(self, frac):
        return np.asarray(frac, float) @ self.lattice

    def bond_length(self):
        """Shortest distance between two different elements (or any two atoms)."""
        if len(self.frac) == 0:
            return 2.5
        shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
        allf = (self.frac[None] + shifts[:, None]).reshape(-1, 3)
        alle = self.els * len(shifts)
        pc, ac = self.cart(self.frac), self.cart(allf)
        d = np.linalg.norm(pc[:, None] - ac[None], axis=2)
        diff = np.array([[a != b for b in alle] for a in self.els])
        hetero = d[diff & (d > 0.3)]
        if hetero.size:
            return float(hetero.min())
        anyd = d[d > 0.3]
        return float(anyd.min()) if anyd.size else 2.5

    def zincblende(self):
        """If this is a zinc-blende-type structure, returns
        {element: +1 or -1}: the sign of the (1/4,1/4,1/4)a step from that
        element's fcc sublattice to the other one. Otherwise None."""
        if self.system != "cubic" or len(self.els) != 8 or len(self.elements) != 2:
            return None
        fcc = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])

        def same(p, q):
            d = np.abs((p - q) % 1.0)
            return np.minimum(d, 1 - d).max() < 5e-3

        ea, eb = self.elements
        A = [f for f, e in zip(self.frac, self.els) if e == ea]
        B = [f for f, e in zip(self.frac, self.els) if e == eb]
        if len(A) != 4 or len(B) != 4:
            return None
        for sub in (A, B):
            if not all(any(same(sub[0] + s, q) for q in sub) for s in fcc):
                return None
        for sign in (1, -1):
            if any(same(A[0] + sign * 0.25, q) for q in B):
                return {ea: sign, eb: -sign}
        return None

    def bond_report(self, table):
        """Lines describing the bonds around each site, and notes on uneven ones."""
        from . import builder
        lines, notes = [], []
        multi = {e for e in self.elements if sum(1 for s in self.sites if s[1] == e) > 1}
        for label, el, f, _occ in self.sites:
            els, xyz, sids = builder._bulk(self, self.cart(f), max(table.max_cutoff(self.elements), 1.0) + 0.2,
                                           with_site=True)
            found = []
            for e2, q, si in zip(els, xyz, sids):
                d = float(np.linalg.norm(q))
                on, lo, hi = table.rule(el, e2)
                if on and lo <= d <= hi and d > 0.1:
                    found.append((round(d + 1e-9, 3), self.sites[si][0] if e2 in multi else e2, e2))
            if not found:
                lines.append("  %-5s no bonds" % label)
                continue
            groups = {}
            for d, name, _e2 in sorted(found):
                groups[(name, d)] = groups.get((name, d), 0) + 1
            txt = ", ".join("%d×%s %.3f" % (n, name, d) for (name, d), n in groups.items())
            lines.append("  %-5s CN %d: %s Å" % (label, len(found), txt))
            # bonds to different kinds of site (e.g. the two Fe sites of a spinel) may differ by nature;
            # only bonds to one and the same site are expected to be equal
            partners = {name for _, name, _ in found}
            if len(partners) == 1 and len(found) <= 6:
                ds = [d for d, _, _ in found]
                if max(ds) > 1.05 * min(ds):
                    notes.append("the %s–%s bonds around %s are uneven (%.3f to %.3f Å)."
                                 % (el, found[0][2], label, min(ds), max(ds)))
        w = self.wurtzite_ideal_z()
        if w and notes:
            notes.append("for four equal bonds with this c/a, %s would sit at z = %.4f (the file has %.4f). "
                         "Tools › Edit Structure can make a corrected copy." % w)
        return lines, notes

    def wurtzite_ideal_z(self):
        """For a 2H wurtzite cell (2 sites, hexagonal): (anion label, ideal z, file z)."""
        if self.system != "hexagonal" or len(self.sites) != 2 or len(self.els) != 4:
            return None
        (l1, e1, f1, _), (l2, e2, f2, _) = self.sites
        if abs(f1[0] - f2[0]) > 1e-3 or abs(f1[1] - f2[1]) > 1e-3:
            return None
        a, c = self.cell[0], self.cell[2]
        u = 0.25 + (a / c) ** 2 / 3
        return (l2, (f1[2] + u) % 1.0, f2[2])

    def summary(self, table=None):
        a, b, c, al, be, ga = self.cell
        lines = ["%s" % self.name,
                 "Space group: %s   (%s)" % (self.spacegroup or "not given", self.system),
                 "a = %.4f   b = %.4f   c = %.4f Å" % (a, b, c),
                 "α = %.2f   β = %.2f   γ = %.2f°" % (al, be, ga),
                 "Cell volume: %.2f Å³" % self.volume,
                 "Cell contents: %s  (%d atoms)" % (self.formula(), len(self.els)),
                 "Shortest bond: %.3f Å" % self.bond_length(),
                 "Sites:"]
        for label, el, f, occ in self.sites:
            lines.append("  %-5s %-3s %7.4f %7.4f %7.4f  occ %.2f" % (label, el, f[0], f[1], f[2], occ))
        notes = []
        if table is not None:
            bl, notes = self.bond_report(table)
            lines.append("Bonds around each site:")
            lines += bl
        if self.zincblende():
            lines.append("Zinc-blende type: exact tetrahedra available.")
        for w in self.warnings + notes:
            lines.append("Note: " + w)
        return "\n".join(lines)


def _first(block, *tags):
    for t in tags:
        if t in block:
            return block[t]
    return None


def structure_from_block(name, block, source=""):
    warnings = []
    cell = [_num(block.get("_cell_length_" + x)) for x in "abc"] + \
           [_num(block.get("_cell_angle_" + x), 90.0) for x in ("alpha", "beta", "gamma")]
    if None in cell[:3]:
        raise CifError("The unit cell lengths are missing.")
    xs = _first(block, "_atom_site_fract_x")
    if not isinstance(xs, list) or not xs:
        raise CifError("No atom sites with fractional coordinates were found.")
    n = len(xs)
    labels = _first(block, "_atom_site_label") or ["X%d" % (i + 1) for i in range(n)]
    types = _first(block, "_atom_site_type_symbol") or labels
    occs = _first(block, "_atom_site_occupancy") or ["1"] * n
    sites = []
    for i in range(n):
        f = np.array([_num(block["_atom_site_fract_" + ax][i], 0.0) for ax in "xyz"])
        occ = _num(occs[i], 1.0)
        if occ < 0.999:
            warnings.append("site %s has occupancy %.2f; it is treated as fully occupied." % (labels[i], occ))
        sites.append((labels[i], clean_symbol(types[i]), f, occ))
    ops = _first(block, "_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz")
    if isinstance(ops, str):
        ops = [ops]
    if ops:
        symops = [parse_symop(o) for o in ops]
    else:
        symops = [(np.eye(3), np.zeros(3))]
        warnings.append("no symmetry operations in the file; the listed atoms are used as they are (P1).")
    sg = _first(block, "_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_h-m") or ""
    if isinstance(sg, list):
        sg = sg[0]
    oxidation = {}
    ts, ox = block.get("_atom_type_symbol"), block.get("_atom_type_oxidation_number")
    if isinstance(ts, list) and isinstance(ox, list):
        for t, o in zip(ts, ox):
            v = _num(o)
            if v is not None:
                oxidation[clean_symbol(t)] = v
    common = None
    for tag in ("_chemical_name_common", "_chemical_name_mineral", "_chemical_formula_structural",
                "_chemical_formula_sum"):
        v = block.get(tag)
        if isinstance(v, list):
            v = v[0] if v else None
        if v and str(v).strip() not in ("?", "."):
            common = " ".join(str(v).split())
            break
    common = common or name
    if isinstance(common, list):
        common = common[0]
    stype = block.get("_chemical_name_structure_type")
    if isinstance(stype, str) and "6H" in stype:
        warnings.append("this is a 6H polytype cell (%s), not the common 2H wurtzite cell." % stype)
    st = Structure(str(common), cell, sites, symops, sg, oxidation, warnings, source)
    code = block.get("_cod_database_code")
    if isinstance(code, str) and code.strip().isdigit():
        st.cod_id = code.strip()
    st.citation = citation_text(block)
    return st


def _one(block, tag):
    v = block.get(tag)
    if isinstance(v, list):
        v = v[0] if v else None
    if v is None or str(v).strip() in ("?", "."):
        return ""
    return " ".join(str(v).split())


def citation_text(block):
    """'Authors (year). Title. Journal volume, pages. doi' from the CIF's publication tags."""
    names = block.get("_publ_author_name") or []
    if isinstance(names, str):
        names = [names]
    names = [" ".join(n.split()) for n in names if n.strip() not in ("?", ".")]
    if len(names) > 3:
        who = names[0] + " et al."
    else:
        who = "; ".join(names)
    year, journal = _one(block, "_journal_year"), _one(block, "_journal_name_full")
    vol, page = _one(block, "_journal_volume"), _one(block, "_journal_page_first")
    title, doi = _one(block, "_publ_section_title"), _one(block, "_journal_paper_doi")
    if not (who or journal):
        return ""
    parts = [who + (" (%s)" % year if year else "")]
    if title:
        parts.append(title.rstrip("."))
    if journal:
        parts.append(journal + (" " + vol if vol else "") + (", " + page if page else ""))
    if doi:
        parts.append("doi:" + doi)
    return ". ".join(p for p in parts if p) + "."


COD_RE = re.compile(r"COD(?:[_ -]?ID)?[_ -]?(\d{7})", re.I)


def cod_id_from_name(path):
    m = COD_RE.search(Path(path).stem)
    return m.group(1) if m else ""


def cod_url(cod_id):
    return "https://www.crystallography.net/cod/%s.html" % cod_id


def read_cif(path):
    """Returns a list of Structure objects, one per data block that has atoms."""
    path = Path(path)
    text = path.read_text(encoding="utf-8", errors="replace")
    out, errors = [], []
    for name, block in parse_blocks(text):
        try:
            out.append(structure_from_block(name, block, str(path)))
        except CifError as e:
            errors.append(str(e))
    if not out:
        raise CifError(errors[0] if errors else "No data block was found in this file.")
    from_name = cod_id_from_name(path)
    if from_name:
        out[0].cod_id = from_name
    if len(out) > 1:
        out[0].warnings.append("the file holds %d structures; the first one is used." % len(out))
    return out


def symop_text(R, t):
    out = []
    for r in range(3):
        parts = ""
        for k, v in enumerate("xyz"):
            if abs(R[r, k]) > 1e-9:
                parts += ("-" if R[r, k] < 0 else "+") + v
        tt = t[r] % 1.0
        if tt > 1e-6:
            from fractions import Fraction
            parts += "+" + str(Fraction(tt).limit_denominator(12))
        out.append(parts.lstrip("+") or "0")
    return ", ".join(out)


def write_cif(struct, path, note=""):
    """Writes a structure (cell, symmetry operations, sites) as a CIF file."""
    a, b, c, al, be, ga = struct.cell
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        if note:
            for line in note.splitlines():
                f.write("# %s\n" % line)
        f.write("data_%s\n" % "".join(ch if ch.isalnum() else "_" for ch in struct.name)[:40])
        f.write("_chemical_name_common '%s'\n" % struct.name.replace("'", ""))
        for k, v in zip(("a", "b", "c"), (a, b, c)):
            f.write("_cell_length_%s %.5f\n" % (k, v))
        for k, v in zip(("alpha", "beta", "gamma"), (al, be, ga)):
            f.write("_cell_angle_%s %.4f\n" % (k, v))
        if struct.spacegroup:
            f.write("_space_group_name_H-M_alt '%s'\n" % struct.spacegroup)
        f.write("loop_\n_space_group_symop_id\n_space_group_symop_operation_xyz\n")
        for i, (R, t) in enumerate(struct.symops):
            f.write("%d '%s'\n" % (i + 1, symop_text(R, t)))
        if struct.oxidation:
            f.write("loop_\n_atom_type_symbol\n_atom_type_oxidation_number\n")
            for e, o in struct.oxidation.items():
                f.write("%s %g\n" % (e, o))
        f.write("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n"
                "_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n")
        for label, el, fr, occ in struct.sites:
            f.write("%s %s %.6f %.6f %.6f %.3f\n" % (label, el, fr[0], fr[1], fr[2], occ))
