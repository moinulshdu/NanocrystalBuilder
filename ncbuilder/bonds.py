"""Bond rules for each pair of elements, like VESTA's bond table.

A bond is drawn (and counted) between elements A and B when the distance is
between `min` and `max` for that pair and the pair is switched on.

Default rules
  - Only cation-anion pairs are bonded when the structure has both
    (Cd-Se, Pb-Br, Cs-Br, ...). Two cations or two anions are not bonded.
    A structure with no anion (a metal) bonds every pair.
  - max = 1.25 x (covalent radius A + covalent radius B), min = 0.5 A.
These rules only decide which atoms count as bonded neighbours. They never
move an atom.
"""
from __future__ import annotations

import numpy as np

# Covalent radii in Angstrom (Cordero et al., Dalton Trans. 2008).
COVALENT = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03,
    "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42, "Co": 1.38,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42,
    "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Eu": 1.98, "Gd": 1.96, "Er": 1.89, "Yb": 1.87,
    "W": 1.62, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}
ANIONS = {"N", "O", "F", "P", "S", "Cl", "As", "Se", "Br", "Te", "I"}
# Common oxidation states, used when the CIF file gives none (most COD files).
COMMON_OX = {
    "H": [1], "Li": [1], "Na": [1], "K": [1], "Rb": [1], "Cs": [1], "Be": [2], "Mg": [2], "Ca": [2], "Sr": [2],
    "Ba": [2], "Zn": [2], "Cd": [2], "Hg": [2, 1], "Pb": [2, 4], "Sn": [2, 4], "Ge": [4, 2], "Si": [4],
    "B": [3], "Al": [3], "Ga": [3], "In": [3], "Tl": [1, 3], "Sc": [3], "Y": [3], "La": [3], "Bi": [3],
    "Sb": [3, 5], "Ti": [4, 3], "Zr": [4], "Hf": [4], "V": [5, 4, 3], "Nb": [5], "Ta": [5], "Cr": [3, 6],
    "Mo": [6, 4], "W": [6, 4], "Mn": [2, 3, 4], "Fe": [3, 2], "Co": [2, 3], "Ni": [2], "Cu": [1, 2],
    "Ag": [1], "Au": [1, 3], "Ce": [4, 3], "Eu": [3, 2], "Gd": [3], "Er": [3], "Yb": [3],
    "O": [-2], "S": [-2], "Se": [-2], "Te": [-2], "F": [-1], "Cl": [-1], "Br": [-1], "I": [-1],
    "N": [-3], "P": [-3], "As": [-3],
}


def assumed_oxidation(elements, given=None, counts=None):
    """(states, source). Uses the file's states when it has all of them; otherwise
    common states chosen so that the formula `counts` (list of symbols) is neutral,
    allowing one element to take a mixed (average) state such as Fe 8/3 in Fe3O4."""
    import itertools
    els = list(elements)
    if given and all(e in given for e in els):
        return {e: given[e] for e in els}, "file"
    if not any(e in ANIONS for e in els) or any(e not in COMMON_OX for e in els):
        return {}, ""
    n = {e: (counts.count(e) if counts else 1) for e in els}
    choices = [COMMON_OX[e] for e in els]
    for combo in itertools.product(*choices):
        if abs(sum(q * n[e] for q, e in zip(combo, els))) < 1e-9:
            return dict(zip(els, combo)), "assumed"
    for k, e in enumerate(els):                 # one mixed-valence element
        rest = sum(COMMON_OX[x][0] * n[x] for x in els if x != e)
        avg = -rest / n[e] if n[e] else None
        if avg is not None and min(COMMON_OX[e]) - 1e-9 <= avg <= max(COMMON_OX[e]) + 1e-9:
            out = {x: COMMON_OX[x][0] for x in els}
            out[e] = avg
            return out, "assumed"
    return {e: COMMON_OX[e][0] for e in els}, "assumed"


FACTOR = 1.25
MIN_DIST = 0.5


def pair_key(a, b):
    return tuple(sorted((a, b)))


def is_anion(el, oxidation=None):
    if oxidation and el in oxidation:
        return oxidation[el] < 0
    return el in ANIONS


def default_rule(a, b, elements, oxidation=None):
    """[on, min, max] for the pair a-b inside a structure made of `elements`."""
    rmax = round(FACTOR * (COVALENT.get(a, 1.5) + COVALENT.get(b, 1.5)), 2)
    kinds = {is_anion(e, oxidation) for e in elements}
    if len(kinds) == 2:                                   # has both cations and anions
        on = is_anion(a, oxidation) != is_anion(b, oxidation)
    else:
        on = True
    return [bool(on), MIN_DIST, rmax]


class BondTable:
    """Rules keyed by sorted element pairs. Rules set by the user are kept in
    `user` and win over the defaults."""

    def __init__(self, user=None):
        self.user = {}                                    # (a, b) -> [on, min, max]
        for k, v in (user or {}).items():
            a, b = k.split("-") if isinstance(k, str) else k
            self.user[pair_key(a, b)] = [bool(v[0]), float(v[1]), float(v[2])]
        self.elements = []
        self.oxidation = {}

    def set_context(self, elements, oxidation=None):
        """Which elements are present (decides the cation-anion default)."""
        self.elements = list(elements)
        self.oxidation = dict(oxidation or {})

    def rule(self, a, b):
        k = pair_key(a, b)
        if k in self.user:
            return list(self.user[k])
        els = self.elements if (a in self.elements and b in self.elements) else sorted({a, b} | set(self.elements))
        return default_rule(a, b, els, self.oxidation)

    def set_rule(self, a, b, on, rmin, rmax):
        self.user[pair_key(a, b)] = [bool(on), float(rmin), float(rmax)]

    def reset(self, pairs=None):
        if pairs is None:
            self.user = {}
        else:
            for a, b in pairs:
                self.user.pop(pair_key(a, b), None)

    def pairs(self, elements):
        els = sorted(set(elements), key=list(elements).index)
        return [(els[i], els[j]) for i in range(len(els)) for j in range(i, len(els))]

    def max_cutoff(self, elements):
        m = [self.rule(a, b)[2] for a, b in self.pairs(elements) if self.rule(a, b)[0]]
        return max(m) if m else 0.0

    def matrices(self, elements):
        """(codes dict, min matrix, max matrix); max = 0 where not bonded."""
        els = sorted(set(elements))
        code = {e: k for k, e in enumerate(els)}
        n = len(els)
        lo, hi = np.zeros((n, n)), np.zeros((n, n))
        for i, a in enumerate(els):
            for j, b in enumerate(els):
                on, rmin, rmax = self.rule(a, b)
                if on:
                    lo[i, j], hi[i, j] = rmin, rmax
        return code, lo, hi

    def summary(self, elements):
        out = []
        for a, b in self.pairs(elements):
            on, rmin, rmax = self.rule(a, b)
            if on:
                out.append("%s–%s ≤ %.2f Å" % (a, b, rmax))
        return ",  ".join(out) if out else "no bonds"

    def to_json(self):
        return {"%s-%s" % k: v for k, v in self.user.items()}


def table_for(struct, user=None):
    t = BondTable(user)
    t.set_context(struct.elements, struct.oxidation)
    return t


def find_pairs(xyz, els, table):
    """Index pairs (i < j) that are bonded under `table`."""
    xyz = np.asarray(xyz, float)
    n = len(xyz)
    if n < 2:
        return np.zeros((0, 2), int)
    code, lo, hi = table.matrices(els)
    c = np.array([code[e] for e in els])
    cut = hi.max()
    if cut <= 0:
        return np.zeros((0, 2), int)
    return _cell_pairs(xyz, c, lo, hi, max(cut, 1.0))


# half of the 26 neighbour cells (the other half is covered from the other side) plus the cell itself
_HALF = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) > (0, 0, 0)]


def _cell_pairs(xyz, c, lo, hi, cell):
    """Vectorised cell list: every candidate pair is formed with array operations, no Python loop
    over atoms or cells, so tens of thousands of atoms take a fraction of a second."""
    n = len(xyz)
    keys = np.floor((xyz - xyz.min(0)) / cell).astype(np.int64) + 1
    dims = keys.max(0) + 2
    lin = (keys[:, 0] * dims[1] + keys[:, 1]) * dims[2] + keys[:, 2]
    order = np.argsort(lin, kind="stable")
    slin = lin[order]
    out = []
    for s in [(0, 0, 0)] + _HALF:
        t = lin + (s[0] * dims[1] + s[1]) * dims[2] + s[2]
        start = np.searchsorted(slin, t, "left")
        cnt = np.searchsorted(slin, t, "right") - start
        tot = int(cnt.sum())
        if tot == 0:
            continue
        I = np.repeat(np.arange(n), cnt)
        offs = np.repeat(np.cumsum(cnt) - cnt, cnt)
        J = order[np.arange(tot) - offs + np.repeat(start, cnt)]
        if s == (0, 0, 0):
            m = I < J
            I, J = I[m], J[m]
        d = np.sqrt(((xyz[I] - xyz[J]) ** 2).sum(1))
        ci, cj = c[I], c[J]
        h = hi[ci, cj]
        ok = (d >= lo[ci, cj]) & (d <= h) & (h > 0) & (d > 0.1)
        I, J = I[ok], J[ok]
        out.append(np.c_[np.minimum(I, J), np.maximum(I, J)])
    if not out:
        return np.zeros((0, 2), int)
    P = np.vstack(out)
    return P[np.lexsort((P[:, 1], P[:, 0]))]


def coordination(n, pairs):
    return np.bincount(pairs.ravel(), minlength=n) if len(pairs) else np.zeros(n, int)
