"""Shapes and model changes added in version 1.4.

  platelet   flat sheet a whole or half number of monolayers thick
  icosa      Mackay icosahedron (one-element metals)
  deca       pentagonal decahedron (one-element metals)
  wulff      Wulff shape from surface energies
  dotrod     a spherical core of one material inside a rod of another
  stacking   zinc blende / wurtzite / polytype / stacking-fault sequences
  passivate  capping atoms on every dangling bond
"""
from __future__ import annotations

import math

import numpy as np

from .bonds import COVALENT, find_pairs, is_anion

ICO_MAX, DECA_MAX = 15, 30


def _B():
    from . import builder
    return builder


# ------------------------------------------------------------------ box-shaped bulk
def bulk_box(struct, centre, axes, half):
    """Crystal atoms inside the box centre + sum(s_i * half_i * axes_i), |s_i| <= 1.
    axes: 3 orthonormal rows. Returns (els, xyz relative to centre, local coordinates)."""
    B = _B()
    L = struct.lattice
    inv = np.linalg.inv(L)
    axes = np.asarray(axes, float)
    half = np.asarray(half, float)
    corners = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) * half
    cf = (centre + corners @ axes) @ inv
    lo = np.floor(cf.min(0)).astype(int) - 1
    hi = np.ceil(cf.max(0)).astype(int) + 1
    ncell = int(np.prod(hi - lo + 1))
    if ncell * len(struct.els) > B.MAX_ATOMS * 40:
        raise B.BuildError("This shape is too large. Choose a smaller size.")
    cells = np.array(np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij")).reshape(3, -1).T
    els, xyz, loc = [], [], []
    for f, el in zip(struct.frac, struct.els):
        p = (cells + f) @ L - centre
        q = p @ axes.T
        keep = (np.abs(q) <= half + 1e-6).all(1)
        xyz.append(p[keep])
        loc.append(q[keep])
        els += [el] * int(keep.sum())
    return els, np.vstack(xyz), np.vstack(loc)


def plate_axes(struct):
    """(in-plane u, in-plane v, normal n): normal along [001] for cubic, along c otherwise."""
    B = _B()
    n = B.hkl_normal(struct, (0, 0, 1))
    a = struct.lattice[0] / np.linalg.norm(struct.lattice[0])
    u = a - n * (a @ n)
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    return np.array([u, v, n])


def layer_spacing(struct):
    """Monolayer thickness along the platelet normal: a/2 (cubic [001]) or c/2 (along c)."""
    return float(struct.lattice[2] @ plate_axes(struct)[2]) / 2


# ------------------------------------------------------------------ platelet
def platelet(struct, p, centre_xyz):
    B = _B()
    ml = float(p["ml"])
    if ml < 0.5 or abs(ml * 2 - round(ml * 2)) > 1e-6:
        raise B.BuildError("The thickness must be a whole or half number of monolayers (0.5, 1, 1.5, ...).")
    nplanes = int(round(2 * ml))
    lx, ly = float(p["lx"]) * 10, float(p["ly"]) * 10
    if lx <= 0 or ly <= 0:
        raise B.BuildError("The lateral sizes must be larger than zero.")
    axes = plate_axes(struct)
    d = layer_spacing(struct)
    # atomic planes along the normal, found in a thin column around the centre
    span = (nplanes + 4) * d
    els, _x, loc = bulk_box(struct, centre_xyz, axes, [max(struct.cell[:3]), max(struct.cell[:3]), span])
    h = np.round(loc[:, 2], 2)
    planes = sorted(set(h.tolist()))
    comp = {z: frozenset(e for e, hz in zip(els, h) if hz == z) for z in planes}
    cations = [e for e in struct.elements if not is_anion(e, struct.oxidation)] or struct.elements
    outer = p.get("outer") or cations[0]
    best = None
    for i in range(len(planes) - nplanes + 1):
        win = planes[i:i + nplanes]
        if nplanes % 2 == 1 and outer not in comp[win[0]]:
            continue
        if nplanes % 2 == 0 and outer not in comp[win[0]] and outer not in comp[win[-1]]:
            continue
        mid = abs(win[0] + win[-1])
        if best is None or mid < best[0] - 1e-6:
            best = (mid, win[0], win[-1])
    if best is None:
        raise B.BuildError("Could not find %d atomic layers for this structure." % nplanes)
    _, h0, h1 = best
    half_t = (h1 - h0) / 2 + 0.05
    mid = (h0 + h1) / 2
    els, xyz, loc = bulk_box(struct, centre_xyz + mid * axes[2], axes, [lx / 2, ly / 2, half_t])
    tag = "platelet_%sML_%sx%snm" % (_n(ml), _n(p["lx"]), _n(p["ly"]))
    return els, xyz + mid * axes[2], tag


def _n(x):
    s = ("%.2f" % float(x)).rstrip("0").rstrip(".")
    return s


# ------------------------------------------------------------------ twinned metal clusters
def _metal(struct, what):
    B = _B()
    if len(struct.elements) != 1:
        raise B.BuildError("%s are made for one-element metals such as Au, Ag, Pt, Pd or Cu." % what)
    return struct.elements[0], struct.bond_length()


def icosahedron(struct, shells):
    """Mackay icosahedron with `shells` shells around a central atom: 13, 55, 147, 309 ... atoms."""
    B = _B()
    el, d = _metal(struct, "Icosahedra")
    k = int(shells)
    if not 1 <= k <= ICO_MAX:
        raise B.BuildError("Choose 1 to %d shells." % ICO_MAX)
    g = (1 + 5 ** 0.5) / 2
    V = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            V += [(0, s1, s2 * g), (s1, s2 * g, 0), (s2 * g, 0, s1)]
    V = np.array(V, float) / 2                                # edge length 1
    faces = [(i, j, l) for i in range(12) for j in range(i + 1, 12) for l in range(j + 1, 12)
             if all(abs(np.linalg.norm(V[a] - V[b]) - 1) < 1e-6 for a, b in ((i, j), (j, l), (i, l)))]
    pts = [np.zeros(3)]
    for s in range(1, k + 1):
        for i, j, l in faces:
            A, Bv, C = V[i] * s, V[j] * s, V[l] * s
            for a in range(s + 1):
                for b in range(s + 1 - a):
                    pts.append(A + (Bv - A) * a / s + (C - A) * b / s)
    xyz = _unique(np.array(pts) * d)
    return [el] * len(xyz), xyz, "icosa_%dshells" % k


def decahedron(struct, n):
    """Pentagonal bipyramid of five twinned tetrahedra, n atoms along each edge."""
    B = _B()
    el, d = _metal(struct, "Decahedra")
    n = int(n)
    if not 2 <= n <= DECA_MAX:
        raise B.BuildError("Choose 2 to %d atoms per edge." % DECA_MAX)
    m = n - 1
    h = m * d / 2
    R = m * d / (2 * math.sin(math.radians(36)))
    top, bot = np.array([0, 0, h]), np.array([0, 0, -h])
    eq = [np.array([R * math.cos(t), R * math.sin(t), 0]) for t in np.radians(np.arange(0, 360, 72))]
    pts = []
    for q in range(5):
        P = [top, bot, eq[q], eq[(q + 1) % 5]]
        for i in range(n):
            for j in range(n - i):
                for k in range(n - i - j):
                    l = m - i - j - k
                    pts.append((i * P[0] + j * P[1] + k * P[2] + l * P[3]) / m)
    xyz = _unique(np.array(pts))
    return [el] * len(xyz), xyz, "deca_N%d" % n


def _unique(xyz):
    keys = np.round(xyz, 2)
    _, idx = np.unique(keys, axis=0, return_index=True)
    return xyz[np.sort(idx)]


# ------------------------------------------------------------------ Wulff shape
def parse_wulff(text):
    B = _B()
    out = []
    for raw in str(text).replace(";", "\n").splitlines():
        line = raw.split("#")[0].replace(",", " ").replace("(", " ").replace(")", " ").strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 4:
            raise B.BuildError("Each line needs four numbers: h k l surface-energy.\nProblem line: %r" % raw.strip())
        try:
            h, k, l, g = [float(x) for x in parts]
        except ValueError:
            raise B.BuildError("Cannot read this line: %r" % raw.strip())
        if h == k == l == 0 or g <= 0:
            raise B.BuildError("Each line needs a real plane and an energy larger than zero: %r" % raw.strip())
        out.append(((h, k, l), g))
    if not out:
        raise B.BuildError("Type at least one line: h k l surface-energy.")
    return out


def wulff(struct, p, centre_xyz, grow=0.0):
    """Facet distance proportional to its surface energy. `size` (nm) is the
    distance between opposite faces of the lowest-energy family."""
    B = _B()
    fams = parse_wulff(p["wulff"])
    gmin = min(g for _h, g in fams)
    half = float(p["size"]) * 10 / 2
    if half <= 0:
        raise B.BuildError("The size must be larger than zero.")
    normals, dists = [], []
    for hkl, g in fams:
        for h in B.equivalent_hkl(struct, hkl):
            normals.append(B.hkl_normal(struct, h))
            dists.append(half * g / gmin + grow)
    els, xyz = B.cut_planes(struct, centre_xyz, normals, dists)
    return els, xyz, "wulff_%snm" % _n(p["size"])


# ------------------------------------------------------------------ dot-in-rod
def rod_axis(struct):
    if struct.system == "cubic":
        return np.array([1.0, 1.0, 1.0]) / math.sqrt(3)
    c = struct.lattice[2]
    return c / np.linalg.norm(c)


def dot_in_rod(core, rod, p):
    """Rod of `rod` (built on its own lattice) with a spherical region of `core`
    elements centred on the axis at `pos` percent of the length from one end."""
    B = _B()
    if rod is None:
        raise B.BuildError("Choose the rod material (for example CdS wurtzite) below.")
    if len(rod.elements) != len(core.elements):
        raise B.BuildError("The rod material must have as many elements as the core (%d)." % len(core.elements))
    dcore = float(p["core"]) * 10
    if dcore <= 0:
        raise B.BuildError("The core diameter must be larger than zero.")
    if dcore > float(p["diameter"]) * 10:
        raise B.BuildError("The core is wider than the rod.")
    c = B.build_cut(rod, "prism", {"diameter": p["diameter"], "length": p["length"]}, 0)
    ax = rod_axis(rod)
    t = c.xyz @ ax
    z0 = t.min() + (t.max() - t.min()) * float(p["pos"]) / 100
    radial = np.linalg.norm(c.xyz - np.outer(t, ax), axis=1)
    in_core = (radial ** 2 + (t - z0) ** 2) <= (dcore / 2) ** 2 + 1e-6
    if not in_core.any():
        raise B.BuildError("No atoms fall inside the core. Make the core larger.")
    c.shell = in_core                       # renamed below: rod -> core elements
    B.apply_shell_elements(c, rod, core)
    c.shell = ~c.shell                      # the rod counts as the shell
    rank = {e: k for k, e in enumerate(list(dict.fromkeys(core.elements + rod.elements)))}
    idx = sorted(range(len(c.els)), key=lambda k: (rank[c.els[k]], k))
    c.els, c.xyz, c.real, c.shell = [c.els[k] for k in idx], c.xyz[idx], c.real[idx], c.shell[idx]
    c.tag = "dotrod_D%snm_L%snm_core%snm_at%spc_%sin%s" % (
        _n(p["diameter"]), _n(p["length"]), _n(p["core"]), _n(p["pos"]),
        "".join(core.elements), "".join(rod.elements))
    return c


# ------------------------------------------------------------------ stacking sequences
PRESETS = [("As in the file", ""), ("Zinc blende (ABC)", "ABC"), ("Wurtzite (AB)", "AB"),
           ("4H (ABCB)", "ABCB"), ("6H (ABCACB)", "ABCACB"),
           ("Twin plane (zinc blende)", "ABCABCABCABCACBACBACBACB"),
           ("Stacking fault (zinc blende)", "ABCABCABCABCBCABCABCABC"),
           ("Stacking fault (wurtzite)", "ABABABABABCBCBCBCBCB")]


def check_sequence(seq):
    B = _B()
    s = "".join(ch for ch in str(seq).upper() if not ch.isspace())
    if len(s) < 2 or set(s) - set("ABC"):
        raise B.BuildError("A stacking sequence uses only the letters A, B and C, for example ABCABC.")
    for i in range(len(s)):
        if s[i] == s[(i + 1) % len(s)]:
            raise B.BuildError("Two neighbouring layers cannot be in the same position (%s at layer %d%s)."
                               % (s[i] * 2, i + 1, ", counting the repeat from the end to the start"
                                  if i == len(s) - 1 else ""))
    return s


def stacked_structure(struct, seq):
    """A hexagonal P1 cell with the given close-packed sequence of cation-anion
    double layers, built from the bond length of `struct` with ideal tetrahedra."""
    B = _B()
    from .cif import Structure
    seq = check_sequence(seq)
    zb = struct.zincblende()
    if zb:
        a = struct.cell[0]
        ah, dz = a / math.sqrt(2), a / math.sqrt(3)
    elif struct.wurtzite_ideal_z():
        ah, dz = struct.cell[0], struct.cell[2] / 2
    else:
        raise B.BuildError("Stacking sequences work for zinc blende and wurtzite structures "
                           "(two elements, four bonds per atom).")
    els = struct.elements
    an = [e for e in els if is_anion(e, struct.oxidation)]
    cat, anion = (els[0], els[1]) if not an or an[0] == els[1] else (els[1], els[0])
    pos = {"A": (0.0, 0.0), "B": (1 / 3, 2 / 3), "C": (2 / 3, 1 / 3)}
    n = len(seq)
    sites = []
    for k, ch in enumerate(seq):
        x, y = pos[ch]
        sites.append(("%s%d" % (cat, k + 1), cat, np.array([x, y, k / n]), 1.0))
        sites.append(("%s%d" % (anion, k + 1), anion, np.array([x, y, (k + 0.75) / n]), 1.0))
    s = Structure("%s, stacking %s" % (struct.name, seq), (ah, ah, n * dz, 90.0, 90.0, 120.0), sites,
                  [(np.eye(3), np.zeros(3))], "P 1 (stacking %s)" % seq, dict(struct.oxidation),
                  [], struct.source)
    s.cod_id, s.citation = getattr(struct, "cod_id", ""), getattr(struct, "citation", "")
    s.stacking = seq
    return s


# ------------------------------------------------------------------ passivation
def _crystal_shift(c, struct):
    """Translation t so that every (unscaled) core atom position + t sits on a crystal site."""
    L = struct.lattice
    inv = np.linalg.inv(L)
    idx = [i for i, (e, r, s) in enumerate(zip(c.els, c.real, c.shell)) if r and not s and e in struct.elements]
    if not idx:
        return None
    rng = np.random.default_rng(0)
    test = rng.choice(idx, size=min(25, len(idx)), replace=False)
    i0 = idx[0]
    sites = struct.frac

    def on_site(i, t):
        f = (c.xyz[i] + t) @ inv
        d = np.abs((f - sites[[k for k, e in enumerate(struct.els) if e == c.els[i]]]) % 1.0)
        d = np.minimum(d, 1 - d)
        return (d.max(1) < 2e-3).any()

    for k, e in enumerate(struct.els):
        if e != c.els[i0]:
            continue
        t = sites[k] @ L - c.xyz[i0]
        if all(on_site(i, t) for i in test):
            return t
    return None


def passivate(c, struct, table, cap_cation="Cl", cap_anion="H"):
    """Adds a capping atom along every missing bond of the model. Positions are
    unscaled crystal positions (call before scaling). Returns the number added."""
    B = _B()
    cap_cation, cap_anion = (cap_cation or "").strip(), (cap_anion or "").strip()
    if not (cap_cation or cap_anion):
        return 0
    t = _crystal_shift(c, struct)
    if t is None:
        raise B.BuildError("Capping needs atoms on crystal sites, so it is not available for icosahedra, "
                           "decahedra and scaled models.")
    real = np.where(c.real)[0]
    xyz = c.xyz[real] + t
    cut = table.max_cutoff(struct.elements) + 0.3
    lo, hi = xyz.min(0) - cut, xyz.max(0) + cut
    els_b, xyz_b, _ = bulk_box(struct, (lo + hi) / 2, np.eye(3), (hi - lo) / 2)
    xyz_b = xyz_b + (lo + hi) / 2
    key = lambda q: tuple(np.round(q / 0.1).astype(int))
    inside = {key(q): j for j, q in zip(real, xyz)}
    member = np.array([key(q) in inside for q in xyz_b])
    pairs = find_pairs(xyz_b, els_b, table)
    if len(pairs) == 0:
        return 0
    a, b = pairs[:, 0], pairs[:, 1]
    cross = member[a] != member[b]
    wanted = {}                                  # missing site j -> [(cluster atom, cap element, position)]
    for i, j in zip(a[cross], b[cross]):
        if not member[i]:
            i, j = j, i
        ci = inside[key(xyz_b[i])]
        el = c.els[ci]
        cap = cap_anion if is_anion(el, table.oxidation) else cap_cation
        if not cap:
            continue
        v = xyz_b[j] - xyz_b[i]
        v /= np.linalg.norm(v)
        dist = COVALENT.get(el, 1.5) + COVALENT.get(cap, 1.0)
        wanted.setdefault(int(j), []).append((cap, c.xyz[ci] + v * dist))
    new_els, new_xyz = [], []
    for j, caps in wanted.items():
        # caps from several atoms that would pile up near the same missing atom become one
        # bridging cap sitting on that missing atom's site
        same = all(cp == caps[0][0] for cp, _q in caps)
        close = len(caps) > 1 and min(np.linalg.norm(q1 - q2) for k, (_c1, q1) in enumerate(caps)
                                      for _c2, q2 in caps[k + 1:]) < 1.2
        if close and same:
            new_els.append(caps[0][0])
            new_xyz.append(xyz_b[j] - t)
        else:
            for cp, q in caps:
                new_els.append(cp)
                new_xyz.append(q)
    if not new_els:
        return 0
    k = len(new_els)
    c.els += new_els
    c.xyz = np.vstack([c.xyz, np.array(new_xyz)])
    c.real = np.r_[c.real, np.ones(k, bool)]
    c.shell = np.r_[c.shell, np.zeros(k, bool)]
    c.cap = np.r_[getattr(c, "cap", np.zeros(len(c.els) - k, bool)), np.ones(k, bool)]
    return k
