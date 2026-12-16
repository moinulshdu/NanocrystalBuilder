"""Whole families of models written in one go (for screening against a PDF)."""
from __future__ import annotations

import csv
import itertools
import os

import numpy as np

from . import builder


def corner_sets(tmax, unequal):
    """Vertex truncations to try. The four corners of a tetrahedron are
    equivalent, so (2,1,0,0) and (0,2,0,1) are the same crystal; only one
    ordering of each set is kept."""
    if not unequal:
        return [(t,) * 4 for t in range(tmax + 1)]
    return [c for c in itertools.combinations_with_replacement(range(tmax, -1, -1), 4)]


def tetra_series(struct, n_from, n_to, tmax, emax=0, terms=None, unequal=False, min_nb=4):
    """List of parameter dicts for build(struct, 'tetra', p)."""
    terms = terms or [struct.elements[0]]
    out = []
    for term in terms:
        for N in range(int(n_from), int(n_to) + 1):
            top = min(int(tmax), builder.tetra_valid_range(N))
            for t in corner_sets(top, unequal):
                for e in range(int(emax) + 1):
                    out.append(("tetra", {"N": N, "t": t, "e": e, "term": term, "min_nb": min_nb}))
    return out


def sphere_series(d_from, d_to, step, centres=(0,), prune=2):
    out = []
    n = int(round((d_to - d_from) / step)) if step > 0 else 0
    for c in centres:
        for k in range(max(n, 0) + 1):
            out.append(("sphere", {"diameter": round(d_from + k * step, 4), "centre": c, "prune": prune}))
    return out


# Numbers the "More shapes" series can vary: (parameter, label, from, to, step, whole numbers?)
VARY = {
    "cube": [("edge", "Edge length (nm)", 2.0, 4.0, 0.5, False)],
    "octa": [("edge", "Edge length (nm)", 2.5, 5.0, 0.5, False)],
    "cubo": [("width", "Width between {100} faces (nm)", 2.0, 4.0, 0.5, False),
             ("ratio", "{111} / {100} distance", 0.8, 1.4, 0.1, False)],
    "prism": [("diameter", "Width (nm)", 2.0, 4.0, 0.5, False), ("length", "Length (nm)", 4.0, 10.0, 2.0, False)],
    "platelet": [("ml", "Thickness (monolayers)", 2.5, 5.5, 1.0, False),
                 ("lx", "Length (nm)", 4.0, 12.0, 2.0, False), ("ly", "Width (nm)", 4.0, 12.0, 2.0, False)],
    "wulff": [("size", "Size (nm)", 2.0, 5.0, 0.5, False)],
    "facets": [],
    "pcube": [("n", "Octahedra per edge", 3, 8, 1, True)],
    "dotrod": [("core", "Core diameter (nm)", 2.0, 4.0, 0.5, False), ("length", "Rod length (nm)", 8.0, 20.0, 4.0, False),
               ("diameter", "Rod width (nm)", 3.0, 6.0, 1.0, False), ("pos", "Core position (%)", 20, 50, 10, False)],
    "icosa": [("shells", "Shells", 2, 6, 1, True)],
    "deca": [("n", "Atoms per edge", 3, 10, 1, True)],
}
del VARY["facets"]


def _values(lo, hi, step, whole):
    if step <= 0 or hi < lo:
        return [lo]
    n = int(round((hi - lo) / step + 1e-9))
    vals = [lo + k * step for k in range(n + 1)]
    return [int(round(v)) for v in vals] if whole else [round(v, 4) for v in vals]


def vary_series(shape, base, ranges):
    """Every combination of the varied numbers; the rest from `base`.
    ranges: [((key, label, lo, hi, step, whole), from, to, step), ...]"""
    grids = [[(par[0], v) for v in _values(lo, hi, st, par[5])] for par, lo, hi, st in ranges]
    out = []
    for combo in itertools.product(*grids) if grids else [()]:
        p = dict(base)
        p.update(dict(combo))
        out.append((shape, p))
    return out


def original_set(struct):
    """The fifteen models of the original make_models script."""
    out = [("tetra", {"N": N}) for N in (6, 7, 8, 9, 10)]
    out += [("tetra", {"N": N, "t": t}) for N, t in ((8, 1), (9, 1), (9, 2), (10, 2), (10, 3))]
    out += [("sphere", {"diameter": d, "prune": 2}) for d in (2.0, 2.4, 2.8, 3.2, 3.6)]
    return out


def _fingerprint(c):
    p = c.real_xyz - c.real_xyz.mean(0)
    d = np.sort(np.round(np.linalg.norm(p, axis=1), 2))
    return (c.formula(), d.tobytes())


def write_series(struct, jobs, outdir, progress=None, cancelled=None, table_maker=None, shell_struct=None,
                 rod_struct=None):
    """Builds and writes every job. Returns (rows, skipped) where skipped is a
    list of (description, reason). Also writes models_summary.csv."""
    os.makedirs(outdir, exist_ok=True)
    rows, skipped, seen = [], [], {}
    els = list(struct.elements)
    for k, (shape, p) in enumerate(jobs):
        if cancelled and cancelled():
            break
        if progress:
            progress(k, len(jobs))
        desc = "%s %s" % (shape, ", ".join("%s=%s" % kv for kv in p.items()))
        try:
            c = builder.build(struct, shape, dict(p), table_maker() if table_maker else None,
                              rod_struct if shape == "dotrod" else shell_struct)
        except builder.BuildError as err:
            skipped.append((desc, str(err).split("\n")[0]))
            continue
        fp = _fingerprint(c)
        if fp in seen:
            skipped.append((desc, "same atoms as %s" % seen[fp]))
            continue
        name = c.filename()
        seen[fp] = name
        c.write_xyz(os.path.join(outdir, name))
        for e in c.real_elements:
            if e not in els:
                els.append(e)
        counts = [c.real_els.count(e) for e in els]
        ratio = "%.3f" % (counts[0] / counts[1]) if len(counts) >= 2 and counts[1] else ""
        charge = ""
        from .bonds import assumed_oxidation, COMMON_OX
        ox = dict(assumed_oxidation(struct.elements, struct.oxidation, struct.els)[0])
        for other in ((shell_struct, rod_struct) if ox else ()):
            if other is not None and other is not struct:
                for e, q in assumed_oxidation(other.elements, other.oxidation, other.els)[0].items():
                    ox.setdefault(e, q)
        for e in c.real_elements:
            if e not in ox and e in COMMON_OX and ox:
                ox[e] = COMMON_OX[e][0]
        if ox and all(e in ox for e in c.real_elements) and any(v < 0 for v in ox.values()):
            charge = "%+.4g" % sum(ox[e] * n for e, n in zip(els, counts))
        rows.append([name, shape, len(c.real_els), counts, ratio, "%.2f" % c.longest(), charge])
    if progress:
        progress(len(jobs), len(jobs))
    with open(os.path.join(outdir, "models_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["file", "shape", "atoms"] + ["n_" + e for e in els] +
                   ["%s:%s" % tuple(els[:2]) if len(els) >= 2 else "ratio", "longest_distance_A", "formal_charge"])
        for r in rows:
            cnt = r[3] + [0] * (len(els) - len(r[3]))
            w.writerow(r[:3] + cnt + r[4:])
    return rows, skipped
