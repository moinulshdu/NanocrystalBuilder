"""Tools › Analyse Model: size, surface atoms, dangling bonds and bond lengths."""
from __future__ import annotations

import numpy as np


def bulk_cn(struct, table):
    """Coordination number of each element in the bulk crystal (largest over its sites)."""
    out = {}
    if struct is None:
        return out
    lines, _notes = struct.bond_report(table)
    for (label, el, _f, _o), line in zip(struct.sites, lines):
        try:
            cn = int(line.split("CN")[1].split(":")[0])
        except (IndexError, ValueError):
            continue
        out[el] = max(out.get(el, 0), cn)
    return out


def analyse(c, struct=None, table=None, charge=None):
    """(report text, per-atom rows for CSV)."""
    real = np.where(c.real)[0]
    els = [c.els[i] for i in real]
    xyz = c.xyz[real]
    cn = c.coord[real]
    cap = c._cap()[real]
    shell = c.shell[real]
    order = list(dict.fromkeys(els))
    n = len(els)
    lines = ["%s   (%d atoms)" % (c.formula(), n), ""]
    # size
    ctr = xyz.mean(0)
    rg = float(np.sqrt(((xyz - ctr) ** 2).sum(1).mean()))
    w, v = np.linalg.eigh(np.cov((xyz - ctr).T)) if n > 3 else (np.zeros(3), np.eye(3))
    ext = sorted(np.ptp((xyz - ctr) @ v, axis=0), reverse=True) if n > 1 else [0, 0, 0]
    lines.append("Size")
    lines.append("  Longest atom-to-atom distance: %.2f nm" % (c.longest() / 10))
    lines.append("  Extent along the three main axes: %.2f × %.2f × %.2f nm (centres of the outer atoms)"
                 % tuple(e / 10 for e in ext))
    lines.append("  Radius of gyration: %.3f nm" % (rg / 10))
    if struct is not None and not cap.any():
        vol = n * struct.volume / len(struct.els)
        lines.append("  Diameter of a sphere with the same volume (from the bulk density): %.2f nm"
                     % ((6 * vol / np.pi) ** (1 / 3) / 10))
    # surface
    ref = bulk_cn(struct, table) if table is not None else {}
    rows_surface = np.zeros(n, bool)
    if ref:
        lines += ["", "Surface (fewer bonds than in the bulk crystal; capping atoms not counted)"]
        dangling = 0
        for e in order:
            if e not in ref:
                continue
            idx = [k for k in range(n) if els[k] == e and not cap[k]]
            if not idx:
                continue
            under = [k for k in idx if cn[k] < ref[e]]
            rows_surface[under] = True
            missing = int(sum(ref[e] - cn[k] for k in under))
            dangling += missing
            lines.append("  %-3s %5d of %5d on the surface (%.1f %%), bulk CN %d, %d missing bonds"
                         % (e, len(under), len(idx), 100 * len(under) / len(idx), ref[e], missing))
        tot = int(rows_surface.sum())
        core = int((~cap).sum())
        lines.append("  All %d of %d atoms on the surface (%.1f %%), %d missing bonds%s"
                     % (tot, core, 100 * tot / max(core, 1), dangling,
                        "" if not cap.any() else " (before capping counts as bonded to caps)"))
    # coordination
    lines += ["", "Coordination numbers"]
    for e in order:
        cs = cn[[k for k in range(n) if els[k] == e]]
        parts = ["CN%d: %d" % (k, int((cs == k).sum())) for k in sorted(set(cs.tolist()), reverse=True)]
        lines.append("  %-3s %s" % (e, ",  ".join(parts)))
    # bonds
    if len(c.pairs):
        lines += ["", "Bond lengths (Å)"]
        P = c.pairs
        d = np.linalg.norm(c.xyz[P[:, 0]] - c.xyz[P[:, 1]], axis=1)
        keys = ["–".join(sorted((c.els[i], c.els[j]))) for i, j in P]
        for k in dict.fromkeys(keys):
            m = np.array([x == k for x in keys])
            lines.append("  %-7s %6d bonds   min %.3f   mean %.3f   max %.3f" % (k, m.sum(), d[m].min(), d[m].mean(),
                                                                             d[m].max()))
    if charge is not None:
        lines += ["", "Net formal charge: %+d" % charge]
    if shell.any():
        lines += ["", "Shell atoms: %d   core atoms: %d" % (int(shell.sum()), int((~shell).sum()))]
    rows = [["index", "element", "x", "y", "z", "bonds", "surface", "shell", "cap"]]
    for k in range(n):
        rows.append([k + 1, els[k], "%.4f" % xyz[k, 0], "%.4f" % xyz[k, 1], "%.4f" % xyz[k, 2], int(cn[k]),
                     int(rows_surface[k]), int(shell[k]), int(cap[k])])
    return "\n".join(lines), rows
