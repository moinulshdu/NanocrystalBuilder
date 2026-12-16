"""Writes a model in other file formats. Only real atoms are written.

Clusters are placed in the middle of a box with `padding` Angstrom of empty
space on every side; unit-cell models keep their own cell."""
from __future__ import annotations

import os

import numpy as np

FORMATS = [("XYZ (centred, as the original script)", ".xyz"),
           ("Extended XYZ (with box)", ".extxyz"),
           ("PDB", ".pdb"),
           ("CIF (P1, box or cell)", ".cif"),
           ("VASP POSCAR", ".vasp"),
           ("LAMMPS data file (atomic)", ".lmp"),
           ("GROMACS structure (.gro)", ".gro"),
           ("Gaussian input (.gjf)", ".gjf"),
           ("ORCA input (.inp)", ".inp"),
           ("CP2K input (.cp2k)", ".cp2k")]

# Standard atomic weights (g/mol), rounded; for LAMMPS masses.
MASS = {
    "H": 1.008, "Li": 6.94, "Be": 9.012, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998,
    "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06, "Cl": 35.45, "K": 39.098,
    "Ca": 40.078, "Sc": 44.956, "Ti": 47.867, "V": 50.942, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845,
    "Co": 58.933, "Ni": 58.693, "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.630, "As": 74.922,
    "Se": 78.971, "Br": 79.904, "Rb": 85.468, "Sr": 87.62, "Y": 88.906, "Zr": 91.224, "Nb": 92.906,
    "Mo": 95.95, "Ru": 101.07, "Rh": 102.91, "Pd": 106.42, "Ag": 107.87, "Cd": 112.41, "In": 114.82,
    "Sn": 118.71, "Sb": 121.76, "Te": 127.60, "I": 126.90, "Cs": 132.91, "Ba": 137.33, "La": 138.91,
    "Ce": 140.12, "Eu": 151.96, "Gd": 157.25, "Er": 167.26, "Yb": 173.05, "W": 183.84, "Pt": 195.08,
    "Au": 196.97, "Hg": 200.59, "Tl": 204.38, "Pb": 207.2, "Bi": 208.98,
}
QM_NOTE = "Method and basis set are placeholders: edit them before running."


def _box(cluster, padding):
    """(3x3 lattice rows, Cartesian positions inside it, periodic?)"""
    p, els = cluster.real_xyz, cluster.real_els
    if cluster.box is not None:
        L = np.asarray(cluster.box, float)
        q = p - getattr(cluster, "origin", np.zeros(3))
        f = np.linalg.solve(L.T, q.T).T % 1.0
        return L, f @ L, True
    lo, hi = p.min(0), p.max(0)
    size = hi - lo + 2 * padding
    L = np.diag(size)
    return L, p - lo + padding, False


def _grouped(cluster):
    els = cluster.real_els
    order = list(dict.fromkeys(els))
    idx = sorted(range(len(els)), key=lambda i: (order.index(els[i]), i))
    return order, idx


def _standard(L, pos):
    """Rotates a box so that a is along x and b lies in the xy plane (LAMMPS / GROMACS convention)."""
    a, b, c = np.linalg.norm(L, axis=1)
    al = np.degrees(np.arccos(np.clip(L[1] @ L[2] / b / c, -1, 1)))
    be = np.degrees(np.arccos(np.clip(L[0] @ L[2] / a / c, -1, 1)))
    ga = np.degrees(np.arccos(np.clip(L[0] @ L[1] / a / b, -1, 1)))
    Ls = _std_lattice(a, b, c, al, be, ga)
    frac = np.linalg.solve(L.T, pos.T).T
    return Ls, frac @ Ls


def _z(e):
    from .elements import ELEMENTS
    return ELEMENTS.get(e, (0,))[0]


def write(cluster, path, padding=10.0, charge=0):
    """charge: total charge written to the quantum-chemistry inputs (Gaussian, ORCA, CP2K)."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".xyz":
        return cluster.write_xyz(path)
    L, pos, periodic = _box(cluster, padding)
    charge = int(round(charge))
    nel = sum(_z(e) for e in cluster.real_els) - charge
    mult = 1 if nel % 2 == 0 else 2
    els = cluster.real_els
    title = "%s %s" % (cluster.formula(), cluster.tag)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        if ext == ".extxyz":
            f.write("%d\n" % len(els))
            f.write('Lattice="%s" Properties=species:S:1:pos:R:3 pbc="%s" comment="%s"\n' % (
                " ".join("%.6f" % v for v in L.ravel()), " ".join(["T" if periodic else "F"] * 3), title))
            for e, q in zip(els, pos):
                f.write("%-2s %14.6f %14.6f %14.6f\n" % (e, q[0], q[1], q[2]))
        elif ext == ".pdb":
            a, b, c = np.linalg.norm(L, axis=1)
            al = np.degrees(np.arccos(L[1] @ L[2] / b / c))
            be = np.degrees(np.arccos(L[0] @ L[2] / a / c))
            ga = np.degrees(np.arccos(L[0] @ L[1] / a / b))
            f.write("REMARK   %s\n" % title[:70])
            f.write("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n" % (a, b, c, al, be, ga))
            for i, (e, q) in enumerate(zip(els, pos)):
                name = (e.upper() + str(i + 1))[:4]
                f.write("HETATM%5d %-4s MOL A   1    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                        % ((i + 1) % 100000, name, q[0], q[1], q[2], e.upper()))
            f.write("END\n")
        elif ext == ".cif":
            a, b, c = np.linalg.norm(L, axis=1)
            al = np.degrees(np.arccos(L[1] @ L[2] / b / c))
            be = np.degrees(np.arccos(L[0] @ L[2] / a / c))
            ga = np.degrees(np.arccos(L[0] @ L[1] / a / b))
            # same orientation convention as cif.Structure
            Ls = _std_lattice(a, b, c, al, be, ga)
            frac = np.linalg.solve(L.T, pos.T).T
            f.write("# %s, written by Nanocrystal Builder\n" % title)
            f.write("data_%s\n" % cluster.tag.replace(" ", "_"))
            f.write("_chemical_formula_sum '%s'\n" % " ".join(
                "%s%d" % (e, els.count(e)) for e in dict.fromkeys(els)))
            for k, v in zip(("a", "b", "c"), (a, b, c)):
                f.write("_cell_length_%s %.5f\n" % (k, v))
            for k, v in zip(("alpha", "beta", "gamma"), (al, be, ga)):
                f.write("_cell_angle_%s %.4f\n" % (k, v))
            f.write("_space_group_name_H-M_alt 'P 1'\n_space_group_IT_number 1\n")
            f.write("loop_\n_space_group_symop_operation_xyz\n'x, y, z'\n")
            f.write("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n"
                    "_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n")
            for i, (e, q) in enumerate(zip(els, frac)):
                f.write("%s%d %s %.6f %.6f %.6f 1\n" % (e, i + 1, e, q[0], q[1], q[2]))
            del Ls
        elif ext == ".vasp":
            order, idx = _grouped(cluster)
            f.write(title + "\n1.0\n")
            for v in L:
                f.write("  %14.8f %14.8f %14.8f\n" % tuple(v))
            f.write("  " + "  ".join(order) + "\n")
            f.write("  " + "  ".join(str(els.count(e)) for e in order) + "\nCartesian\n")
            for i in idx:
                f.write("  %14.8f %14.8f %14.8f\n" % tuple(pos[i]))
        elif ext == ".lmp":
            Ls, q = _standard(L, pos)
            order, idx = _grouped(cluster)
            f.write("# %s, written by Nanocrystal Builder (atom_style atomic, units metal)\n\n" % title)
            f.write("%d atoms\n%d atom types\n\n" % (len(els), len(order)))
            f.write("0.0 %.6f xlo xhi\n0.0 %.6f ylo yhi\n0.0 %.6f zlo zhi\n" % (Ls[0, 0], Ls[1, 1], Ls[2, 2]))
            if abs(Ls[1, 0]) > 1e-8 or abs(Ls[2, 0]) > 1e-8 or abs(Ls[2, 1]) > 1e-8:
                f.write("%.6f %.6f %.6f xy xz yz\n" % (Ls[1, 0], Ls[2, 0], Ls[2, 1]))
            f.write("\nMasses\n\n")
            for k, e in enumerate(order):
                f.write("%d %.4f  # %s\n" % (k + 1, MASS.get(e, 1.0), e))
            f.write("\nAtoms  # atomic\n\n")
            for n, i in enumerate(idx):
                f.write("%d %d %.6f %.6f %.6f\n" % (n + 1, order.index(els[i]) + 1, *q[i]))
        elif ext == ".gro":
            Ls, q = _standard(L, pos)
            q, Ls = q / 10, Ls / 10
            f.write("%s, written by Nanocrystal Builder\n%5d\n" % (title, len(els)))
            for i, (e, r) in enumerate(zip(els, q)):
                f.write("%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (1, "NC", e, (i + 1) % 100000, r[0], r[1], r[2]))
            box = [Ls[0, 0], Ls[1, 1], Ls[2, 2]]
            if abs(Ls[1, 0]) > 1e-8 or abs(Ls[2, 0]) > 1e-8 or abs(Ls[2, 1]) > 1e-8:
                box += [0.0, 0.0, Ls[1, 0], 0.0, Ls[2, 0], Ls[2, 1]]
            f.write(" ".join("%10.5f" % v for v in box) + "\n")
        elif ext == ".gjf":
            stem = os.path.splitext(os.path.basename(path))[0]
            f.write("%%chk=%s.chk\n# PBE1PBE/Def2SVP SCF=(XQC,MaxCycle=512)\n\n%s\n%s\n\n%d %d\n"
                    % (stem, title, QM_NOTE, charge, mult))
            for e, r in zip(els, cluster.real_xyz):
                f.write(" %-2s %14.6f %14.6f %14.6f\n" % (e, r[0], r[1], r[2]))
            f.write("\n")
        elif ext == ".inp":
            f.write("# %s, written by Nanocrystal Builder\n# %s\n! PBE def2-SVP def2/J RIJCOSX\n\n"
                    "* xyz %d %d\n" % (title, QM_NOTE, charge, mult))
            for e, r in zip(els, cluster.real_xyz):
                f.write(" %-2s %14.6f %14.6f %14.6f\n" % (e, r[0], r[1], r[2]))
            f.write("*\n")
        elif ext == ".cp2k":
            f.write("# %s, written by Nanocrystal Builder\n# %s\n" % (title, QM_NOTE))
            f.write("# Check each POTENTIAL name (for example GTH-PBE-q12 for Cd) against your GTH_POTENTIALS file.\n")
            f.write("&GLOBAL\n  PROJECT %s\n  RUN_TYPE ENERGY\n&END GLOBAL\n" % cluster.tag[:60])
            f.write("&FORCE_EVAL\n  METHOD Quickstep\n  &DFT\n    BASIS_SET_FILE_NAME BASIS_MOLOPT\n"
                    "    POTENTIAL_FILE_NAME GTH_POTENTIALS\n    CHARGE %d\n    MULTIPLICITY %d\n" % (charge, mult))
            if not periodic:
                f.write("    &POISSON\n      PERIODIC NONE\n      PSOLVER MT\n    &END POISSON\n")
            f.write("    &XC\n      &XC_FUNCTIONAL PBE\n      &END XC_FUNCTIONAL\n    &END XC\n  &END DFT\n")
            f.write("  &SUBSYS\n    &CELL\n")
            for k, v in zip("ABC", L):
                f.write("      %s %12.6f %12.6f %12.6f\n" % (k, v[0], v[1], v[2]))
            f.write("      PERIODIC %s\n    &END CELL\n    &COORD\n" % ("XYZ" if periodic else "NONE"))
            for e, r in zip(els, pos):
                f.write("      %-2s %14.6f %14.6f %14.6f\n" % (e, r[0], r[1], r[2]))
            f.write("    &END COORD\n")
            for e in dict.fromkeys(els):
                f.write("    &KIND %s\n      BASIS_SET DZVP-MOLOPT-SR-GTH\n      POTENTIAL GTH-PBE\n    &END KIND\n" % e)
            f.write("  &END SUBSYS\n&END FORCE_EVAL\n")
        else:
            raise ValueError("Unknown file type: %s" % ext)


def _std_lattice(a, b, c, al, be, ga):
    al, be, ga = np.radians([al, be, ga])
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    cz = np.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0], [cx, cy, cz]])
