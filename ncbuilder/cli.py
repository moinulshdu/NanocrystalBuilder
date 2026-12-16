"""Command line: build models without opening the window.

Examples (run in a terminal from the app folder):
  python -m ncbuilder list
  python -m ncbuilder info "CdSe zinc blende"
  python -m ncbuilder build "CdSe zinc blende" tetra N=9 t=1
  python -m ncbuilder build "CdSe zinc blende" tetra N=6:11 --out models
  python -m ncbuilder build "CdSe wurtzite" prism diameter=3 length=6 --caps Cl,H -o rod.pdb
  python -m ncbuilder build "CdSe wurtzite" dotrod diameter=4 length=12 core=3 pos=33 --rod "CdS wurtzite"
  python -m ncbuilder build Au icosa shells=4 -o au309.xyz

Shapes and their numbers (sizes in nm unless noted):
  tetra     N (atoms per edge), t (corner layers, or t=1,0,2,0), e (edge layers), term (element), min_nb
  pcube     n (octahedra per edge), pterm (AX or BX2)
  sphere    diameter              cube   edge            octa   edge
  cubo      width, ratio          prism  diameter, length
  platelet  ml (monolayers), lx, ly, outer (element)
  wulff     size, wulff ("1 1 1 1.0; 1 0 0 1.15")
  facets    facets ("1 1 1 12; 1 0 0 13", distances in A), symmetry (1 or 0)
  dotrod    diameter, length, core, pos (%), with --rod MATERIAL
  icosa     shells                deca   n
  supercell na, nb, nc
Cut shapes also take centre (site number, from 0) and prune (minimum bonds, default 2).
A number written as start:stop or start:stop:step makes one model for each value.
"""
from __future__ import annotations

import argparse
import itertools
import os
import sys
from pathlib import Path

from . import APP_NAME, __version__, builder, cif, export
from .bonds import table_for

STRUCT_DIR = Path(__file__).resolve().parent / "structures"
SHAPES = ["tetra", "pcube", "sphere", "cube", "octa", "cubo", "prism", "platelet", "wulff", "facets",
          "dotrod", "icosa", "deca", "supercell"]
DEFAULTS = {"tetra": {"N": 9}, "pcube": {"n": 4}, "sphere": {"diameter": 2.8}, "cube": {"edge": 2.5},
            "octa": {"edge": 3.5}, "cubo": {"width": 3.0, "ratio": 1.0}, "prism": {"diameter": 2.0, "length": 4.0},
            "platelet": {"ml": 4.5, "lx": 6.0, "ly": 6.0},
            "wulff": {"size": 3.0, "wulff": "1 1 1 1.0; 1 0 0 1.15; 1 1 0 1.25"},
            "facets": {"facets": "1 1 1 12; -1 -1 -1 9; 1 0 0 13"},
            "dotrod": {"diameter": 4.0, "length": 12.0, "core": 3.0, "pos": 33.0},
            "icosa": {"shells": 3}, "deca": {"n": 5}, "supercell": {"na": 2, "nb": 2, "nc": 2}}
CUT = {"sphere", "cube", "octa", "cubo", "prism", "platelet", "wulff", "facets"}


def label(path):
    stem = Path(path).stem
    name = " ".join(cif.COD_RE.sub("", stem).replace("_", " ").replace("zincblende", "zinc blende").split())
    cod = cif.cod_id_from_name(path)
    return name + ("  (COD %s)" % cod if cod else "")


def bundled():
    return sorted(STRUCT_DIR.glob("*.cif"), key=lambda p: label(p).lower())


def find_structure(text):
    if os.path.isfile(text):
        return Path(text)
    want = " ".join(text.replace("_", " ").lower().split())
    hits = [p for p in bundled() if label(p).lower().split("  (")[0] == want]
    hits = hits or [p for p in bundled() if label(p).lower().startswith(want)]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        raise SystemExit("No structure called %r. Run 'python -m ncbuilder list' to see the names, "
                         "or give the path of a CIF file." % text)
    raise SystemExit("%r matches several structures: %s" % (text, ", ".join(label(p) for p in hits)))


def _value(v):
    for kind in (int, float):
        try:
            return kind(v)
        except ValueError:
            pass
    return v


def _expand(v):
    """'6:10' -> [6, 7, 8, 9, 10];  '2:3:0.5' -> [2.0, 2.5, 3.0]; anything else -> [value]."""
    parts = v.split(":")
    if len(parts) in (2, 3) and all(p.replace(".", "", 1).replace("-", "", 1).isdigit() for p in parts):
        a, b = _value(parts[0]), _value(parts[1])
        step = _value(parts[2]) if len(parts) == 3 else 1
        out, x = [], a
        while x <= b + 1e-9:
            out.append(round(x, 6) if isinstance(x, float) else x)
            x = x + step
        return out
    if "," in v and all(p.strip().lstrip("-").isdigit() for p in v.split(",")):
        return [tuple(int(p) for p in v.split(","))]
    return [_value(v)]


def parse_params(shape, items):
    base = dict(DEFAULTS.get(shape, {}))
    if shape in CUT:
        base.setdefault("centre", 0)
        base.setdefault("prune", 2)
    grid = {}
    for it in items:
        if "=" not in it:
            raise SystemExit("Write each number as name=value, for example N=9 (got %r)." % it)
        k, v = it.split("=", 1)
        grid[k.strip()] = _expand(v.strip())
    keys = list(grid)
    for combo in itertools.product(*[grid[k] for k in keys]) if keys else [()]:
        p = dict(base)
        p.update(zip(keys, combo))
        if shape == "facets":
            p.setdefault("symmetry", True)
            p["symmetry"] = bool(int(p["symmetry"])) if not isinstance(p["symmetry"], bool) else p["symmetry"]
        yield p


def cmd_list(_a):
    for p in bundled():
        print("  %-36s %s" % (label(p), p.name))


def cmd_info(a):
    s = cif.read_cif(find_structure(a.structure))[0]
    print(s.summary(table_for(s)))
    if s.citation:
        print("\nSource: " + s.citation)
    if s.cod_id:
        print("Cite this structure with: " + cif.cod_url(s.cod_id))


def cmd_build(a):
    path = find_structure(a.structure)
    s = cif.read_cif(path)[0]
    if a.stacking:
        from .shapes import stacked_structure
        s = stacked_structure(s, a.stacking)
    other = None
    if a.shape == "dotrod":
        if not a.rod:
            raise SystemExit("dotrod needs --rod MATERIAL (for example --rod \"CdS wurtzite\").")
        other = cif.read_cif(find_structure(a.rod))[0]
    elif a.shell:
        other = cif.read_cif(find_structure(a.shell))[0]
    models = list(parse_params(a.shape, a.params))
    many = len(models) > 1
    outdir = Path(a.out or ".")
    if many or a.out is None or outdir.is_dir() or not outdir.suffix:
        outdir.mkdir(parents=True, exist_ok=True)
    fmt = a.format if a.format.startswith(".") else "." + a.format
    n_ok = 0
    for p in models:
        if a.shell and a.shape != "dotrod":
            p["shell"] = a.shell_thickness
        if a.scale:
            p["scale"] = a.scale
        if a.caps:
            cat, _, an = a.caps.partition(",")
            p["caps"] = {"cation": cat.strip(), "anion": an.strip()}
        if a.dope:
            try:
                frm, to, pc = a.dope.split(":")
                p["dope"] = {"from": frm, "to": to, "frac": float(pc) / 100, "where": "all", "seed": a.seed}
            except ValueError:
                raise SystemExit("--dope needs FROM:TO:PERCENT, for example Cd:Mn:5")
        try:
            c = builder.build(s, a.shape, p, table_for(s), other)
        except builder.BuildError as err:
            print("Not built (%s): %s" % (", ".join("%s=%s" % kv for kv in p.items() if kv[0] in a.keys), err),
                  file=sys.stderr)
            continue
        if not many and a.out and Path(a.out).suffix:
            target = Path(a.out)
        else:
            target = outdir / (os.path.splitext(c.filename())[0] + fmt)
        export.write(c, str(target))
        n_ok += 1
        print("%s   %d atoms" % (target, len(c.real_els)))
    if n_ok == 0:
        sys.exit(1)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m ncbuilder", description="%s %s: build nanocrystal models from "
                                 "CIF files without the window." % (APP_NAME, __version__),
                                 epilog=__doc__.split("Shapes and")[0].split("Examples")[1] if __doc__ else "",
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version="%s %s" % (APP_NAME, __version__))
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list", help="list the built-in structures").set_defaults(func=cmd_list)
    pi = sub.add_parser("info", help="what a CIF file says")
    pi.add_argument("structure", help="built-in name (see list) or path of a CIF file")
    pi.set_defaults(func=cmd_info)
    pb = sub.add_parser("build", help="build one model or a series", description=__doc__,
                        formatter_class=argparse.RawDescriptionHelpFormatter)
    pb.add_argument("structure", help="built-in name (see list) or path of a CIF file")
    pb.add_argument("shape", choices=SHAPES)
    pb.add_argument("params", nargs="*", help="name=value, for example N=9 or diameter=2:4:0.4")
    pb.add_argument("-o", "--out", help="output file, or folder for a series (default: this folder)")
    pb.add_argument("-f", "--format", default=".xyz",
                    help="file type for a series: " + " ".join(e for _n, e in export.FORMATS))
    pb.add_argument("--shell", help="shell material (core/shell)")
    pb.add_argument("--shell-thickness", type=float, default=1.0, help="layers (tetra, pcube) or nm")
    pb.add_argument("--rod", help="rod material for dotrod")
    pb.add_argument("--stacking", help="stacking sequence, for example ABCABCACBACB")
    pb.add_argument("--caps", help="capping atoms on cations,anions, for example Cl,H or ,H")
    pb.add_argument("--dope", help="FROM:TO:PERCENT, for example Cd:Mn:5")
    pb.add_argument("--seed", type=int, default=1, help="random seed for doping")
    pb.add_argument("--scale", type=float, help="scale all distances to this percentage")
    pb.set_defaults(func=cmd_build)
    a = ap.parse_args(argv)
    if a.cmd == "build":
        a.keys = [it.split("=", 1)[0] for it in a.params]
    try:
        a.func(a)
    except BrokenPipeError:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
