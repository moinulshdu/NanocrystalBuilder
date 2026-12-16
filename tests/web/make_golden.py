"""Writes tests/web/golden.json: the Python app's atoms for every case in cases.json."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
import numpy as np
from ncbuilder import cif, builder, shapes
from ncbuilder.bonds import table_for
S = os.path.join(ROOT, "ncbuilder", "structures")
load = lambda n: cif.read_cif(os.path.join(S, n))[0]
out = {"cases": [], "cifs": {}}
for name in sorted(os.listdir(S)):
    s = load(name); t = table_for(s)
    out["cifs"][name] = {"n": len(s.els), "formula": s.formula(), "report": s.bond_report(t)[0], "notes": s.bond_report(t)[1],
                         "zb": bool(s.zincblende()), "cod": s.cod_id, "citation": s.citation, "name": s.name}
for case in json.load(open(os.path.join(HERE, "cases.json"))):
    name, shape, p = case[:3]
    s = load(name)
    if "_stack" in p:
        s = shapes.stacked_structure(s, p["_stack"]); p = {k: v for k, v in p.items() if k != "_stack"}
    other = load(case[3]) if len(case) > 3 else None
    q = dict(p)
    if isinstance(q.get("centre"), list): q["centre"] = tuple(q["centre"])
    if isinstance(q.get("t"), list): q["t"] = tuple(q["t"])
    c = builder.build(s, shape, q, table_for(s), other)
    atoms = sorted([e, *[round(v, 3) for v in x]] for e, x, r in zip(c.els, c.xyz, c.real) if r)
    out["cases"].append({"case": case, "file": c.filename(), "atoms": atoms, "bonds": len(c.pairs), "n_all": len(c.els)})
json.dump(out, open(os.path.join(HERE, "golden.json"), "w"))
print(len(out["cases"]), "cases")
