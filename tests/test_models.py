"""Automatic checks: python -m pytest tests   (needs numpy, Pillow and pytest; no window opens)."""
import glob
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from ncbuilder import builder, cif, export, shapes  # noqa: E402
from ncbuilder.bonds import table_for, assumed_oxidation  # noqa: E402

S = os.path.join(ROOT, "ncbuilder", "structures")


def load(name):
    return cif.read_cif(os.path.join(S, name))[0]


ZB = load("CdSe_zinc_blende.cif")


@pytest.mark.parametrize("path", sorted(glob.glob(os.path.join(S, "*.cif"))))
def test_every_bundled_cif_reads(path):
    s = cif.read_cif(path)[0]
    assert len(s.els) > 0
    lines, _notes = s.bond_report(table_for(s))
    assert not any("no bonds" in ln for ln in lines)
    if "COD" in os.path.basename(path):
        assert s.cod_id and s.cod_id in path
        assert cif.cod_url(s.cod_id) == "https://www.crystallography.net/cod/%s.html" % s.cod_id
        assert s.citation


def test_cod_id_from_names():
    assert cif.cod_id_from_name("ZnO_wurtzite_COD_ID_1577381.cif") == "1577381"
    assert cif.cod_id_from_name("CdSe_wurtzite_COD_9016056.cif") == "9016056"
    assert cif.cod_id_from_name("CdSe_zinc_blende.cif") == ""


@pytest.mark.parametrize("N", [6, 7, 8, 9, 10, 11])
def test_tetrahedron_counts_match_the_original_script(N):
    c = builder.build(ZB, "tetra", {"N": N})
    els = c.real_els
    assert els.count("Cd") == N * (N + 1) * (N + 2) // 6
    assert els.count("Se") == (N - 1) * N * (N + 1) // 6


@pytest.mark.parametrize("d,cd,se", [(2.0, 79, 68), (2.4, 135, 140), (2.8, 201, 188), (3.2, 321, 312),
                                     (3.6, 417, 432)])
def test_sphere_counts_match_the_original_script(d, cd, se):
    c = builder.build(ZB, "sphere", {"diameter": d, "centre": 0, "prune": 2})
    assert (c.real_els.count("Cd"), c.real_els.count("Se")) == (cd, se)


def test_platelet_layers():
    c = builder.build(ZB, "platelet", {"ml": 4.5, "lx": 3, "ly": 3, "centre": 0})
    z = np.round(c.real_xyz[:, 2], 2)
    planes = sorted(set(z.tolist()))
    assert len(planes) == 9
    for zz in (planes[0], planes[-1]):
        assert {e for e, q in zip(c.real_els, z) if q == zz} == {"Cd"}


def test_icosahedron_magic_numbers():
    au = load("Au_COD_9008463.cif")
    for k, n in ((1, 13), (2, 55), (3, 147), (4, 309)):
        assert len(builder.build(au, "icosa", {"shells": k}).real_els) == n


def test_decahedron_counts():
    au = load("Au_COD_9008463.cif")
    assert len(builder.build(au, "deca", {"n": 2}).real_els) == 7
    assert len(builder.build(au, "deca", {"n": 3}).real_els) == 23


def test_stacking_sequences_give_four_bonds():
    for seq in ("AB", "ABC", "ABCB", "ABCABCABCABCACBACBACBACB"):
        st = shapes.stacked_structure(ZB, seq)
        lines, _ = st.bond_report(table_for(st))
        assert all("CN 4" in ln for ln in lines)
    with pytest.raises(builder.BuildError):
        shapes.check_sequence("ABCA")


def test_caps_do_not_overlap():
    c = builder.build(ZB, "sphere", {"diameter": 2.8, "centre": 0, "prune": 2,
                                     "caps": {"cation": "Cl", "anion": "H"}})
    x = c.real_xyz
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    np.fill_diagonal(d, 9)
    assert d.min() > 1.4
    assert c.coord[[i for i, e in enumerate(c.els) if e == "Cd"]].max() == 4


def test_dot_in_rod():
    wz = load("CdSe_wurtzite_COD_9016056.cif")
    rod = load("CdS_wurtzite_COD_9011663.cif")
    c = builder.build(wz, "dotrod", {"diameter": 3, "length": 8, "core": 2, "pos": 33}, table_for(wz), rod)
    assert set(c.real_els) == {"Cd", "Se", "S"}


def test_magnetite_mixed_valence():
    fe = load("Fe3O4_magnetite_COD_3000327.cif")
    ox, src = assumed_oxidation(fe.elements, fe.oxidation, fe.els)
    assert abs(ox["Fe"] - 8 / 3) < 1e-9 and src == "assumed"


@pytest.mark.parametrize("ext", [e for _n, e in export.FORMATS])
def test_exports(tmp_path, ext):
    c = builder.build(ZB, "tetra", {"N": 5})
    p = tmp_path / ("m" + ext)
    export.write(c, str(p), charge=0)
    assert p.stat().st_size > 100


def test_command_line(tmp_path):
    r = subprocess.run([sys.executable, "-m", "ncbuilder", "build", "CdSe zinc blende", "tetra", "N=6:7",
                        "--out", str(tmp_path)], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert sorted(os.listdir(tmp_path)) == ["tetra_N6_Cd56Se35.xyz", "tetra_N7_Cd84Se56.xyz"]


# ------------------------------------------------------------------ 1.5: scattering, speed
from ncbuilder import scatter, bonds  # noqa: E402


def test_form_factors_start_at_Z():
    from ncbuilder.elements import ELEMENTS
    for el in ("H", "O", "Cd", "Se", "Pb", "Au"):
        assert abs(scatter.form_factor(el, [0.0])[0] - ELEMENTS[el][0]) < 0.05


def test_debye_g_of_r_has_the_bond_peak():
    c = builder.build(ZB, "sphere", {"diameter": 2.4, "centre": 0, "prune": 2})
    pd = scatter.PairData(c.real_els, c.real_xyz)
    assert sum(int(h.sum()) for h in pd.h) == len(c.els) * (len(c.els) - 1) // 2
    Q = np.arange(0.005, 25, 0.005)
    d = scatter.debye(pd, Q, "xray", 0.005)
    r = np.arange(0.01, 10, 0.01)
    G = scatter.fourier(Q, d["F"], r, 1.0, 25.0)[0]
    m = r < 3.5
    assert abs(r[m][np.argmax(G[m])] - 2.63) < 0.05         # first peak: the Cd-Se bond
    m = (r > 3.5) & (r < 5)
    assert abs(r[m][np.argmax(G[m])] - 4.30) < 0.05         # second neighbours, a/sqrt(2)
    slope = np.polyfit(r[30:150], G[30:150], 1)[0]           # about -4 pi rho below the first peak
    rho = len(ZB.els) / ZB.volume
    assert -1.2 * 4 * np.pi * rho < slope < -0.3 * 4 * np.pi * rho


def test_partials_add_up():
    c = builder.build(ZB, "tetra", {"N": 5})
    pd = scatter.PairData(c.real_els, c.real_xyz)
    Q = np.arange(0.5, 20, 0.01)
    d = scatter.debye(pd, Q, "neutron", 0.005, partial=True)
    assert np.allclose(d["F_partial"].sum(0), d["F"])


def test_bragg_peaks_of_gold():
    au = load("Au_COD_9008463.cif")
    peaks = scatter.bragg_peaks(au, 4.0)
    a = au.cell[0]
    assert abs(peaks[0][0] - 2 * np.pi * np.sqrt(3) / a) < 1e-6 and peaks[0][2] == (1, 1, 1) and peaks[0][3] == 8
    assert abs(peaks[1][0] - 2 * np.pi * 2 / a) < 1e-6 and peaks[1][2] == (2, 0, 0)


def test_fast_bonds_match_brute_force():
    c = builder.build(ZB, "sphere", {"diameter": 3.0, "centre": 0, "prune": 0})
    t = table_for(ZB)
    P = {tuple(p) for p in bonds.find_pairs(c.xyz, c.els, t).tolist()}
    x = c.xyz
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    i, j = np.where((d <= 3.30) & (d >= 0.5))
    assert P == {(a, b) for a, b in zip(i.tolist(), j.tolist()) if a < b}
    assert abs(c.longest() - d.max()) < 1e-9


def test_series_more_shapes():
    from ncbuilder import series
    jobs = series.vary_series("prism", {"diameter": 2.0, "length": 4.0, "centre": 0, "prune": 2},
                              [(series.VARY["prism"][0], 2.0, 3.0, 0.5), (series.VARY["prism"][1], 4.0, 6.0, 2.0)])
    assert len(jobs) == 6 and {p["length"] for _s, p in jobs} == {4.0, 6.0}
