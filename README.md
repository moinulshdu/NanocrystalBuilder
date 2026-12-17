# Nanocrystal Builder

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25296552.svg)](https://doi.org/10.5281/zenodo.25296552)

Atom-by-atom models of nanocrystals from CIF files, saved as `.xyz` files for PDF analysis, with publication-quality, VESTA-style pictures.

It combines three earlier scripts in one window: building the models (`make_models`), finding a view with the mouse (`rotate_cluster`) and saving a high-resolution transparent PNG (`draw_cluster`).

**Download:** [latest release](https://github.com/moinulshdu/NanocrystalBuilder/releases/latest) (Windows, macOS, Linux; needs Python 3.9 or newer).

**Web app:** [open in your browser](https://moinulshdu.github.io/NanocrystalBuilder/) on a phone, tablet or computer, nothing to install; it also works offline and can be added to the home screen.

<p align="center">
  <img src="docs/screenshots/main-window.png" width="820" alt="Main window: a truncated CdSe tetrahedron coloured by number of bonds">
</p>

## What it does

- Reads any CIF file; add and remove structures in the list (always alphabetical). **27 structures are included**: 26 unchanged files from the free [Crystallography Open Database](https://www.crystallography.net/cod/) (metals, II–VI and III–V semiconductors, PbS/PbSe, CsPbBr3/CsPbCl3 perovskites, CeO2, Fe3O4, TiO2) and CdSe zinc blende. The app shows the source paper and the COD link to cite for each.
- **New Structure from Prototype:** fcc, bcc, hcp, diamond, zinc blende, wurtzite, rock salt, CsCl, fluorite or cubic perovskite from elements and lattice constants.
- Lists the bonds around every site of a CIF and points out uneven ones; **Edit Structure** saves a corrected copy (for example an ideal wurtzite position).
- **Bond table** for each pair of elements, like VESTA's.
- Exact zinc blende tetrahedra with N atoms per edge, corner truncation (equal or per corner), edge truncation, Cd or Se termination.
- **Perovskite nanocubes** (CsPbBr3, cubic or orthorhombic) with CsBr- or PbBr2-terminated surfaces.
- Spheres, cubes, octahedra, cuboctahedra, hexagonal prisms/rods, **nanoplatelets** (whole or half monolayers), **Wulff shapes** from surface energies and custom facets (h k l distance), cut from any structure.
- **Dot-in-rod** particles (for example a CdSe core in a CdS rod), **icosahedra and decahedra** for metals.
- Unit cells drawn as in VESTA, with the atoms outside the cell that complete each polyhedron (display only).
- **Advanced:** core/shell (for example CdSe/CdS), slice through the model to see the core, lattice scaling, random doping or alloying with a fixed seed, **stacking faults, twins and polytypes** (zinc blende / wurtzite), **capping atoms** on every dangling bond, net formal charge.
- **Delete atoms** as in VESTA: click, Shift+click or box-select and press Delete, or cut along any plane; Undo and Restore All.
- Series: writes every candidate model in a range (tetrahedra, spheres and ten more shapes, one or two numbers varied) plus a summary table.
- 3D view: look along a, b, c or any direction [uvw], or straight at any lattice plane (hkl); ball and stick, space filling, sticks, wireframe, shaded coordination polyhedra around several elements; element colours and radii; perspective, depth fading, outlines, labels, axes, unit cell, scale bar; colouring by number of bonds.
- Measuring: distances, angles and torsion angles by clicking atoms.
- Saving: XYZ, PDB, CIF, VASP POSCAR, extended XYZ, **LAMMPS, GROMACS, Gaussian, ORCA, CP2K**; PNG up to 8000 pixels (transparent if wanted); SVG vector images; rotating GIF with adjustable speed; sessions.
- **Analyse Model:** size, surface atoms, missing bonds, bond lengths, atom table (CSV).
- **Equations** for every simulated curve, with references, in Help.
- **Command line** for batches: `python -m ncbuilder build "CdSe zinc blende" tetra N=6:11 --out models`.
- **Scattering and PDF** (simulated): I(Q), S(Q), F(Q), G(r) with partials, powder patterns (Debye for the model, Bragg for the bulk), 2D detector images and HAADF-like projections, for X-rays or neutrons.

The fifteen models of the original script are reproduced atom for atom; automatic tests check this on Windows, macOS and Linux.

## Screenshots

<p align="center">
  <img src="docs/screenshots/core-shell-slice.png" width="410" alt="CdSe/CdS core/shell tetrahedron sliced through the centre">
  <img src="docs/screenshots/perovskite-polyhedra.png" width="410" alt="CsPbBr3 nanocube with PbBr6 octahedra">
</p>
<p align="center">
  <img src="docs/screenshots/unit-cell-bond-report.png" width="410" alt="Wurtzite unit cell drawn as in VESTA, with the bond report of the CIF file">
  <img src="docs/screenshots/series.png" width="410" alt="Series tab: every candidate model in one go">
</p>

## Starting the app

You need Python 3.9 or newer (python.org). NumPy and Pillow are installed for you, after asking, if they are missing.

| System  | Double-click                                   |
|---------|------------------------------------------------|
| Windows | `Start Nanocrystal Builder (Windows).bat`      |
| macOS   | `Start Nanocrystal Builder (macOS).command` (first time: right-click › Open) |
| Linux   | `start_nanocrystal_builder.sh`                 |

Then choose **Tools › Create Desktop Shortcut** once to get a desktop icon.

## Python packages

| Package | Used for |
|---------|----------|
| numpy   | atom positions, bonds, distances |
| Pillow  | the 3D picture and PNG files |
| tkinter | windows and menus (comes with Python) |

**Help › Python Packages…** shows what is installed.

## Documentation

The full manual is in the app (**Help**, F1) and in [USER_MANUAL.md](USER_MANUAL.md): user manual, quick start, detailed instructions, how it is built, keyboard shortcuts, troubleshooting, limitations, privacy and safety.

## Privacy

The app works offline, collects nothing and sends nothing. The internet is used only if you agree to install a missing package.

## Project layout

```
Nanocrystal Builder.pyw              starts the app
Start Nanocrystal Builder (...)      double-click launchers (Windows, macOS, Linux)
ncbuilder/                           the app (see Help › How It Is Built)
ncbuilder/structures/                the 27 bundled CIF files (26 from COD)
web/                                 the web app (plain JavaScript; three.js for the 3D view)
tests/                               automatic checks (python -m pytest tests; node tests/web/check_golden.mjs)
docs/screenshots/                    pictures used in this README
USER_MANUAL.md                       the full manual (also in the app: Help, F1)
```

## License

MIT License for the app, see [LICENSE](LICENSE). The 26 COD files are from the Crystallography Open Database, which places its data in the public domain (CC0); they are included unchanged. Please cite each structure you use with its COD link and paper (the app shows both under "What the file says").

## Credits and acknowledgment

Idea, design and direction: **moinulshdu** (moinulshdu@gmail.com). The code and documentation were written with the help of Claude, an AI assistant made by Anthropic.

Free for anyone to use, share and build upon.

## How to cite

If Nanocrystal Builder helps your work, please cite it:

> Islam, M. M. (2026). *Nanocrystal Builder* (Version 2.0.2) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25296552

```bibtex
@software{islam_nanocrystal_builder,
  author    = {Islam, Md Moinul},
  title     = {Nanocrystal Builder},
  year      = {2026},
  version   = {2.0.2},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25296552},
  url       = {https://doi.org/10.5281/zenodo.25296552}
}
```

The **Cite this repository** button on this page (right-hand side) gives the same reference in APA and BibTeX. The Zenodo page behind the DOI offers more styles and lists every version. Please also cite the crystal structures you used: the app shows the paper and COD link for each.

The CdSe zinc blende file was written for this app from published values (Lao et al., Phys. Rev. B 48, 11701, 1993), since COD has no entry for it. The other 26 structures come from COD; see the link shown in the app for each.
