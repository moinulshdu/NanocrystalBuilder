# Changelog

## 2.0.2 – December 2026

- Windows: a pinned taskbar button now shows the Nanocrystal Builder icon and name and starts the app. Before, it showed the Python icon. Unpin the old Python button and pin the app again.

## 2.0.1 – December 2026

- Web app: the View bar has a More list with the same directions and planes as the desktop app ([111], [110], [100], (100), (010), (001), (110), (101), (011), (111), a*, b*, c*), plus "Type your own…" for any other; your own entries are kept for next time.
- Web app: the Display panel no longer disappears while the "See-through panels" slider is dragged; the panel stays so you can see the change. The row of any other slider being dragged now has a border and shadow, so it stays visible when the panels and the background have the same colour.

## 2.0 – December 2026

- Web app for phones, tablets and computers (folder web/): the model fills the screen, the controls float over it in see-through panels that fade while a slider is dragged and can be minimised; touch gestures; light or dark panels. Same structures, shapes, modifications, bond table, analysis, scattering and file formats as the desktop app, built in a background thread and drawn with the graphics card. Works offline and can be added to the home screen; share links; sessions; series as a zip. Checked atom for atom against the desktop app (tests/web).
- Help › Equations (Scattering and PDF): every equation behind the simulated curves, with references and a worked example to reproduce them in any program.
- Help › Web App page.

## 1.5 – December 2026

- New look: rounded buttons and boxes, sliders with a filled track and their value, custom check boxes and radio buttons, flat tabs; the same on Windows, macOS and Linux.
- Scattering and PDF window (Tools menu, Ctrl+D), all simulated from the model: I(Q), S(Q), F(Q), G(r) with partials, powder pattern against 2θ or Q (model by the Debye equation, bulk crystal by Bragg peaks with h k l labels), 2D detector image, HAADF-like projection image. X-rays or neutrons, common sources and wavelengths, Qmin, Qmax, Uiso, Qdamp, Lorch window. Save data (.gr, .xy, .csv, TIFF) and pictures. Checked against diffpy-cmi. Replaces the pair-distance window.
- Series tab: more shapes (cubes, octahedra, cuboctahedra, rods, platelets, Wulff shapes, perovskite cubes, dot-in-rods, icosahedra, decahedra), varying one or two numbers.
- Much faster: bonds, pruning, longest distance and polyhedra are vectorised (a 13 600-atom sphere is built and shown in 0.6 s instead of 15 s); big models turn smoothly with a quick depth-buffer picture.

## 1.4 – December 2026

- Structure library: 27 structures, 26 of them unchanged files from the Crystallography Open Database (CC0) plus CdSe zinc blende. The list is always alphabetical, also after adding or removing files.
- "What the file says" ends with the source paper and the COD link to cite (clickable; right-click copies). The COD number is read from the file name (…_COD_1234567.cif or …_COD_ID_1234567.cif) or from the file.
- Uneven-bond notes compare only bonds to the same kind of site (no false note for spinels such as magnetite).
- New shapes: nanoplatelet (whole or half monolayers), Wulff shape from surface energies, dot-in-rod, Mackay icosahedron and decahedron (metals).
- Stacking faults, twins and polytypes for zinc blende and wurtzite (Advanced tab).
- Capping atoms on every dangling bond, with bridging caps where several would meet (Advanced tab).
- Net formal charge with assumed oxidation states when the CIF has none (mixed valence such as Fe 8/3 in Fe3O4).
- New Structure from Prototype (Tools menu, or New… on the Structure tab).
- Tools › Analyse Model: size, surface atoms, missing bonds, bond lengths, atom table (CSV).
- Export to LAMMPS, GROMACS, Gaussian, ORCA and CP2K.
- Command line: python -m ncbuilder list / info / build, with ranges such as N=6:11.
- Automatic tests (tests/, run by GitHub on Windows, macOS and Linux) and CITATION.cff.

## 1.3 – December 2026

- Structure list: Add CIF… and Remove (takes a file off the list without deleting it); Restore Built-in brings removed built-in files back.
- View along: one editable list of directions [uvw] and planes (hkl) next to a, b, c, with your own entries remembered; the second row of buttons is gone.
- Modify tab renamed Advanced and moved to the end.
- Save Vector Image (SVG).
- Rotating GIF: choose the time for one turn (speed), frames per turn, size, axis and direction; defaults 4 s, 36 frames, 640 pixels.
- Number boxes are compact instead of stretching across the panel.
- Bundled CIF files rewritten from the published values (same atoms), each naming its source paper.

## 1.2 – December 2026

- Slice through (Modify tab): hide the front half of the model or show a thin slab along (100), (010), (001), (110), (111) or any plane, to see a core under its shell. View only; files keep every atom.
- Face plane buttons (100), (010), (001), (110), (111) and a box for any (h k l), on a second row above the picture.
- Delete atoms as in VESTA: click, Shift+click or Ctrl+drag a box, then Delete; cut along any plane; Undo and Restore All. New Edit menu with Select All and Select Surface Atoms.
- Scale bar fixed: it was hidden whenever Perspective was not exactly 0, and could be too long when zoomed in.
- Tab names without numbers; the Modify tab scrolls.

## 1.1 – December 2026

- Bond table for each pair of elements (Tools › Bond Table, Ctrl+T), replacing the single "longest bond" value. Fixes CIF files whose bonds are not all equal (for example the bundled CdS wurtzite file, which was drawn as flat layers).
- Unit cells are drawn as in VESTA: atoms on the far faces and bonded atoms just outside the cell complete every polyhedron; they are not counted or saved. The formula now shows the true cell contents.
- Polyhedra: around several elements at once, each in its own colour; faces shaded by the light, coplanar triangles merged, dark edges; bonds inside hidden; minimum number of ligands.
- "What the file says" lists the bonds around each site and notes uneven ones.
- Edit Structure: change cell and positions, ideal wurtzite position, save as a new CIF.
- New shape: perovskite nanocube (ABX3), CsBr or PbBr2 surface, cubic or orthorhombic. Cubic CsPbBr3 added to the bundled structures.
- New Modify tab: core/shell, lattice scaling, random doping/alloying.
- Export as PDB, CIF, VASP POSCAR and extended XYZ; rotating GIF; save and open sessions.
- Series can apply the Modify settings to every model.

## 1.0 – November 2026

- First version: CIF reader, exact zinc blende tetrahedra with corner and edge truncation, shapes cut from the bulk, series export with summary table, 3D view with five styles, measuring, PNG export, pair-distance curve, full Help menu, Python Packages window, desktop shortcut.
