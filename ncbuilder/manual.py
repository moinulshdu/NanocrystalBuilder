"""The text of the Help menu. Each page is (title, text).
Markup: '## ' heading, '- ' bullet, four spaces = fixed-width line."""
from . import APP_NAME, __author__, __email__, __version__, __date__, __ai_assistance__, acknowledgment

PAGES = [
    ("User Manual", """
Nanocrystal Builder makes atom-by-atom models of nanocrystals from a crystal structure file (CIF) and saves them as .xyz files, ready for PDF analysis (for example with diffpy-cmi). It also draws the models as publication-quality pictures, in the style of VESTA.

It does, in one window, the work of the three original scripts: make_models (build the .xyz files), rotate_cluster (find a good view with the mouse) and draw_cluster (save a high-resolution, transparent PNG).

## 1. The window

The look (rounded buttons and boxes, sliders with a filled track and the value next to them, check boxes and tabs) is drawn by the app itself, so it is the same on Windows, macOS and Linux.

- Left: five tabs: Structure, Shape, Display, Series and Advanced.
- Right: the 3D view of the model. Above it: Fit, Default view, View along a, b, c and a list of directions and planes, and the AZIM / ELEV / ROLL boxes.
- Bottom: a status line (left) and the measurement read-out (right).

## 2. The Structure tab

The list shows the 27 CIF files that come with the app, always in alphabetical order (also after you add or remove files): metals (Ag, Au, Cu, Pd, Pt, Si), II–VI and III–V semiconductors (CdS, CdSe, CdTe, ZnS, ZnSe, ZnO, GaAs, InAs, InP), lead chalcogenides (PbS, PbSe), perovskites (CsPbBr3 cubic and orthorhombic, CsPbCl3) and oxides (CeO2, Fe3O4, TiO2 anatase). CdSe zinc blende (a = 6.077 Å) is selected when the app starts.

- 26 files come unchanged from the Crystallography Open Database (COD), which is free for everyone (CC0). Their names end in the COD number, for example "CdSe wurtzite (COD 9016056)".
- CdSe zinc blende was written for this app from published values (Lao et al., Phys. Rev. B 48, 11701, 1993), because COD has no CdSe zinc blende entry.
- Click a line to use that structure.
- Add CIF… adds your own file to the list. The app remembers your files for next time. If its name contains COD_ and a seven-digit number (as COD files downloaded with the number in the name, for example ZnO_COD_ID_1577381.cif), the app shows the COD link for it too.
- New… (or Tools › New Structure from Prototype) makes a CIF file for a common structure type from elements and lattice constants (section 17).
- Remove takes the selected structure off the list (after asking). The file itself is never deleted. Your own files come back with Add CIF…; built-in ones with Restore Built-in.
- Show unit cell draws one unit cell, with the atoms just outside it that complete the bonds, as in VESTA.
- Edit Structure… changes the cell or atom positions and saves a corrected copy (section 11).
- "What the file says" lists the space group, cell, atom sites, and the bonds around each site with their lengths. Notes point out anything unusual, for example uneven bonds to the same kind of neighbour, a file with two structures, or a 6H polytype cell. Bonds to different kinds of site may differ by nature (in magnetite, O bonds to one 4-coordinated and three 6-coordinated Fe) and are not flagged.
- At the bottom: the paper the structure comes from and, for COD files, the link to the COD entry, for example https://www.crystallography.net/cod/9016056.html. Cite the structure with this link (and the paper). Click the link to open it in your web browser; right-click copies it.

## 3. Bonds and the bond table

Two atoms are bonded when the distance between them lies inside the range set for that pair of elements, as in VESTA's bond table. Press Bond Table… (Shape tab, or Tools › Bond Table, Ctrl+T) to see and change the rules.

- By default only cation–anion pairs are bonded (Cd–Se, Pb–Br, Cs–Br …); two cations or two anions are not. A structure without anions (a metal) bonds every pair.
- The default longest bond is 1.25 × the sum of the two covalent radii, for example 3.30 Å for Cd–Se, 3.11 Å for Cd–S, 3.33 Å for Pb–Br and 4.55 Å for Cs–Br.
- Your changes are kept for next time. Restore Defaults brings back the standard values.

Bonds decide what is drawn, the coordination numbers, the polyhedra and which surface atoms the "Remove atoms with fewer than … bonds" rule takes away. They never move an atom.

## 4. The Shape tab

Choose a shape; the model is rebuilt as soon as you change a number.

Tetrahedron (exact, zinc blende). The same construction as the original script, so the files are identical atom for atom.

- Atoms per edge N: the number of surface-type atoms (Cd by default) along one edge. Your crystals with 8 to 11 Cd per edge are N = 8, 9, 10, 11.
- Corner truncation t: how many atom layers are removed from each of the four corners. t = 0 is the full tetrahedron.
- Truncate each corner separately: gives four boxes t1…t4, for crystals whose corners are not equally truncated.
- Edge truncation e: removes e layers along all six edges (rounded edges). 0 = sharp edges, as in the script.
- Surface atoms: which element sits on the corners, edges and faces (Cd-terminated or Se-terminated).
- Inner atoms need: the script only keeps a Se atom when all four of its Cd neighbours exist (4). Choosing 3 adds the Se atoms that cap each face with three bonds, 2 and 1 add more, giving a Se-rich surface.

Number of atoms in a full tetrahedron (t = 0, e = 0), CdSe:

    N    Cd    Se    edge between corner atoms
    8   120    84    3.01 nm
    9   165   120    3.44 nm
    10  220   165    3.87 nm
    11  286   220    4.30 nm

Perovskite nanocube (ABX3). For CsPbBr3 and other ABX3 perovskites, cubic or orthorhombic.

- Octahedra per edge n: the cube has n × n × n PbBr6 octahedra.
- Surface layer: CsBr (AX) puts a layer of Cs and Br on every face; PbBr2 (BX2) leaves the octahedra outermost.
- In tilted (orthorhombic) structures the cube follows the pseudo-cubic Pb–Pb directions, so the octahedra keep their tilts.

Shapes cut from the bulk crystal: sphere, cube, octahedron, cuboctahedron, hexagonal prism / rod, and custom facets. They work with any CIF, including wurtzite. Sizes are in nanometres.

- Centre on: the atom (or custom point, in fractions of the cell) placed at the centre of the shape. Different centres give different models of the same nominal size.
- Remove atoms with fewer than … bonds: 2 reproduces the original script (atoms hanging by one bond are removed, repeatedly). 0 keeps every atom.
- Custom facets: type one facet per line as h k l and its distance from the centre in Å. With "Add symmetry-equivalent facets" ticked, "1 1 1 12" means all four {111} faces of that polarity; "-1 -1 -1 9" the four opposite ones. Press Build after editing.

Unit cells: a block of na × nb × nc cells, drawn as VESTA does. Atoms on the far faces and atoms just outside that are bonded to atoms inside are shown, so every octahedron or tetrahedron is complete. They are display-only: the formula, the counts and the saved file hold exactly the cell contents (for example Pb4Cs4Br12 for orthorhombic CsPbBr3).

Nanoplatelet. A flat sheet a whole or half number of monolayers thick, as in CdSe nanoplatelets. Thickness is counted along [001] for cubic structures and along c for hexagonal ones; one monolayer is one cation and one anion layer (a/2 = 3.04 Å for CdSe zinc blende). A half number gives one more layer of the "Outer layers" element, so 4.5 ML CdSe has 5 Cd and 4 Se layers with Cd on both faces. Length and width set the lateral size.

Dot-in-rod. A spherical core of the structure picked on the Structure tab (for example CdSe wurtzite) inside a hexagonal rod of the "Rod material" (for example CdS wurtzite). The whole particle is built on the rod's lattice, so the core is strained to the rod. Core position: 0 % = at one end, 50 % = in the middle; 33 % is typical for CdSe/CdS dot-in-rods.

Wulff shape. Type the surface energy of each family of faces (only the ratios matter). Each face is placed at a distance proportional to its energy; Size is the distance between opposite faces of the lowest-energy family. Symmetry-equivalent faces are added.

Icosahedron and decahedron (one-element metals such as Au, Ag, Pt, Pd, Cu). These twinned particles cannot be cut from the bulk crystal. The icosahedron is a Mackay icosahedron with 13, 55, 147, 309, 561 … atoms; the decahedron is a pentagonal bipyramid of five twinned tetrahedra with n atoms per edge. Bonds use the nearest-neighbour distance of the CIF; the small strain of real twinned particles is built in.

"This model" shows the file name, formula, ratio, the longest distance in the model, the net formal charge, the bond rules in use, and how many atoms have each number of bonds. The charge uses the oxidation states in the CIF; most COD files have none, so the app assumes common ones that make the bulk crystal neutral (Cd +2, Se −2, Pb +2, Br −1; Fe +8/3 in Fe3O4) and says "assumed".

## 5. The Advanced tab

Changes applied on top of the shape from the Shape tab. The file name records each one. The tab is the last one and scrolls: use the mouse wheel over it to reach the lower sections.

Core / shell

- Shell material: any structure in the list with the same number of elements, for example CdS zinc blende around a CdSe core. Cations become shell cations and anions shell anions.
- Shell thickness: atom layers for tetrahedra and perovskite cubes, nanometres for the other shapes. The shell grows on every face of the core shape.
- The shell atoms sit on the core's lattice: a coherent, fully strained shell. The shell's own lattice parameter is not used.
- "This model" lists how many atoms are core and shell.

Lattice: Scale all distances to … % shrinks or stretches the whole model, for example 99.0 % for a 1 % lattice contraction.

Doping / alloying: replaces a chosen percentage of one element by another (for example 5 % of Cd by Mn), anywhere, only at the surface (atoms with fewer bonds than the interior), only inside, only in the core or only in the shell. The random seed fixes which atoms are chosen, so the same settings always give the same file; change the seed for another arrangement.

Slice through (view only): hides part of the model so that the inside can be seen, for example the core under a shell.

- Tick "Slice through the model" and choose the plane: (100), (010), (001), (110), (111) or a custom h k l.
- Position from centre: where the plane sits, in Å along its normal (0 = through the centre). Through Selected Atom puts it through the atom you clicked last.
- Remove the front half: hides every atom in front of the plane. Thin slab: shows only a slab of the chosen thickness around the plane, which gives a clean cross-section.
- Look at the Cut turns the model so that you look straight at the cut face.
- Only the picture changes. Saved and exported files keep every atom; pictures and animations show the slice as you see it.

Delete atoms (changes the saved model), as in VESTA:

- Select atoms in the picture: click one; Shift+click to add or remove more; or hold Ctrl (Cmd on a Mac) and drag a box to select everything inside it. Edit › Select All Visible Atoms (Ctrl+A) and Select Surface Atoms are in the Edit menu.
- Press Delete (or Backspace), or the Delete Selected button above the picture.
- Cut along a plane: type the plane h k l and its distance from the centre in Å, choose whether the atoms beyond the plane or behind it are removed, and press Cut. Distance of Selected Atom puts the plane through the atom you clicked last.
- Undo (Ctrl+Z) takes back the last deletion; Restore All brings every atom back.
- Deletions are applied to the saved .xyz and exported files, and the file name records them (for example _del12 or _cut111at5A).
- Deletions are kept when you change the display or the bond table. If you change the shape or its size, atoms deleted by hand are restored (they no longer exist in the new model), while plane cuts are applied again to the new model.

Stacking faults and polytypes (zinc blende and wurtzite structures)

- Tick "Build from this stacking sequence", or pick a preset: zinc blende (ABC), wurtzite (AB), 4H, 6H, a twin plane, or a stacking fault in zinc blende or wurtzite.
- Each letter is one cation–anion double layer in the close-packed positions A, B or C along [111] (zinc blende) or c (wurtzite). Two neighbouring letters must differ.
- The sequence repeats. To get a single fault, make the sequence longer than the particle, as the presets do.
- Bonds are ideal tetrahedra with the CIF's lattice constant. The model is cut from a hexagonal cell, so tetrahedra and perovskite cubes are not available; use a sphere, rod, platelet, Wulff or facet shape. The rod axis is the stacking axis.
- (h k l) and [u v w] in the view list and in plane cuts then refer to the hexagonal cell (c = stacking axis).

Capping atoms (passivation)

- Tick "Cap every dangling bond". The app finds every bond an atom has in the bulk crystal but not in the model and puts one capping atom along it: the "On cations" element on cations, the "On anions" element on anions (Cl and H by default). Leave a box empty for no caps there.
- The distance is the sum of the covalent radii (Se–H 1.51 Å, Cd–Cl 2.46 Å). When caps from several atoms would pile up at the same missing atom, they are merged into one bridging cap on that atom's site.
- Capping is done before atoms are deleted by hand. It needs atoms on crystal sites, so it is not available for icosahedra, decahedra or scaled models.
- "This model" shows the caps and the new net charge, so you can see how many charged (X-type) ligands would balance the particle. Caps are written to the saved files like any other atom.

Clear All Modifications switches everything on this tab off, including the slice, stacking, caps and all deletions.

## 6. Saving models

- File › Save XYZ… (or the button). The suggested name follows the original script, for example tetra_N9_Cd165Se120.xyz or trunc_N10_t2_Cd204Se149.xyz. The file is centred at the origin; line 2 holds the formula and the shape tag. Coordinates are in Å along the crystal axes, whatever way the picture is turned.
- File › Export Model As… writes PDB, CIF (P1), VASP POSCAR, extended XYZ, LAMMPS data (atom_style atomic, with masses), GROMACS .gro, and inputs for Gaussian (.gjf), ORCA (.inp) and CP2K (.cp2k). A nanocrystal is placed in a box with 10 Å of empty space on every side; a unit-cell model keeps its own cell (rotated to the LAMMPS / GROMACS convention where needed).
- Gaussian, ORCA and CP2K inputs get the net formal charge of the model and the matching spin multiplicity. The method and basis set written in them are placeholders: change them before running. Check the CP2K pseudopotential names against your files.

## 7. The Series tab (many models at once)

For screening a measured PDF against every candidate:

- Tetrahedra: every N in a range, every corner truncation from 0 up to your limit, optional edge truncation, optionally all unequal corner combinations and both terminations.
- Spheres: a range of diameters, optionally centred on each kind of atom.
- "Apply the Advanced tab" adds the shell, scaling, doping, stacking sequence and capping atoms from the Advanced tab to every model. Deleted atoms and plane cuts are not applied to the series.
- More shapes: cubes, octahedra, cuboctahedra, rods, platelets, Wulff shapes, perovskite cubes, dot-in-rods, icosahedra and decahedra. Choose the shape and the number to vary (for example the thickness of a platelet in monolayers), with from, to and step. Tick "Also vary a second number" to get every combination, for example rods of several widths and lengths. All other numbers come from the Shape tab.
- The line below counts the models before you start.
- Choose Folder and Write Files… writes one .xyz per model and models_summary.csv (file, atoms, number of each element, ratio, longest distance, charge), which opens in Excel.
- Settings that would give exactly the same atoms as another model are written once; they are listed under "Left out".
- Write the 15 Models of the Original Script… reproduces that script's output exactly.

The "Surface atoms" and "Inner atoms need" choices on the Shape tab and the bond table also apply to the series.

## 8. Looking at the model

- Drag with the left button: rotate. Shift + drag: roll. Right (or middle) button drag: move. Wheel: zoom.
- Fit and Default view (AZIM 35, ELEV 15) are above the picture; "View along" a, b, c or [111] looks down a crystal direction. The View menu also has a*, b*, c*.
- The list next to a, b, c holds directions in square brackets, [111], [110], [100], and planes in round brackets, (100), (010), (001), (110), (101), (011), (111). Pick one to look along that direction, or straight at that plane (along its normal).
- The list is editable: type your own, for example (2 1 0), [1 -1 0] or just 1 1 2 (plain numbers mean a plane), and press Enter or Go. Your own entries are added to the end of the list and kept for next time.
- View › Face Any Plane does the same. For cubic crystals the (100) view equals the view along a.
- AZIM and ELEV are the same angles as in rotate_cluster.py and draw_cluster.py. Type numbers and press Enter, or use Tools › Copy View Angles to get the line "AZIM, ELEV = …".
- Turn a corner up (Display tab) turns a tetrahedron corner to point up, as APEX_UP did. It is switched on for tetrahedra and off for other shapes.

## 9. The Display tab

- Style: ball and stick, space filling, sticks, wireframe, or polyhedra.
- Sliders: atom size, bond thickness, perspective (0 = parallel projection, as in the scripts), depth fading, shine, polyhedra opacity.
- Options: black outlines, crystal axes, unit-cell edges, a scale bar, two-colour or grey bonds. With perspective switched on, the scale bar is true for atoms at the depth of the model centre and says "(at centre)".
- Colour by number of bonds: atoms with fewer bonds than the interior are coloured yellow (3 bonds), red (2), magenta (1). A quick way to see the surface.
- Labels: element, atom number (the line number in the .xyz file) or number of bonds.
- Elements: click a colour box to change an element's colour; change its radius in Å. The starting colours are Cd green and Se orange, as in draw_cluster.py.

Polyhedra, as in VESTA:

- Tick "polyhedron" next to each element that should sit inside a polyhedron (for example Pb, or Pb and Cs). Each element uses its own colour. Ticking one switches the style to Polyhedra.
- Each face is shaded by how it faces the light; flat faces made of several triangles are drawn as one face, with dark edges.
- Bonds inside the polyhedra are hidden. Bonds between two elements without polyhedra (for example Cs–Br when only Pb has polyhedra) are hidden too, so the picture stays clean.
- Polyhedra need at least … ligands: atoms with fewer bonded neighbours (often surface atoms) get no polyhedron. Set 3 to also close surface atoms with three neighbours.
- Dopant and shell elements get polyhedra automatically when their host element has them.

Display settings never change the .xyz file.

## 10. Measuring

Click atoms (they get a pink ring and a number):

- 1 atom: its coordinates, number of bonds and distance from the centre.
- 2 atoms: distance. 3 atoms: angle at the second atom. 4 atoms: torsion angle.
- Click an atom again to deselect it; click empty space or press Esc to clear.
- With more than four atoms selected (Shift+click or Ctrl+drag), the line below the picture shows how many are selected; they can then be deleted.

## 11. Editing a structure

Tools › Edit Structure… (or the button on the Structure tab) shows the cell and every atom site of the current structure.

- Change any number; the symmetry operations stay the same.
- For a 2H wurtzite file, Ideal Wurtzite Position moves the anion to the height that gives four equal bonds for the file's own a and c (z = 1/4 + a²/3c² above the cation).
- Save as New CIF… writes a copy under a new name and adds it to the structure list. The original file is never changed.

## 12. Saving pictures, vector images and animations

- File › Save Image… or Save Transparent PNG…. Choose the size of the longest side (3600 pixels = 6 inches at 600 dpi, as in draw_cluster.py), a transparent or coloured background, and whether empty space is trimmed. The picture is what you see, drawn at high resolution.
- File › Save Vector Image (SVG)… (or SVG… on the Display tab) writes the picture as a vector image. Atoms are shaded circles, bonds are lines, polyhedra are polygons and labels are text, so the image stays sharp at any size and can be edited in Inkscape, Illustrator or PowerPoint, or placed in a paper. Choose a transparent background and whether empty space is trimmed.
- File › Save Rotating Animation (GIF)… turns the model once around. A window sets:
  - Time for one full turn (default 4 s): larger is slower, smaller is faster.
  - Frames per turn (default 36): more frames give smoother motion and a bigger file.
  - Longest side (default 640 pixels), the axis (vertical or horizontal) and the direction.
  The window shows how long each frame lasts; Defaults puts the starting values back. Your last choices are kept.

## 13. Sessions

File › Save Session… stores everything needed to come back to a model: the structure file, all Shape, Advanced and Series settings, display settings, element colours, polyhedra, bond table and the view. File › Open Session… restores it. Session files end in .ncb and can be shared with someone who has the same CIF file.

## 14. Scattering and PDF (simulated)

Tools › Scattering and PDF (Ctrl+D) opens one window for everything the model would give in a scattering experiment. Choose the plot from the list at the top:

- I(Q): the scattered intensity per atom from the Debye equation (logarithmic axis). The rise at low Q is the small-angle scattering of the whole particle.
- S(Q), the total scattering structure function, and F(Q) = Q[S(Q) − 1].
- G(r), the pair distribution function: the Fourier transform of F(Q) from Qmin to Qmax, as PDFgetX3 and diffpy-cmi do it.
- Powder pattern against 2θ or against Q.
- 2D detector image: the powder rings on a flat detector.
- Projection image: a HAADF-STEM-like picture along the current view.

Everything is simulated from the model; nothing is fitted and no measured data are read.

Settings

- Radiation: X-rays (Waasmaier–Kirfel form factors) or neutrons (scattering lengths). Source: Cu, Mo or Ag Kα, three synchrotron energies, or a custom wavelength. The energy and the largest Q the wavelength can reach are shown.
- Qmin and Qmax: the range used for G(r). Leaving out Q below Qmin removes the particle's small-angle scattering, as in a measurement, so G(r) has the usual negative slope (−4πρr) below the first peak.
- Uiso: thermal motion of every atom in Å² (0.005 is typical at room temperature). It damps the peaks of I(Q) and broadens those of G(r).
- Qdamp: instrument resolution damping of G(r) (0 = perfect instrument; 0.02–0.05 for a real PDF beamline).
- Show partials draws the contribution of each pair of elements (for example Cd–Cd, Cd–Se, Se–Se); they add up to the total.
- Lorch window smooths the cut-off at Qmax: smaller ripples, broader peaks.
- Powder pattern: calculate from this model (Debye equation, so the size and shape of the particle broaden the peaks), from the bulk crystal of the CIF (Bragg peaks with the instrument width and an optional crystal size), or both, each scaled so that its strongest peak is 100. The strongest bulk peaks are labelled with h k l. Tick the polarization factor for a laboratory X-ray tube.
- Detector: sample–detector distance, detector width and the number of pixels in the picture. The highest Q reached at the edge and the corner is shown; moving the mouse over the image gives 2θ, Q and d at that point.
- Projection: probe size and how strongly heavy atoms stand out (Z to the power 1.7 is usual for HAADF).
- Follow the model in the main window: the plot updates when you change the model.

Help › Equations (Scattering and PDF) lists every equation used, with references and a worked example, so the curves can be reproduced in any program. Save Data writes the curve with a header listing every setting: .gr for G(r), .xy for powder patterns, .csv for the rest, 32-bit TIFF for images. Save Picture writes a 1800 × 1200 PNG at 300 dpi.

The pair distances are counted in the background (a few hundredths of a second for 1000 atoms, a few seconds for 20 000), so the window never freezes. The calculation was checked against diffpy-cmi's DebyePDFCalculator: F(Q) agrees to 0.001 %.

## 15. Opening an XYZ file

File › Open XYZ (view only)… shows any .xyz file with the same drawing tools, for example a model refined elsewhere.

## 16. Desktop shortcut

Tools › Create Desktop Shortcut puts a Nanocrystal Builder icon on your desktop (and in the Start menu or applications menu). If you move the app folder, start the app from its new place and create the shortcut again.

## 17. New structure from a prototype

Tools › New Structure from Prototype (or New… on the Structure tab) writes a CIF file for fcc, bcc or hcp metals, diamond, zinc blende, wurtzite, rock salt, CsCl, fluorite or cubic perovskite. Type the elements and the lattice constants (a; c and u for wurtzite and hcp) from a paper or handbook. Estimate from Radii fills in a rough starting value from covalent radii, often several % off. Save CIF and Open adds the file to the list.

## 18. Analysing a model

Tools › Analyse Model shows the size (longest distance, extent along the three main axes, radius of gyration, diameter of the sphere with the same volume), how many atoms of each element sit on the surface (fewer bonds than in the bulk), the number of missing bonds, the coordination numbers and the shortest, mean and longest bond for each pair. Copy Report copies the text; Save Atom Table writes a CSV with every atom's position, number of bonds and whether it is a surface, shell or capping atom.

## 19. Command line (optional)

Models can also be built without the window, for scripts and large batches. Open a terminal (Command Prompt, Terminal) in the app folder and type, for example:

    python -m ncbuilder list
    python -m ncbuilder info "CdSe wurtzite"
    python -m ncbuilder build "CdSe zinc blende" tetra N=9 t=1
    python -m ncbuilder build "CdSe zinc blende" tetra N=6:11 --out models
    python -m ncbuilder build "CdSe zinc blende" sphere diameter=2:4:0.4 --out spheres
    python -m ncbuilder build "CdSe wurtzite" prism diameter=3 length=6 --caps Cl,H -o rod.pdb
    python -m ncbuilder build Au icosa shells=4 -o au309.xyz

A number written as start:stop or start:stop:step makes one model for each value. python -m ncbuilder build --help lists every shape and option (core/shell, dot-in-rod, stacking, caps, doping, scaling, file type). The results are the same files the window writes.
"""),
    ("Quick Start", """
## Start the app

- Windows: double-click "Start Nanocrystal Builder (Windows).bat".
- macOS: double-click "Start Nanocrystal Builder (macOS).command". The first time, right-click it › Open › Open.
- Linux: run start_nanocrystal_builder.sh.

If NumPy or Pillow is missing, a window asks whether to install it. Nothing is installed without your OK.

## One model in five steps

- Structure tab: leave "CdSe zinc blende" selected.
- Shape tab: Shape = Tetrahedron. Set Atoms per edge N (8 to 11 for your crystals).
- Set Corner truncation t (0 = none).
- Check formula and atom counts under "This model".
- Press Save XYZ….

## All candidates for one crystal

- Series tab: N from 8 to 11, corner truncation 0 to 3.
- Tick "Also corners truncated by different amounts" if you want those too.
- Press Choose Folder and Write Files… and pick your models folder.

## A VESTA-style unit cell with polyhedra

- Structure tab: pick a structure (or Add CIF…), then Show Unit Cell.
- Display tab: tick "polyhedron" next to the centre element (for example Pb).

## A figure

- Rotate with the mouse until it looks right.
- File › Save Transparent PNG….
"""),
    ("Detailed Instructions", """
## How the tetrahedron is built

Zinc blende is two interpenetrating fcc lattices, one of Cd and one of Se, shifted by (¼, ¼, ¼)a. Every Cd position is written as i·e1 + j·e2 + k·e3 with the fcc vectors e1 = (0, ½, ½)a, e2 = (½, 0, ½)a, e3 = (½, ½, 0)a.

- A tetrahedron with N atoms per edge is all positions with i, j, k ≥ 0 and i + j + k ≤ N − 1. With l = N − 1 − i − j − k, the four numbers (i, j, k, l) say how far an atom is from each of the four faces.
- Corner truncation t removes atoms with any of i, j, k, l larger than N − 1 − t. Per-corner truncation uses a different t for each of the four numbers.
- Edge truncation e removes atoms for which the sum of any two of i, j, k, l is larger than N − 1 − e.
- A Se atom sits at (i, j, k) + (¼, ¼, ¼)a and bonds to the Cd atoms (i, j, k), (i+1, j, k), (i, j+1, k), (i, j, k+1). It is kept when at least "Inner atoms need" of these exist (4 in the original script).
- For Se termination the roles of the two elements are exchanged.

Full tetrahedron: Cd = N(N+1)(N+2)/6 and Se = (N−1)N(N+1)/6. Edge between corner atoms = (N − 1) · a/√2 (4.297 Å per step for CdSe).

All four faces of this tetrahedron are {111} faces of the same polarity (Cd-rich with Cd termination). The four corners are equivalent, so truncations (2, 1, 0, 0) and (0, 0, 1, 2) describe the same crystal; the Series tab writes only one of them.

## What truncation does to the shape

- t = 0: sharp tetrahedron.
- Small t: each corner is replaced by a small triangular {111} facet of the opposite polarity.
- t = (N − 1)/2: the truncation facets meet; the shape is an octahedron.
- The largest t the app accepts is ¾(N − 1); beyond it no atom is left.

## How cut shapes are built

A block of the bulk crystal is generated around the chosen centre; atoms outside the shape are removed; then atoms with fewer bonds than the limit are removed, repeatedly, until none is left.

- Sphere: atoms within diameter/2 of the centre (centre on a Cd atom and limit 2 = original script).
- Cube: six {100} planes. Octahedron: eight {111} planes. Cuboctahedron: both sets; the ratio slider moves the {111} planes in and out.
- Hexagonal prism: six side planes and two end planes; axis c for hexagonal structures, [111] for cubic ones.
- Custom facets: each line h k l d is the plane with Miller indices (h k l) at d Å from the centre. With symmetry on, all planes equivalent under the space group's point operations are added. In zinc blende (1 1 1) and (−1 −1 −1) are not equivalent, which is how tetrahedral and truncated shapes arise.

Because {111} faces of a polar crystal come in two kinds, cut shapes are usually not stoichiometric. The net formal charge line tells you by how much.

## How the perovskite cube is built

The app finds the three roles from the formula: X is the element three times as common (Br), B the cation closest to X (Pb), A the other (Cs). From one Pb it takes the vectors to its six nearest Pb neighbours as the pseudo-cubic axes and gives every atom whole-number coordinates along them (Pb on even numbers, Br with one odd number, Cs with three).

- Pb atoms within n octahedra are kept, with all Br bonded to them, so every octahedron is complete.
- CsBr surface: Cs atoms up to and including the outer layer are kept, (n + 1)³ of them. PbBr2 surface: only the Cs inside the cube of Pb atoms, (n − 1)³.
- Because the coordinates are rounded, tilted octahedra in orthorhombic CsPbBr3 keep their tilts.

## How core/shell models are built

- Tetrahedron: the outer tetrahedron has N + 4s atoms per edge for a shell of s layers (one layer on each of the four faces). Truncated corners and edges grow by the same number of layers. The atoms of the original N-tetrahedron, placed in its middle, are the core.
- Perovskite cube: n + 2s octahedra per edge; the inner n are the core.
- Cut shapes: every face moves out by the shell thickness; atoms inside the original shape are the core.
- Shell atoms then take the shell's elements (cation → cation, anion → anion). All atoms stay on the core's lattice.

## How unit cells are drawn

The cell contents are the atoms with fractional coordinates from 0 up to (but not including) 1. Copies at 1 (far faces, edges, corners) and atoms outside the cell that are bonded to atoms in or on the cell are added for display, as VESTA does. They complete the coordination polyhedra but are not counted or saved.

## Reading CIF files

The app reads the cell, the symmetry operations and the atom sites, and applies the operations to fill the cell. It needs no extra crystallography package.

- If a file holds several structures, the first is used (the bundled CdSe wurtzite file also contains the zinc blende structure; the app tells you).
- If the file has no symmetry operations, the listed atoms are used as they are (P1). Files from ICSD, COD, Materials Project and VESTA include them.
- Partly occupied sites are treated as fully occupied, with a note.
- Charges such as Cd2+ are read as the element Cd; the oxidation numbers are used for the formal-charge line and to tell cations from anions in the bond table.

## Suggested workflow for PDF screening

- Write the series for N = 8 to 11 with the truncations you consider possible.
- Open models_summary.csv to see sizes and compositions side by side.
- Fit each .xyz to the measured PDF with your diffpy-cmi script (Debye PDF calculator for discrete particles) and compare Rw.
- Look at the best candidates in the app, colour them by number of bonds, and save figures.
"""),
    ("Equations (Scattering and PDF)", """
Every curve in Tools › Scattering and PDF is calculated from the atom positions of the model (or, for "bulk crystal", from the CIF) with the equations below. Nothing else goes in, so you can reproduce any curve in MATLAB, Python, Excel, Origin or any other program. Symbols: N atoms in the model, positions r_i (Å), element of atom i written α or β, Q the scattering vector (1/Å), r a distance (Å).

## 1. Pair distances

    r_ij = | r_i − r_j |        for every pair i < j   (N(N−1)/2 pairs)

For speed the app sorts the distances of each pair of elements (α, β) into bins 0.005 Å wide and keeps, for each bin k, the number of pairs n_αβ,k and their mean distance r_αβ,k. Using the mean distance makes the result the same as summing over every pair one by one (to about 1 part in 10⁵); with a spreadsheet you can simply use every r_ij.

## 2. Scattering power of each atom

X-rays: the Waasmaier–Kirfel form factor of the neutral atom [2], with s = Q / 4π (1/Å):

    f_α(Q) = c + Σ_{m=1..5} a_m · exp(−b_m · s²)

The eleven numbers a1…a5, c, b1…b5 for each element are in ncbuilder/scatdata.py (from the DABAX table f0_WaasKirf.dat). f_α(0) equals the atomic number Z. Example, Au: a = 16.7774, 19.3172, 32.9797, 5.59545, 10.5769; c = −6.27908; b = 0.122737, 8.62157, 1.2569, 38.0088, 0.000601.

Neutrons: the bound coherent scattering length, the same at every Q [3]:

    f_α(Q) = b_α         (in fm; for example Cd 4.83, Se 7.97)

Averages over the model, with c_α = N_α / N the fraction of atoms of element α:

    ⟨f⟩  = Σ_α c_α f_α(Q)
    ⟨f²⟩ = Σ_α c_α f_α(Q)²

## 3. Intensity: the Debye equation [1]

Every atom vibrates with the same isotropic mean-square displacement U = Uiso (Å²). For a pair, the Debye–Waller factor is exp(−Q²(U_i + U_j)/2) = exp(−Q²U).

    I(Q)/N = ⟨f²⟩ + (2/N) Σ_{i<j} f_i(Q) f_j(Q) · sin(Q r_ij)/(Q r_ij) · exp(−Q² U)

The first term is each atom with itself (r = 0, where sin x / x = 1). With the bins of section 1 the double sum becomes Σ_{α≤β} f_α f_β Σ_k n_αβ,k sin(Q r_αβ,k)/(Q r_αβ,k). The app plots I(Q)/N, the intensity per atom (electron units² for X-rays, fm² for neutrons). (U is related to the B factor by B = 8π²U.)

## 4. Total scattering structure function and reduced structure function [4, 5]

Faber–Ziman normalisation [4]:

    S(Q) = 1 + [ I(Q)/N − ⟨f²⟩ ] / ⟨f⟩²
    F(Q) = Q · [ S(Q) − 1 ]                       (1/Å)

Partial contributions of each pair of elements (they add up exactly to F(Q); S_αβ is the same without the factor Q):

    F_αβ(Q) = 2Q f_α f_β / (N ⟨f⟩²) · Σ_{pairs of α and β} sin(Q r_ij)/(Q r_ij) · exp(−Q² U)

## 5. Pair distribution function G(r) [5, 6, 7]

    G(r) = (2/π) ∫_{Qmin}^{Qmax} F(Q) · M(Q) · sin(Q r) dQ  ×  exp(−(Qdamp · r)² / 2)

- M(Q) = 1, or with the Lorch window [8]: M(Q) = sin(πQ/Qmax) / (πQ/Qmax).
- Qdamp is the instrument resolution damping, as in PDFgui and diffpy-cmi [6, 7]; 0 = perfect instrument.
- The app evaluates F(Q) on a grid from 0.005 to Qmax with step ΔQ = 0.005 1/Å and replaces the integral by the sum Σ F(Q_n) M(Q_n) sin(Q_n r) ΔQ_n (only Q_n between Qmin and Qmax). G(r) is given at r = 0.01, 0.02, … Å, in 1/Å².
- Why Qmin matters for a nanoparticle: the Debye equation also contains the small-angle scattering of the whole particle. Leaving out Q < Qmin, as in a measurement, removes it, so G(r) ≈ R(r)/r − 4πρ₀ r γ₀(r): the usual negative baseline, curved by the particle's shape function γ₀(r) [6]. Here R(r) = (1/N⟨f⟩²) Σ_{i≠j} f_i f_j δ(r − r_ij) and ρ₀ is the number density.
- Check: this calculation agrees with the DebyePDFCalculator of diffpy-cmi; F(Q) to within 0.001 %.

## 6. Powder pattern

Conversion between Q and the scattering angle 2θ for wavelength λ:

    Q = 4π sin(θ) / λ            2θ = 2 · arcsin( Q λ / 4π )

This model (Debye):

    I(2θ) = I(Q(2θ))/N · P(2θ)
    P(2θ) = (1 + cos² 2θ) / 2      (polarization of an unpolarised laboratory beam [9]; P = 1 if unticked)

The size and shape of the particle broaden the peaks by themselves, because the model is finite.

Bulk crystal (Bragg peaks from the CIF). With the cell vectors as the rows of the matrix L, the reciprocal vectors are the rows of B = 2π (L⁻¹)ᵀ, and for every h, k, l:

    G_hkl = h·a* + k·b* + l·c*          Q_hkl = | G_hkl |
    F_hkl = Σ_j f_j(Q_hkl) · exp(2πi (h x_j + k y_j + l z_j)) · exp(−U Q_hkl² / 2)

(sum over all n_c atoms of the unit cell, fractional coordinates x_j, y_j, z_j). Reflections with the same Q are added, so the multiplicity is included. The powder intensity on the same scale as I(Q)/N is [9]:

    I_bulk(Q) = (2π² / (n_c V_c)) Σ_hkl |F_hkl|² / Q_hkl² · g(Q − Q_hkl)  +  ⟨f²⟩ (1 − exp(−Q² U))

- V_c is the cell volume (Å³). The last term is the thermal diffuse background that keeps the total equal to ⟨f²⟩ at high Q.
- g is a Gaussian of unit area with full width at half maximum w = √(w_inst² + w_size²):

    w_inst = (4π/λ) · cos θ · Δ2θ / 2         (Δ2θ = instrument FWHM in radians)
    w_size = 2π K / L                          (Scherrer [10], K = 0.94, L = crystal size in Å)

Each curve is then scaled so that its strongest point is 100, and the polarization factor P(2θ) is applied as above.

## 7. 2D detector image

A flat detector at distance D (mm) perpendicular to the beam, beam in the middle. For the pixel at (x, y) mm:

    R = √(x² + y²)       2θ = arctan(R / D)       Q from 2θ as in section 6
    I_pixel = I(Q) · cos³(2θ) · P(2θ)

- cos³(2θ) is the solid angle of a flat pixel relative to one at the centre [9].
- Pixels within 4 mm of the beam centre (beam stop) are left blank.
- The picture shows log10 of the intensity when "Logarithmic scale" is ticked. Q at the detector edge is calculated with R = width/2, at the corner with R = width/√2.

## 8. Projection image (HAADF-STEM-like)

The atoms are turned with the view matrix of the main window, (x′, y′, z′) = R · r_i, and each adds a Gaussian spot:

    image(x, y) = Σ_i Z_i^n · exp( −[(x − x′_i)² + (y − y′_i)²] / (2σ²) ),    σ = FWHM / 2.3548

FWHM is the probe size ("Resolution"), n ≈ 1.7 for incoherent high-angle annular dark-field imaging [11]. Pixel size 0.15 Å. This is a picture of incoherent Z-contrast only, not a multislice electron-wave simulation.

## 9. Other numbers the app shows

- Bonds: atoms i and j of elements α and β are bonded when min_αβ ≤ r_ij ≤ max_αβ (Bond Table). Default max_αβ = 1.25 (r_cov,α + r_cov,β) with the covalent radii of Cordero et al. [12], min = 0.5 Å.
- Net formal charge: q = Σ_i ox(element of atom i), with the oxidation states of the CIF or the assumed ones shown in "This model".
- Diameter of the sphere with the same volume: d = (6 V / π)^(1/3) with V = N · V_c / n_c.
- Radius of gyration: R_g = √( (1/N) Σ_i | r_i − r_mean |² ).

## 10. Worked example to check your own calculation

The 13-atom Au icosahedron (Shape: Icosahedron, 1 shell; Au COD 9008463, a = 4.07825 Å, nearest-neighbour distance a/√2 = 2.8838 Å). Its 78 pair distances take four values:

    r (Å)     number of pairs
    2.7426        12        centre to surface
    2.8838        30        neighbours on the surface
    4.6660        30
    5.4852         6        opposite corners

With X-rays and Uiso = 0 (sections 2 to 4, all atoms Au so ⟨f⟩² = ⟨f²⟩ = f²):

    Q (1/Å)    f_Au(Q)    I(Q)/N      S(Q)       F(Q)
    2.0        70.6332    1627.013    0.32612    −1.34777
    4.0        58.0866    1501.386    0.44498    −2.22008
    6.0        48.0810    1688.266    0.73029    −1.61827

For example at Q = 2: I/N = f² · [1 + (2/13) Σ n sin(Q r)/(Q r)], S = I/(N f²), F = 2 (S − 1). Save Data in the Scattering window writes the full curves with every setting in the header, for comparison.

## References

- [1] P. Debye, "Zerstreuung von Röntgenstrahlen", Annalen der Physik 351, 809–823 (1915).
- [2] D. Waasmaier and A. Kirfel, "New analytical scattering-factor functions for free atoms and ions", Acta Crystallographica A 51, 416–431 (1995). doi:10.1107/S0108767394013292
- [3] V. F. Sears, "Neutron scattering lengths and cross sections", Neutron News 3(3), 26–37 (1992). doi:10.1080/10448639208218770
- [4] T. E. Faber and J. M. Ziman, "A theory of the electrical properties of liquid metals III", Philosophical Magazine 11, 153–173 (1965). doi:10.1080/14786436508211931
- [5] T. Egami and S. J. L. Billinge, Underneath the Bragg Peaks: Structural Analysis of Complex Materials, 2nd ed., Pergamon (Elsevier), Oxford (2012).
- [6] C. L. Farrow and S. J. L. Billinge, "Relationship between the atomic pair distribution function and small-angle scattering: implications for modeling of nanoparticles", Acta Crystallographica A 65, 232–239 (2009). doi:10.1107/S0108767309009714
- [7] P. Juhás, T. Davis, C. L. Farrow and S. J. L. Billinge, "PDFgetX3: a rapid and highly automatable program for processing powder diffraction data into total scattering pair distribution functions", Journal of Applied Crystallography 46, 560–566 (2013). doi:10.1107/S0021889813005190
- [8] E. Lorch, "Neutron diffraction by germania, silica and radiation-damaged silica glasses", Journal of Physics C 2, 229–237 (1969). doi:10.1088/0022-3719/2/2/305
- [9] B. E. Warren, X-Ray Diffraction, Addison-Wesley (1969); Dover reprint (1990).
- [10] P. Scherrer, "Bestimmung der Größe und der inneren Struktur von Kolloidteilchen mittels Röntgenstrahlen", Nachrichten von der Gesellschaft der Wissenschaften zu Göttingen, Mathematisch-Physikalische Klasse, 98–100 (1918).
- [11] P. Hartel, H. Rose and C. Dinges, "Conditions and reasons for incoherent imaging in STEM", Ultramicroscopy 63, 93–114 (1996). doi:10.1016/0304-3991(96)00020-4
- [12] B. Cordero et al., "Covalent radii revisited", Dalton Transactions, 2832–2838 (2008). doi:10.1039/b801115j
"""),
    ("How It Is Built", """
The app is written in Python and uses only three things: tkinter (windows and menus, part of Python), NumPy (atom positions, bonds, distances) and Pillow (the picture).

    Nanocrystal Builder.pyw              starts the app
    Start Nanocrystal Builder (...)      double-click launchers
    ncbuilder/
        bootstrap.py     checks and installs packages, then opens the window
        cif.py           CIF reader and writer, bond report
        bonds.py         bond table: rules for each pair of elements
        builder.py       tetrahedra, perovskite cubes, cut shapes, unit cells,
                         core/shell, doping, scaling, .xyz writer
        shapes.py        platelets, Wulff shapes, dot-in-rods, icosahedra,
                         decahedra, stacking sequences, capping atoms
        prototypes.py    New Structure from Prototype
        analysis.py      Tools › Analyse Model
        cli.py           the command line (python -m ncbuilder build …)
        export.py        PDB, CIF, POSCAR, extended XYZ, LAMMPS, GROMACS,
                         Gaussian, ORCA and CP2K files
        series.py        whole families of models and the summary table
        scatter.py       Debye equation, S(Q), F(Q), G(r), Bragg peaks,
                         detector and projection images
        scatter_window.py  the Scattering and PDF window
        scatdata.py      X-ray form factors and neutron scattering lengths
        plotting.py      the plots of that window (drawn with Pillow)
        theme.py         the look of buttons, boxes, sliders and tabs
        render.py        the 3D picture (PNG) and vector image (SVG)
        app.py           the main window, tabs, menus, saving, sessions
        editor.py        Bond Table and Edit Structure windows
        help_window.py   Help, Python Packages and About windows
        manual.py        the text you are reading
        shortcuts.py     Tools › Create Desktop Shortcut
        elements.py      colours and radii of the elements
        structures/      the 27 bundled CIF files (26 from COD, unchanged)
    web/                 the web app (phone and browser), plain JavaScript:
        index.html, css/app.css      the page and its look
        js/core.js       CIF reader, bonds and every builder (a port of the
                         Python files above; tests/web checks both give the
                         same atoms)
        js/worker.js     builds and scattering in the background
        js/viewer.js     the 3D view (three.js, graphics card)
        js/main.js       panels, controls, saving, share links
        js/scatter.js, exports.js, plot.js, data.js, help.js
        sw.js, manifest  offline use and "add to home screen"
    tests/               automatic checks of both apps
        icon.png / .ico / .icns

The picture is drawn without OpenGL: atoms, bonds and polyhedron faces are sorted from back to front and painted as shaded sprites and polygons. This works on any computer. While you turn a big model (over 2500 atoms) the atoms are drawn as shaded disks into a depth buffer with array operations, without bonds, which is several times faster; the full picture comes back when you let go.

Bonds are found with a cell list built entirely from array operations, the longest distance is found by comparing only the outermost atoms, and polyhedra with identical surroundings are worked out once. A 20 000-atom model is built and shown in under a second.

The tetrahedron and sphere builders were checked against the original make_models script: all fifteen of its models are reproduced atom for atom. The folder tests/ holds automatic checks of this and of the other builders; GitHub runs them on Windows, macOS and Linux each time the code changes.
"""),
    ("Web App (Phone and Browser)", """
Nanocrystal Builder also runs in a web browser, on a phone, a tablet or a computer, with nothing to install. Open the web address once; after that it also works without internet, and it can be added to the home screen like an app (iPhone and iPad: Share › Add to Home Screen; Android: menu › Install app or Add to Home screen; computer: the install icon in the address bar). Everything is calculated on your own device; no structure or model is ever uploaded.

## The screen

- The model fills the whole screen. One finger turns it; two fingers pinch to zoom and drag to move it; double-tap fits it to the screen. With a mouse: drag to turn, right-drag to move, wheel to zoom, Shift+drag to roll.
- Tap an atom to see what it is; tap more atoms for distances, angles and torsion angles. Tap empty space to clear. Long-press an atom to select it for deleting.
- The round buttons along the bottom (on a wide screen, down the left side) open the panels: Structure, Shape, Display, Advanced, Series, Scattering, Save and Help.
- A panel floats over the model and is see-through, so the model stays visible behind it. While you drag a slider, the panel fades almost completely so you can watch the change; it comes back when you let go. The "See-through panels" slider is the exception: the panel stays, so you can see how see-through it becomes.
- Drag the panel's handle down to make it smaller, or press the minimise button (—) to tuck it away; tap the same round button to open it again. On a wide screen the panel sits at the side and can be pinned open.
- The small buttons at the top right fit the model, look along a, b or c, and give the default view. The More list next to them holds directions in square brackets, [111], [110], [100], planes in round brackets, (100), (010), (001), (110), (101), (011), (111), and a*, b*, c*: pick one to look along that direction or straight at that plane. "Type your own…" takes any other, for example (2 1 0) or [1 -1 0] (plain numbers mean a plane); your own entries are added to the list and kept for next time.
- Display › Look: light or dark panels, and how see-through they are.

## Differences from the desktop app

- The same 27 structures, shapes, core/shell, stacking, caps, doping, bond table, analysis, scattering (with the equations of Help › Equations) and file formats. Models are identical atom for atom; the random arrangement of dopants differs from the desktop app (each is repeatable with its own seed).
- Models up to 50 000 atoms; phones are comfortable up to about 15 000.
- Series: up to 200 models, downloaded as one zip file.
- Pictures are PNG (up to 4000 pixels, transparent if wanted). SVG vector images and GIF animations are only in the desktop app.
- No desktop shortcut, Python Packages window or command line (they do not apply in a browser).
- Share Link (Save panel) puts the model and view into a web address, so a colleague opens exactly the same model. It works for the built-in structures; your own CIF files stay on your device and are not part of the link.
"""),
    ("Keyboard Shortcuts", """
On a Mac use Cmd instead of Ctrl.

## Files

- Ctrl+O: open a CIF file
- Ctrl+S: save the model as XYZ
- Ctrl+B: go to the Series tab
- Ctrl+E: save image
- Ctrl+Shift+E: save transparent PNG
- Ctrl+Shift+V: save vector image (SVG)
- Ctrl+Q: quit

## View (click the picture first)

- Arrow keys: rotate by 5°
- Shift + Left / Right: roll
- + and −: zoom
- F: fit to window
- Ctrl+R: default view
- 1 to 5: ball and stick, space filling, sticks, wireframe, polyhedra

## Editing

- Delete or Backspace: delete the selected atoms (click the picture first)
- Ctrl+Z: undo the last deletion
- Ctrl+A: select all visible atoms (click the picture first)
- Esc: clear the selection

## Other

- F5: rebuild the model
- Ctrl+T: bond table
- Ctrl+D: Scattering and PDF window
- Tools › Analyse Model, Tools › New Structure from Prototype: no shortcut
- F1: this manual

## Mouse

- Left drag: rotate. Shift + left drag: roll.
- Right or middle drag: move. Wheel: zoom.
- Click an atom: select for measuring.
- Shift+click: add an atom to the selection (or remove it).
- Ctrl+drag (Cmd+drag on a Mac): select all atoms inside a box.
"""),
    ("Troubleshooting", """
## The app does not start

- Windows, "Python was not found": install Python 3.9 or newer from python.org and tick "Add python.exe to PATH" during installation. If you use Anaconda or Miniconda, open "Anaconda Prompt", go to the app folder and run:  python "Nanocrystal Builder.pyw"
- macOS, "cannot be opened because it is from an unidentified developer": right-click the .command file › Open › Open. This is needed only once.
- macOS, "permission denied": the file lost its "executable" mark when unzipped. In Terminal type  chmod +x  followed by a space, drag the .command file into the window, and press Enter.
- Linux, "No module named tkinter": install the package python3-tk.

## Packages

- "Install Missing Packages" fails: check the internet connection; on a work computer pip may be blocked. Ask your administrator, or install in your own environment:  python -m pip install numpy Pillow
- The app uses whichever Python the launcher finds first. Help › Python Packages… shows which one.

## CIF files

- "No atom sites with fractional coordinates were found": the file is not a structure CIF (some are powder-pattern or reflection files).
- Too few atoms in the cell: the file has no symmetry operations. Export it again with symmetry operations (in VESTA: File › Export Data › CIF).
- A note says the bonds are uneven: the file's own atom positions give bonds of different lengths. Check against the paper the file comes from; Tools › Edit Structure can save a corrected copy.
- Tetrahedron is not offered: exact tetrahedra need a zinc blende type structure. Use Custom facets for other structures. With a stacking sequence switched on (Advanced tab) the structure is hexagonal, so tetrahedra are not offered either.
- The COD link does not open: your computer has no default web browser set. Right-click the link to copy it.

- A built-in structure is missing from the list: it was removed. Press Restore Built-in (or File › Restore Built-in Structures).

## Bonds and polyhedra

- Bonds are missing (a model falls apart into layers or chains): a bond is longer than the limit for that pair. Open Tools › Bond Table and raise Max for that pair. "What the file says" lists the real bond lengths around each site.
- Too many bonds: lower Max, or untick the pair.
- No polyhedra: choose style Polyhedra and tick "polyhedron" next to an element on the Display tab. Surface atoms with fewer neighbours than "Polyhedra need at least" get none.
- An element changed or a shell was added and the bonds look wrong: the new pair has a default rule; check it in the bond table.

## Models

- "These facets do not enclose a volume": add more facets or tick "Add symmetry-equivalent facets".
- "This truncation removes every atom": lower the truncation.
- "The shell material must have as many elements as the core": choose a shell structure with the same number of elements (for example CdS or ZnS around CdSe).
- "Perovskite cubes need an ABX3 perovskite structure": the file must contain three elements in the ratio 1 : 1 : 3.
- Atom counts differ from another program: check the centre, the bond table and the "fewer than … bonds" limit.
- "Capping needs atoms on crystal sites": caps cannot be added to icosahedra, decahedra or scaled models. Switch off scaling, or cap first and scale the exported file elsewhere.
- "A stacking sequence uses only the letters A, B and C" / "Two neighbouring layers cannot be in the same position": fix the sequence; remember that it repeats, so the last letter must differ from the first.
- Dot-in-rod "Choose the rod material": pick a structure with the same number of elements as the core, such as CdS wurtzite for a CdSe core.
- Icosahedron or decahedron is not offered: they are for one-element metals only.

## Slicing and deleting

- The slice shows nothing new: check that "Slice through the model" is ticked and that the position lies inside the model (0 = centre). Press Look at the Cut.
- Delete does nothing: click the picture first so it has the keyboard focus, or use the Delete Selected button.
- Deleted atoms came back: the shape or its size was changed, so the hand-deleted atoms no longer existed. Plane cuts are kept; delete the atoms again in the new model.
- The series files are missing my deletions: the Series tab builds every model fresh; deletions apply to the model in the window only.

## Picture

- Rotating is slow: models above about 2500 atoms are drawn as disks without bonds while you drag and redrawn fully when you stop. Polyhedra are the slowest style for very big models; Wireframe is the fastest.

## Scattering window

- "Not calculated: …": the message says which number to change (for example Qmin must be smaller than Qmax).
- The bulk curve is missing: "Bulk crystal" needs a model built from a CIF, not an opened .xyz file.
- G(r) has strong ripples: raise Qmax or tick Lorch window. A big upturn at low r means Qmin is too small for this particle size.
- Neutrons give "No neutron scattering length": an element without a tabulated length (rare); use X-rays.
- No scale bar: tick Scale bar on the Display tab. With perspective on, it shows the scale at the model centre.

## Sessions

- "The structure file is missing": the CIF named in the session was moved or deleted. Put it back, or open the CIF first and rebuild the model by hand.

## Desktop shortcut

- The shortcut stopped working: the app folder was moved or renamed. Start the app from the launcher and create the shortcut again.
- Windows, "could not be created": company computers sometimes block PowerShell. Right-click the .bat file › Send to › Desktop (create shortcut).
- Linux, "Untrusted application launcher": right-click the icon › Allow Launching.
"""),
    ("Limitations", """
Nanocrystal Builder covers the model-building and drawing features of VESTA and CrystalMaker that matter for nanocrystal models. It is not a full replacement for those programs.

## What it does not do

- No electron-density maps, isosurfaces, or volumetric data.
- Scattering is simulated only: no fitting to measured data (use diffpy-cmi or PDFgui for that). One Uiso for every atom; no anomalous scattering, absorption, Compton or multiple scattering; no electron diffraction. The projection image is a simple incoherent (HAADF-like) picture, not a multislice simulation.
- Atoms can be deleted, but not moved or added by hand; no structure relaxation or energy calculation.
- Capping atoms are single atoms on dangling bonds, not real ligand molecules; no surface reconstruction: surfaces are ideal cuts of the bulk structure.
- Stacking sequences use ideal tetrahedra; the file's own wurtzite u value is not kept in stacked models.
- No anisotropic displacement ellipsoids; sites with partial occupancy are treated as full.
- No magnetic or modulated structures; CIF files without symmetry operations are read as P1.
- Exact tetrahedra exist only for zinc blende. A wurtzite "tetrahedron" has to be defined with Custom facets.
- Core/shell models are coherent only: the shell takes the core's lattice (in a dot-in-rod, the core takes the rod's). A relaxed shell, a graded interface or interdiffusion is not built. Platelets have no core/shell option yet.
- Icosahedra and decahedra are for one-element metals; Marks and Ino truncations of the decahedron are not built.
- Perovskite cubes follow the pseudo-cubic directions; surfaces other than CsBr- and PbBr2-terminated {100} are not built.
- Vector images are SVG only (open them in Inkscape or Illustrator to save PDF or EPS). Polyhedra and depth fading are drawn with transparency, which a few very old programs do not show.

## Practical limits

- Up to 30 000 atoms per model. Above a few thousand atoms the picture is slow because it is drawn without the graphics card.
- Scattering of very large models: counting the pair distances grows with the square of the number of atoms (about 5 s for 20 000 atoms); it runs in the background.
- Element radii are ionic radii for common ions and are meant for pictures only. Bond limits come from covalent radii and can be changed in the bond table.
"""),
    ("Privacy & Safety", """
## Short version

Nanocrystal Builder works entirely on your computer. It does not connect to the internet, collects no data and has no accounts, advertising or tracking. The web app is the same: the page is downloaded once, and from then on every calculation runs in your browser on your own device; structures and models are never uploaded. It keeps your settings and your own CIF files in the browser's local storage on that device only (clear them with your browser's "clear site data").

## The only time the internet is used

If NumPy or Pillow is missing, the app asks whether to install it. Only if you say yes does it run Python's own installer (pip), which downloads the package from the official Python Package Index. Clicking the email address in the About window opens your own mail program. Clicking a COD link under "What the file says" opens that page in your own web browser; the app itself does not download anything.

## What the app reads and writes

- Reads: the CIF, XYZ and session files you open, and the 27 CIF files in its own folder.
- Writes: the model files (.xyz, .pdb, .cif, POSCAR, extended XYZ, LAMMPS, GROMACS, Gaussian, ORCA, CP2K), models_summary.csv, atom tables (CSV), pictures (PNG, SVG), animations, sessions, and edited or new CIF files you save, in the places you choose.
- Writes: a small settings file (display settings, your bond-table changes, last folders, your CIF list and the built-in files you removed from it, your own view entries, animation settings). Windows: %APPDATA%\\NanocrystalBuilder. macOS: ~/Library/Application Support/NanocrystalBuilder. Linux: ~/.config/NanocrystalBuilder. You can delete it at any time.
- Writes: a desktop shortcut, only when you choose Tools › Create Desktop Shortcut.

It never changes or deletes your CIF files: Edit Structure always saves a new copy and refuses to overwrite the original. Saving a single file over an existing one asks first. The Series tab replaces files of the same name in the folder you choose, without asking for each one.

## How this was checked

- The program code contains no network code; the only places that can reach outside the app are the pip installer, the mail link and the COD links described above.
- The app's full test run (building, drawing, saving, help windows) was repeated on a computer with the network switched off for the program, and everything worked.

## Safety of the files

The app is plain Python text files that you can open and read. There is no installer and nothing runs in the background after you close the window.
"""),
]


def full_text():
    """The whole manual as one Markdown document."""
    out = ["# %s %s – User Manual\n" % (APP_NAME, __version__)]
    for title, body in PAGES:
        out.append("\n# %s\n" % title)
        out.append(body.strip("\n") + "\n")
    out.append("\n# About\n\n%s %s, %s. Idea, design and direction: %s (%s).\n\n%s\n\n%s\n"
               % (APP_NAME, __version__, __date__, __author__, __email__, __ai_assistance__, acknowledgment()))
    return "\n".join(out)
