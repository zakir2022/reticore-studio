# Reticore Studio user guide

This guide goes through Reticore Studio in the order you would normally use
it: open a structure, find a site for a metal, place the metal and an
adsorbate, write the input files, and read the results back.

![Co porphyrin with an OH adsorbate](screenshots/guide/08-adsorbate.png)

Contents:

1. [Install and start](#1-install-and-start)
2. [A quick tour of the window](#2-a-quick-tour-of-the-window)
3. [Open a structure](#3-open-a-structure)
4. [Look around and measure](#4-look-around-and-measure)
5. [Edit the structure](#5-edit-the-structure)
6. [Find metal sites](#6-find-metal-sites)
7. [Place a metal](#7-place-a-metal)
8. [Add an adsorbate](#8-add-an-adsorbate)
9. [Set up a calculation](#9-set-up-a-calculation)
10. [Read the results](#10-read-the-results)
11. [Draw a free-energy diagram](#11-draw-a-free-energy-diagram)
12. [Build a molecule from scratch](#12-build-a-molecule-from-scratch)
13. [Mouse and keyboard](#13-mouse-and-keyboard)
14. [If something goes wrong](#14-if-something-goes-wrong)

The pictures use the porphine example that ships with the program
(also here as [`porphine.cif`](examples/porphine.cif)).

---

## 1. Install and start

Download the installer for your computer from the
[Releases page](https://github.com/zakir2022/reticore-studio/releases) and
double-click it.

| Computer | File to download | What to do |
|---|---|---|
| Windows | `ReticoreStudio-<version>-Windows-Setup.exe` | Run it. It adds a Start menu entry and a desktop shortcut. The installer is not signed yet, so Windows may show "Windows protected your PC": click More info, then Run anyway. |
| macOS | `ReticoreStudio-<version>-macOS.dmg` | Open it and drag the app to Applications. The first time, right-click the app and choose Open (it is not signed yet). |
| Linux | `ReticoreStudio-<version>-Linux.tar.gz` | Unpack it and run `ReticoreStudio`. |

Python and reticore are bundled, so nothing else has to be installed.
When the program starts, the 3D view is empty:

![Start screen](screenshots/guide/01-start.png)

The links in the middle open a file, load one of the two examples
(porphine and 2,2'-bipyridine), or start a new molecule. The same commands
are in the File menu.

## 2. A quick tour of the window

| Area | Where | What it is for |
|---|---|---|
| Menu bar | top | File, Edit, Build, View, Sites, Calculate, Results, Help |
| Toolbar | under the menus | Open, Save, Undo, Redo, the five tools (Select, Measure, Add atom, Change element, Delete), the current element, display style, labels, unit cell, Fit, and shortcuts to the Sites, Calculation and Results tabs. Hover over a button to see what it does. |
| 3D view | centre | The structure. Drag to rotate, scroll to zoom. |
| Panels | right | Four tabs in the order of the workflow: Structure, Sites, Calculation, Results |
| Status bar | bottom | Messages and hints on the left; formula, atom count, selection and current tool on the right |

Going through the tabs from left to right takes you from a structure to a
set of input files.

## 3. Open a structure

File > Open (Ctrl+O) reads CIF, XYZ, POSCAR/CONTCAR, PDB, Gaussian input
and Quantum ESPRESSO input. The two examples are in the same menu.

![File menu](screenshots/guide/02-file-menu.png)

After loading, the Structure tab shows an overview: name,
formula, atom count, whether it is periodic, the cell lengths and angles,
the volume and the shortest contact. The last line, Geometry check,
reports overlapping or isolated atoms. If there is a problem, the atoms
involved are listed under it.

![A structure loaded](screenshots/guide/03-structure.png)

The atom table under the overview lists every atom with its x, y and z
coordinates.

## 4. Look around and measure

Drag with the left mouse button to rotate, with the right button (or Ctrl
and the left button) to pan, and use the wheel to zoom. F fits the
structure to the window.

To measure, choose the Measure tool (key 2) and click two atoms for a
distance, three for an angle or four for a dihedral. The value is shown
in the top left corner of the 3D view.

![Measuring a distance](screenshots/guide/04-measure.png)

## 5. Edit the structure

Click atoms to select them; Shift+click adds to the selection. The editing
commands are in the Build menu:

![Build menu](screenshots/guide/05-build-menu.png)

* Change element of selected (for example N to P).
* Add hydrogens to fill valences. The geometry follows the hybridisation
  of each atom.
* Set bond length and Move selected atoms, for exact changes.
* Make supercell, Set unit cell, Remove unit cell, Wrap atoms into cell
  and Center structure, for periodic structures.
* Put molecule in a box, to make a periodic cell for plane-wave codes.

Ctrl+Z undoes a step and Ctrl+Y redoes it. File > Save structure as writes
CIF, XYZ, POSCAR, PDB, Gaussian or Quantum ESPRESSO input; File > Save
picture writes the 3D view as a PNG.

## 6. Find metal sites

In the Sites tab, click Find sites. Three kinds of site are searched for:
N4 pockets (porphyrin- and phthalocyanine-like cavities), N2 chelating
pairs (bipyridine-like), and open metal sites on metals already in the
framework. Symmetry-equivalent sites are merged, so each entry in the list
is a distinct site. Each entry lists its donor atoms, and the site is
marked in the 3D view.

![Sites found](screenshots/guide/06-sites-found.png)

## 7. Place a metal

Select a site in the list (or click its marker), enter the element and
its oxidation state, and click Place metal at selected site.

![Metal placed](screenshots/guide/07-metal-placed.png)

The metal goes into the site and the pocket N-H hydrogens are removed.
The status bar says how many were removed and gives the suggested charge
of the cell. Undo restores the hydrogens.

## 8. Add an adsorbate

After a metal is placed, the Add an adsorbate box shows the metal's charge
and the possible numbers of unpaired electrons. Pick an adsorbate (H, O,
OH, OOH, H2O, CO, COOH, CHO and others) and click Add to metal. It is put
on the open side of the metal, along the site normal. In the picture the
view has been rotated to show the Co-OH bond.

![OH adsorbed on cobalt](screenshots/guide/08-adsorbate.png)

## 9. Set up a calculation

In the Calculation tab, choose the program:

| Program | For |
|---|---|
| VASP, Quantum ESPRESSO, CP2K | periodic structures, plane waves |
| ORCA, Gaussian, GAMESS (also used for XMVB Cloud) | molecules and clusters |

![Calculation panel](screenshots/guide/09-calculation.png)

Then set the charge, multiplicity, method, basis set, whether to optimise
the geometry, the number of TD-DFT states, CPU cores, and for plane-wave
codes the k-points and cutoff. The charge and multiplicity are checked
against the electron count (an even number of electrons needs an odd
multiplicity). A note appears if a periodic structure is about to go to a
molecular code.

Preview input files shows each file before saving:

![Input preview](screenshots/guide/10-input-preview.png)

Save job folder writes all the files into one zip, to copy to the
cluster.

## 10. Read the results

In the Results tab, Open output file reads ORCA, Gaussian and GAMESS
output, VASP OUTCAR, and Quantum ESPRESSO and CP2K output. It shows the
final energy, whether the run converged, forces and magnetisation, and
loads the final geometry into the 3D view. For TD-DFT runs it also plots
the UV-Vis spectrum and lists the excitations (energy, wavelength,
oscillator strength, main transition).

## 11. Draw a free-energy diagram

The lower part of the Results tab draws free-energy diagrams with the
computational hydrogen electrode. Choose the reaction (HER, CO2RR, NO3RR
or CO2 cycloaddition), enter the total energy of each intermediate, and
click Draw diagram. The limiting potential and limiting step are given
under the plot. Gas-phase references, U and pH are under "Gas references
and conditions".

![Free-energy diagram](screenshots/guide/11-free-energy.png)

(The energies in the picture are made-up numbers, not results for this
structure.)

## 12. Build a molecule from scratch

Click "start a new molecule" in the empty window, or use File > New empty
structure, and pick the first atom from the periodic table:

![Periodic table](screenshots/guide/12-build-from-scratch.png)

With the Add atom tool (key 3), clicking an atom bonds a new atom of the
current element to it. Change element (key 4) and Delete (key 5) work the
same way. Build > Add hydrogens to fill valences adds the hydrogens at the
end.

## 13. Mouse and keyboard

| Action | How |
|---|---|
| Rotate / pan / zoom | left drag / right drag or Ctrl+drag / wheel |
| Fit to window | F |
| Select atoms | click, Shift+click to add more |
| Tools | 1 Select, 2 Measure, 3 Add atom, 4 Change element, 5 Delete |
| Select all | Ctrl+A |
| Delete selected | Delete or Backspace |
| Undo / redo | Ctrl+Z / Ctrl+Y |
| Open / save | Ctrl+O / Ctrl+S |
| Close a dialog, clear the selection | Esc |

## 14. Problems

* Help > User guide opens this page, and Help > Getting started gives a
  short summary inside the program.

  ![Help menu](screenshots/guide/13-help-menu.png)

* If the program does not start, look at the log file:
  Windows `%LOCALAPPDATA%\ReticoreStudio\reticore-studio.log`,
  macOS `~/Library/Logs/ReticoreStudio/`,
  Linux `~/.local/state/ReticoreStudio/`.
  You can also run `ReticoreStudio-debug` from the install folder, which
  shows the log in a console window.
* If the 3D view stays empty, the graphics driver may not offer WebGL to
  the embedded web view. Updating the driver usually helps; starting with
  `--browser` uses the normal web browser instead.
* For bugs, please [open an issue](https://github.com/zakir2022/reticore-studio/issues)
  with the log file attached.

---

Reticore Studio is built on the [reticore](https://github.com/zakir2022/reticore)
library. If you use it in published work, the reference is in the
[README](../README.md#citing).
