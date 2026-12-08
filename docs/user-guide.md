# Reticore Studio user guide

This guide takes you through Reticore Studio one screen at a time, from
installing it to a free-energy diagram. Everything works with the mouse.
You don't need Python, a terminal or any input-file syntax.

<p align="center">
  <img src="screenshots/guide/08-adsorbate.png" alt="Reticore Studio with a cobalt porphyrin and an OH adsorbate" width="860">
</p>

**Contents**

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

You can follow along with the same file used in the pictures:
[`porphine.cif`](examples/porphine.cif). On that page, use the download
button (*Download raw file*) to save it.

---

## 1. Install and start

Download the installer for your computer from the
[Releases page](https://github.com/zakir2022/reticore-studio/releases) and
double-click it.

| Computer | File to download | What to do |
|---|---|---|
| **Windows** | `ReticoreStudio-<version>-Windows-Setup.exe` | Run it. It adds a Start menu entry and a desktop shortcut. If Windows says *"Windows protected your PC"*, click **More info**, then **Run anyway**. (The installer is not signed yet.) |
| **macOS** | `ReticoreStudio-<version>-macOS.dmg` | Open it and drag the app to **Applications**. The first time, right-click the app and choose **Open**, because it is not signed yet. |
| **Linux** | `ReticoreStudio-<version>-Linux.tar.gz` | Unpack it and double-click `ReticoreStudio`. |

Python, reticore and every library come bundled inside, so you don't need
to install anything else. Start the app, and you'll see this:

![Start screen](screenshots/guide/01-start.png)

The four buttons in the middle are the quickest way in. **Open file…** opens
your own structure. **Porphine example** and **Bipyridine example** load
ready-made structures. **Build from scratch** lets you draw a molecule atom
by atom.

## 2. A quick tour of the window

| Area | Where | What it is for |
|---|---|---|
| **Menu bar** | top | File, Edit, Build, View, Sites, Calculate, Results, Help |
| **Toolbar** | under the menus | Open, Save, Undo and Redo, the five tools (Select, Measure, Add atom, Change, Delete), the current element, the display style, labels, the unit cell and Fit |
| **3D view** | centre | Your structure. Drag to rotate, scroll to zoom. |
| **Panels** | right | Four tabs that follow the workflow: **Structure → Sites → Calculation → Results** |
| **Status bar** | bottom | Formula, atom count, what is selected and the current tool |

Work through the four tabs on the right from left to right, and you will
go from a structure to finished calculation inputs.

## 3. Open a structure

Choose **File → Open…** (or press **Ctrl+O**) and pick your file. Studio
reads CIF, XYZ, POSCAR/CONTCAR, PDB, Gaussian input and Quantum ESPRESSO
input. The same menu has the bundled examples under **Examples**.

![File menu](screenshots/guide/02-file-menu.png)

When the file is loaded, the **Structure** panel shows an overview: name,
formula, atom count, whether it is periodic, the cell lengths and angles,
the volume and the shortest contact. The green **LOOKS FINE** badge means
the structure check found no overlapping or isolated atoms. If it finds a
problem, the badge turns into a warning and the message tells you which
atoms to look at.

![A structure loaded](screenshots/guide/03-structure.png)

The atom table under the overview lists every atom with its x, y and z
coordinates.

## 4. Look around and measure

* **Rotate:** drag with the left mouse button.
* **Pan:** drag with the right button, or hold Ctrl and drag.
* **Zoom:** use the mouse wheel. Press **F** to fit the structure to the window.

To measure, pick the **Measure** tool (or press **2**) and click atoms:

* two atoms give a **distance**,
* three give an **angle**,
* four give a **dihedral**.

The value appears in a box at the top right of the 3D view.

![Measuring a distance](screenshots/guide/04-measure.png)

## 5. Edit the structure

Select atoms by clicking them. Hold **Shift** to select more than one. The
**Build** menu has the editing tools:

![Build menu](screenshots/guide/05-build-menu.png)

* **Change element of selected…** for example, swap N for P.
* **Add hydrogens to fill valences** adds hydrogens with sensible geometry
  for each atom's hybridisation.
* **Set bond length…** and **Move selected atoms…** for exact geometry changes.
* **Make supercell…**, **Set unit cell…**, **Remove unit cell**,
  **Wrap atoms into cell** and **Center structure** for periodic structures.
* **Put molecule in a box…** turns a molecule into a periodic cell for plane-wave codes.

Every step can be undone with **Ctrl+Z** and redone with **Ctrl+Y**. Save
your work with **File → Save structure as…** (six formats), or save a
picture of the 3D view with **File → Save picture (PNG)**.

## 6. Find metal sites

Open the **Sites** tab and click **Find sites**. Studio looks for three
kinds of places where a metal can sit:

* **Pockets (N4):** macrocycle cavities such as porphyrins and phthalocyanines,
* **Chelates (N2):** pairs of nitrogen donors such as bipyridine,
* **Open metal sites:** metals that already sit in the framework with a free position.

Sites that are equivalent by symmetry are merged, so each card in the list
is a different site. The donor atoms are listed under each card, and a
coloured marker shows the site in the 3D view.

![Sites found](screenshots/guide/06-sites-found.png)

## 7. Place a metal

Click a site card (or its marker) to select it. Then type the **Element**
(for example `Co`, `Fe`, `Ni` or `Cu`) and its **Oxidation state**, and click
**Place metal at selected site**.

![Metal placed](screenshots/guide/07-metal-placed.png)

Studio puts the metal in the site and removes the pocket N-H hydrogens.
A message at the bottom right tells you how many hydrogens it removed and
suggests the overall charge of the cell. Undo brings the hydrogens back if
you change your mind.

## 8. Add an adsorbate

Once a metal is placed, the **Add an adsorbate** box appears. It tells you
the metal's charge and how many unpaired electrons it can have. Choose an
adsorbate from the list (H, O, OH, OOH, H2O, CO, COOH, CHO and more) and
click **Add to metal**. The adsorbate is placed on the open side of the
metal, pointing away from the framework.

![OH adsorbed on cobalt](screenshots/guide/08-adsorbate.png)

## 9. Set up a calculation

Open the **Calculation** tab and click the program you use:

| Program | For |
|---|---|
| VASP, Quantum ESPRESSO, CP2K | periodic structures, plane waves |
| ORCA, Gaussian, GAMESS (also used for XMVB Cloud) | molecules and clusters |

![Calculation panel](screenshots/guide/09-calculation.png)

Fill in the settings: total charge, multiplicity, method and basis set,
geometry optimisation, the number of excited states for TD-DFT, CPU cores,
and k-points and the energy cutoff for plane-wave codes. Studio checks your
charge and multiplicity against the electron count. For example, an even number of electrons needs an odd multiplicity (1, 3, …).
The orange note warns you if you're about to send a periodic structure to
a molecular program.

Click **Preview input files** to read every file before you save it:

![Input preview](screenshots/guide/10-input-preview.png)

When the files look right, click **Save job folder…**. You get a zip with
every input file, ready to copy to your cluster.

## 10. Read the results

When the calculation has finished, open the **Results** tab and click
**Open output file…**. Studio reads ORCA, Gaussian and GAMESS output, VASP
OUTCAR, Quantum ESPRESSO and CP2K output, and shows:

* the final **energy** and whether the run **converged**,
* the forces and magnetisation,
* the **final geometry** in the 3D view,
* for TD-DFT runs, the **UV-Vis spectrum** and a table of excitations
  (energy, wavelength, oscillator strength and main transition).

## 11. Draw a free-energy diagram

The lower half of the **Results** tab draws free-energy diagrams with the
computational hydrogen electrode. Pick a reaction (HER, CO2RR, NO3RR or
CO2 cycloaddition), enter the total energy of each site model from your
calculations, and click **Draw diagram**. Studio shows the diagram, the
**limiting potential** and the **limiting step**. Open *Gas references and
conditions* to change the gas-phase energies, the potential U or the pH.

![Free-energy diagram](screenshots/guide/11-free-energy.png)

*The energies in this picture are example numbers to show the layout, not
results for this structure.*

## 12. Build a molecule from scratch

Click **Build from scratch** on the start screen (or **File → New empty
structure**) and pick the first atom from the periodic table:

![Periodic table](screenshots/guide/12-build-from-scratch.png)

Then use the **Add atom** tool (key **3**) to click new atoms onto existing
ones, **Change** (key **4**) to change an element, and **Delete** (key **5**)
to remove one. **Build → Add hydrogens to fill valences** completes the
molecule in one step.

## 13. Mouse and keyboard

| Action | How |
|---|---|
| Rotate / pan / zoom | left drag / right drag or Ctrl+drag / wheel |
| Fit to window | **F** |
| Select atoms | click, Shift+click to add more |
| Tools | **1** Select, **2** Measure, **3** Add atom, **4** Change element, **5** Delete |
| Select all | Ctrl+A |
| Delete selected | Delete or Backspace |
| Undo / redo | Ctrl+Z / Ctrl+Y |
| Open / save | Ctrl+O / Ctrl+S |
| Close a dialog, clear the selection | Esc |

## 14. If something goes wrong

* **The help is always one click away.** **Help → User guide (with
  pictures)** opens this page, and **Help → Getting started** gives a short
  summary inside the app.

  ![Help menu](screenshots/guide/13-help-menu.png)

* **The app does not start.** Look at its log file:
  Windows `%LOCALAPPDATA%\ReticoreStudio\reticore-studio.log`,
  macOS `~/Library/Logs/ReticoreStudio/`,
  Linux `~/.local/state/ReticoreStudio/`.
  You can also run `ReticoreStudio-debug` from the install folder, which
  shows the log in a console window.
* **The 3D view stays empty.** Your graphics driver may block 3D in web
  views. Update the driver, or start the app with `--browser` to use your
  web browser instead.
* **Still stuck, or found a bug?** Please
  [open an issue](https://github.com/zakir2022/reticore-studio/issues) and
  attach the log file. A screenshot helps too.

---

Reticore Studio is built on the [reticore](https://github.com/zakir2022/reticore)
library. If it helps your research, please cite it. The
[README](../README.md#citing) gives the reference.
