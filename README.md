# Reticore Studio

A point-and-click workbench for the reticore tool suite (FrameSite, FrameGap,
FrameFlaw, MXHetero, OpenFrameCat, SoretKit, VBSite). Everything is done with
the mouse: menus, toolbar buttons, dialogs and a 3D view. No Python, no
terminal and no input-file syntax needed.

![Sites panel](docs/screenshots/sites.png)

**New here? Read the [step-by-step user guide with pictures](docs/user-guide.md).**
It walks you from installing the app to a free-energy diagram, one screen at a time.

## What it does

| Panel | What you can do |
|---|---|
| **Structure** | Open CIF, XYZ, POSCAR/CONTCAR, PDB, Gaussian and Quantum ESPRESSO files. Rotate, zoom, pick atoms, measure distances, angles and dihedrals. Build molecules atom by atom from a periodic table, change elements, delete atoms, add hydrogens (hybridisation-aware), set bond lengths, make supercells, set or remove the unit cell, put a molecule in a box. Undo and redo for every step. Structure check (overlaps, metals, shortest contact). Save in six formats or as a PNG picture. |
| **Sites** | Find N4 macrocycle pockets, N2 chelating pairs and open metal sites, merged by symmetry. Click a site, place a metal (removes pocket N-H), then add an adsorbate (H, O, OH, OOH, H2O, CO, COOH, CHO, ...). Shows the suggested cell charge and possible spin states. |
| **Calculation** | Complete inputs for VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS (also used for XMVB Cloud), with charge, spin, method, basis, geometry optimisation, TD-DFT and k-points. Preview every file, then save the job folder as a zip. Checks charge and multiplicity against the electron count. |
| **Results** | Open an ORCA, Gaussian, GAMESS, VASP (OUTCAR), Quantum ESPRESSO or CP2K output: energy, convergence, forces, magnetisation, final geometry in 3D, and for TD-DFT runs the UV-Vis spectrum with a table of excitations. Draw free-energy diagrams (HER, CO2RR, NO3RR, CO2 cycloaddition) with the limiting potential. |
| **Tools** | Four research tools built in, each with its own panel, DOI and **Cite** button (see [Tools](#tools)). |

![Molecule builder with measurement](docs/screenshots/builder.png)

## Tools

The Tools tab runs four companion packages without code. They are installed
with Reticore Studio (inside the installers, and as dependencies of the Python
package), and each is also a separate package with its own DOI. Use the
**Cite** button on a panel, or **Tools › How to cite the tools**, for the
citation text and BibTeX.

| Tool | Panel | What you can do with the mouse | DOI |
|---|---|---|---|
| [FrameGap](https://github.com/zakir2022/framegap) | Conduction | Classify the conduction pathway (through bonds, π-stacking, metal chains) with a 0D–3D label and select the conjugated atoms; align band edges with water-splitting and CO2-reduction potentials; screen a set of CIF files into a ranked table (band gaps with uncertainty once a model is loaded or trained from a features CSV); write HSE06 job bundles. | [10.5281/zenodo.24993805](https://doi.org/10.5281/zenodo.24993805) |
| [FrameFlaw](https://github.com/zakir2022/frameflaw) | Defects | Build model imine, β-ketoenamine, boronate or triazine COFs; detect linkages, nodes, linkers and space group; list symmetry-unique hydrolysis, missing-linker, missing-node, edge and stacking-fault defects with their new metal pockets and view each in 3D; simulate PXRD and pore metrics; write a formation-energy DFT bundle. | [10.5281/zenodo.24993920](https://doi.org/10.5281/zenodo.24993920) |
| [MXHetero](https://github.com/zakir2022/mxhetero) | Interfaces | Build Ti3C2, Ti2C, V2C, Nb2C or Mo2C slabs with O, OH, F or HF/HCl-LiF mixed terminations; match them with COF-366-M, C2N, graphene or the loaded layer; browse matches by strain and size; build the heterostructure in 3D; save VASP, Quantum ESPRESSO, CP2K or QuantumATK input sets. | [10.5281/zenodo.24994158](https://doi.org/10.5281/zenodo.24994158) |
| [OpenFrameCat](https://github.com/zakir2022/openframecat) | Catalysis data | Plan every metal, intermediate and spin-state job for the loaded framework and save the bundle; add finished bundles to a local database; site table with ΔG values and limiting potentials for HER, CO2RR and NO3RR, a volcano plot and CSV export. A synthetic demo dataset shows the workflow. | [10.5281/zenodo.24994484](https://doi.org/10.5281/zenodo.24994484) |

Model training beyond a features CSV, ML-potential benchmarks and fine-tuning
stay on each tool's command line.

![FrameFlaw defects in the Tools tab](docs/screenshots/tools-frameflaw.png)

## Install (for users)

Download the installer for your computer from the
[Releases](../../releases) page and double-click it:

* **Windows:** `ReticoreStudio-<version>-Windows-Setup.exe`. Adds a Start menu entry and a desktop shortcut. Until the installer is signed, Windows may say "Windows protected your PC": click *More info*, then *Run anyway*.
* **macOS:** `ReticoreStudio-<version>-macOS.dmg`. Drag the app to Applications. The first time, right-click it and choose Open, because the app is not yet signed.
* **Linux:** `ReticoreStudio-<version>-Linux.tar.gz`. Unpack and double-click `ReticoreStudio`.

Python, reticore, FrameGap, FrameFlaw, MXHetero, OpenFrameCat and every
library are bundled inside, so nothing else needs installing.
The [user guide](docs/user-guide.md) shows what to do next, with a picture of every step.

If the app does not start, look at its log file (Windows:
`%LOCALAPPDATA%\ReticoreStudio\reticore-studio.log`, macOS:
`~/Library/Logs/ReticoreStudio/`, Linux: `~/.local/state/ReticoreStudio/`), or
run `ReticoreStudio-debug` from the install folder, which shows the log in a
console window.

## Mouse and keyboard

| Action | How |
|---|---|
| Rotate / pan / zoom | left drag / right drag or Ctrl+drag / wheel |
| Select atoms | click, Shift+click to add |
| Tools | toolbar or keys 1-5: Select, Measure, Add atom, Change element, Delete |
| Undo / redo | Ctrl+Z / Ctrl+Y |
| Open / save | Ctrl+O / Ctrl+S |

## For developers

The app is a small local web server (FastAPI, calling reticore) and a page
that draws with [3Dmol.js](https://3dmol.org) (BSD-3-Clause, bundled under
`static/vendor`). The launcher starts the server on 127.0.0.1 with a random
per-session token and shows the page in a native window through
[pywebview](https://pywebview.flowrl.com), so it looks and behaves like a
desktop program.

```bash
pip install reticore
pip install -e ".[desktop,test]"
reticore-studio                 # desktop window
reticore-studio --browser       # same app in the web browser
pytest
```

Installers are built by the `Installers` workflow (Actions tab, or push a tag
`v*`): PyInstaller freezes the app, then Inno Setup (Windows), `hdiutil`
(macOS) and `tar` (Linux) package it. Before packaging, each platform's
frozen app is started and drives itself through a short self-test (open the
window, load an example, check the page responds); the build fails if it does
not.

Layout:

```
src/reticore_studio/
  app.py        HTTP API (structures, edits, sites, inputs, results)
  model.py      Atoms <-> JSON, bonds, builder operations, hydrogens
  launcher.py   desktop window / browser launcher
  static/       index.html, studio.css, studio.js, vendor/3Dmol-min.js
packaging/      PyInstaller spec, Windows installer script, icons
tests/          API tests
```

## Roadmap

* Orbitals and densities: cube files as isosurfaces, MO energy diagram.
* XMVB/VBSite: valence-bond structure picker and XMVB input writer.
* Cluster carving (reticore.cluster) from a selected site.
* Vibrational frequencies and IR spectra, animated normal modes.
* Job submission to a cluster over SSH.

## Citing

If Reticore Studio helps your research, please cite it together with [reticore](https://github.com/zakir2022/reticore):

Zakir Ullah. *Reticore Studio* (v0.1.1). Zenodo. https://doi.org/10.5281/zenodo.24967543

If you used one of the tools in the Tools tab, please also cite that tool by
its own DOI (listed in [Tools](#tools) and under the Cite button in the app).

## License

MIT. 3Dmol.js is BSD-3-Clause (see `static/vendor/3Dmol-LICENSE.txt`).
