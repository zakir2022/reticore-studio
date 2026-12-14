<p align="center"><img src="docs/logo/reticore-studio-icon.svg" alt="Reticore Studio logo" width="128"></p>

# Reticore Studio

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24967542.svg)](https://doi.org/10.5281/zenodo.24967542)
[![License: AGPL-3.0-or-later](https://img.shields.io/badge/license-AGPL--3.0--or--later-blue)](LICENSE)
[![Latest release](https://img.shields.io/github/v/release/zakir2022/reticore-studio)](https://github.com/zakir2022/reticore-studio/releases/latest)
[![Downloads](https://img.shields.io/github/downloads/zakir2022/reticore-studio/total)](https://github.com/zakir2022/reticore-studio/releases)
![Platforms](https://img.shields.io/badge/platform-Windows%20%7C%20macOS%20%7C%20Linux-blue)

Reticore Studio is a desktop program for the reticore tools (FrameSite,
FrameGap, FrameFlaw, MXHetero, OpenFrameCat, SoretKit, VBSite). I started it
for my own work on metal sites in COFs and MOFs, and so that colleagues who
do not write scripts can use the same tools. The basic workflow is to open a
CIF, find the N4 or N2 pockets, place a metal and an adsorbate, and write
the inputs for VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian or GAMESS. The
other tabs grew out of later projects.

![Co porphyrin with an OH adsorbate, Sites tab](docs/screenshots/guide/08-adsorbate.png)

The [user guide](docs/user-guide.md) goes through one full example with
screenshots. The Notebook tab keeps a record of every calculation in a
project folder ([notebook guide](docs/notebook.md)).

26 video tutorials on YouTube cover every tab, the input files of all nine
programs, reticore and the four tools. They are listed under Help > Video
tutorials, and the "?" button next to each section title opens the matching
video.

The clip below is the basic workflow from start to finish: open the porphine
example, find the N4 pocket, place Co, add OH and look at the ORCA input.

![Porphine to Co–OH and an ORCA input in about twenty seconds](docs/screenshots/demo.gif)

## Tabs

| Tab | What it does |
|---|---|
| Structure | Open CIF, XYZ, POSCAR/CONTCAR, PDB, Gaussian and Quantum ESPRESSO files. Rotate, zoom, pick atoms, measure distances, angles and dihedrals. Build molecules atom by atom from a periodic table, change elements, delete atoms, add hydrogens (hybridisation-aware), set bond lengths, make supercells, set or remove the unit cell, put a molecule in a box. Undo and redo for every step. Structure check (overlaps, metals, shortest contact). Save in six formats or as a PNG picture. |
| Build | Make periodic COFs and MOFs from a node, a linker and a net (sql, hcb, kgm, hxl, dia, pcu, fcu, srs) with AA, AB, ABC, serrated or inclined stacking, interpenetration, swappable metal clusters and your own blocks as SMILES or drawn; make polymers (finite chains, or periodic 1D, 2D and 3D) from a repeat unit. Bond-length and overlap checks and a 3D preview before loading (see [Build tab](#build-tab)). |
| Databases | Search PubChem, the Materials Project and the Crystallography Open Database, preview a hit in 3D and load it into the builder. Search literature opens SciFinder-n with the molecule's CAS number, name, SMILES or formula (see [Databases and literature](#databases-and-literature)). |
| Conformers | Conformer search (RDKit ETKDG or a torsion grid, MMFF94/MMFF94s/UFF) with an energy window, RMSD merging and Boltzmann populations per stereoisomer; torsion scans; R/S, E/Z and r/s labels, chiral or meso, and stereoisomer lists. Send the chosen conformers to ORCA or Gaussian and re-rank them by the QM energy. See [docs/conformers.md](docs/conformers.md). |
| Sites | Find N4 macrocycle pockets, N2 chelating pairs and open metal sites, merged by symmetry. Click a site, place a metal (removes pocket N-H), then add an adsorbate (H, O, OH, OOH, H2O, CO, COOH, CHO, ...). Shows the suggested cell charge and possible spin states. |
| Calculation | Complete inputs for VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian, GAMESS (also used for XMVB Cloud), Siesta (`.fdf`), Schrödinger Jaguar (`.in`) and QuantumATK (atkpython script), with charge, spin, method, basis, dispersion, solvation, geometry optimisation, TD-DFT and k-points. Keywords and defaults follow each program's manual. Preview every file, then save the job folder as a zip, optionally with a SLURM, PBS/Torque or SGE submit script whose cores and memory match the input (saved cluster profiles). Checks charge and multiplicity against the electron count. For VASP, Build POTCAR assembles the POTCAR from the potential folder of your own VASP licence. Studio uses the recommended variants by default and checks ENCUT against ENMAX; it never ships POTCAR data. The Conditions panel sets temperature, pressure, solvent, electrolyte, pH and electrode potential once and writes them with each program's own keywords (see [docs/conditions.md](docs/conditions.md)). |
| Results | Open one or several ORCA, Gaussian, GAMESS, Jaguar, Siesta, VASP (OUTCAR), Quantum ESPRESSO or CP2K outputs, Siesta `.bands`/`.DOS` files and QuantumATK summaries. Studio shows the energy, convergence, forces, magnetisation and the final geometry in 3D. It also charts relaxation and SCF progress, band structures, DOS, orbital levels and IR spectra, and lists frequencies, thermochemistry and Mulliken charges, with CSV export. TD-DFT runs show the UV-Vis spectrum with a table of excitations. Draw free-energy diagrams (HER, CO2RR, NO3RR, CO2 cycloaddition) with the limiting potential. |
| Publication figures | In the Results tab: DOS and PDOS (vasprun.xml, DOSCAR, QE dos.x/projwfc.x), band structures (vasprun.xml, EIGENVAL, QE bands.x) with the gap marked, IR and Raman spectra (ORCA, Gaussian) and TD-DFT UV-Vis with Gaussian or Lorentzian broadening and the FWHM printed, free-energy diagrams at U = 0 and at the limiting potential, SCF and optimisation convergence, and volcano plots. Journal presets for ACS, RSC, Elsevier, Wiley and Nature (column widths, Arial/Helvetica, font sizes and line weights), colour-blind-safe palettes, editable labels and units. Export SVG and PDF with editable text, PNG and LZW TIFF at 600 dpi, and a CSV of the plotted numbers. |
| Error doctor | Results › Error doctor. Drop in the output of a failed VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian, GAMESS, Siesta, Jaguar or QuantumATK run (SCF not converging, ZBRENT, EDDDAV, Gaussian l502/l103/l9999, too many optimisation steps, imaginary frequencies, ...). It shows the lines that matter, the likely cause, what to change with a link to the manual or developers' forum behind each advice, and writes a corrected input (for imaginary modes, with the geometry displaced along the mode). |
| Methods paragraph | In the Results tab: writes the Computational details section from the job or from VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS files, with each reference checked, and exports the reference list as BibTeX or RIS. See [docs/methods-paragraph.md](docs/methods-paragraph.md). |
| TS | Transition states: VASP NEB/CI-NEB set-up with image checks and a VTST INCAR, NEB results with the barrier plot, and Gaussian (Opt=TS, QST2/QST3) or ORCA (OptTS, NEB-TS) searches followed by frequencies and IRC, with a check of the imaginary modes and the IRC profile. See [docs/transition-states.md](docs/transition-states.md). |
| Vibrations | Animate normal modes in 3D with displacement arrows from Gaussian, ORCA, VASP (IBRION 5–8), Quantum ESPRESSO (ph.x `.dyn`) and Molden files. Mode table and IR spectrum select each other; imaginary modes are flagged and can be followed with Push along mode. Phonons with phonopy: write the displaced supercells for VASP or Quantum ESPRESSO, read the finished runs back (matched by positions, BORN for LO–TO), and plot the band structure and DOS with imaginary branches marked (see [Vibrations and phonons](#vibrations-and-phonons)). |
| MD | Open a VASP, CP2K or Quantum ESPRESSO molecular-dynamics run: temperature, energy and pressure traces with the equilibration point marked, g(r) and coordination numbers for every element pair, MSD and diffusion coefficients, and the trajectory played in 3D with a slider. Write NVT or NVE inputs with a thermostat for all three programs (see [MD analysis](#md-analysis)). |
| Excited | Guided ISC/RISC study, Gaussian then ORCA: writes the S0, S1 (TD-DFT) and T1 optimisation + frequency inputs for Gaussian, converts the Gaussian Hessians (`.fchk`) to ORCA `.hess` files, writes the ORCA SOC-TD-DFT and ESD(ISC) inputs for k_ISC and k_RISC (plus ESD(FLUOR) and ESD(PHOSP)), reads every output, and draws the energy diagram with ΔE_ST and the rates, saved as PNG or SVG. See [docs/isc-risc.md](docs/isc-risc.md). |
| Surface | Work functions from a slab's electrostatic potential: open a VASP LOCPOT (`LVHAR = .TRUE.`), a cube file from Quantum ESPRESSO `pp.x` (`plot_num = 11`) or an `average.x` avg.dat. Plots the planar and macroscopic averages along the surface normal, finds the vacuum level(s) and gives Φ = V_vac − E_F, with E_F read from OUTCAR or the pw.x output. With a dipole correction each face gets its own Φ, plus the dipole step and slab dipole. Band-alignment diagrams for several semiconductors and metals (e.g. MXene heterostructures): band offsets, type I/II/III junctions, Schottky–Mott barriers and water redox levels at any pH. Writes the input lines for a work-function run (VASP `LVHAR`, `LDIPOL`, `IDIPOL`, `DIPOL`; QE `tefield`, `dipfield`, `edir`, `emaxpos`, `eopreg`, `eamp`, and the `pp.x` and `average.x` inputs), with the dipole centre taken from the loaded slab. Every plot saves as PNG, SVG or CSV. |
| Surface energy | Cut slabs from a bulk crystal by Miller index (any hkl) with a chosen termination, number of layers, vacuum, same face on top and fixed bottom planes; Tasker polarity and face-equivalence checks. Plan layer and vacuum convergence sets and write them as job folders for Quantum ESPRESSO, CP2K, SIESTA, VASP or QuantumATK, read the energies back, and get γ = (E_slab − n·E_bulk)/2A with the linear fit, the relaxed-face correction, γ(Δμ) for non-stoichiometric slabs and a Wulff shape. An EMT demo runs the method in seconds for fcc metals. See [docs/surface-energy.md](docs/surface-energy.md). |
| Orbitals | HOMO/LUMO and other orbitals from cube, .fchk, .molden or VASP PARCHG files side by side, ESP maps on the density surface, Bader charges from ACF.dat and AB − A − B density differences, exported as 600 dpi PNG or SVG. See [docs/orbitals.md](docs/orbitals.md). |
| QTAIM | QTAIM and NCI from .wfx, .wfn, .fchk and Molden files: critical points with a Poincaré–Hopf check, bond paths, ρ, ∇²ρ, energy densities and ellipticity at each bond critical point, hydrogen-bond energies, and RDG plots and isosurfaces. See [docs/qtaim.md](docs/qtaim.md). |
| Notebook | Every calculation built, read or submitted is saved in a project folder with its inputs, results, tags and notes; search, compare side by side and export a reproducibility bundle. See [docs/notebook.md](docs/notebook.md). |
| Tools | Four research tools built in, each with its own panel, DOI and Cite button (see [Tools](#tools)). |
| Server | SSH connection to a cluster from inside the program (see [Server](#server)). Two-pane file browser to upload and download files and folders, terminals, job submission from the Calculation panel, and a view of your queued jobs. |

![Molecule builder with measurement](docs/screenshots/builder.png)

![Error doctor explaining an ORCA SCF failure and writing a corrected input](docs/screenshots/error-doctor.png)

![Work function of an Al(100) slab with Na on one face, with the dipole correction](docs/screenshots/surface-work-function.png)

## Tools

The Tools tab gives a panel to each of four companion packages. They are installed
with Reticore Studio (inside the installers, and as dependencies of the Python
package), and each is also a separate package with its own DOI. Use the
Cite button on a panel, or Tools › How to cite the tools, for the
citation text and BibTeX.

| Tool | Panel | What it does | DOI |
|---|---|---|---|
| [FrameGap](https://github.com/zakir2022/framegap) | Conduction | Classify the conduction pathway (through bonds, π-stacking, metal chains) with a 0D–3D label and select the conjugated atoms; align band edges with water-splitting and CO2-reduction potentials; screen a set of CIF files into a ranked table (band gaps with uncertainty once a model is loaded or trained from a features CSV); write HSE06 job bundles. | [10.5281/zenodo.24993805](https://doi.org/10.5281/zenodo.24993805) |
| [FrameFlaw](https://github.com/zakir2022/frameflaw) | Defects | Build model imine, β-ketoenamine, boronate or triazine COFs; detect linkages, nodes, linkers and space group; list symmetry-unique hydrolysis, missing-linker, missing-node, edge and stacking-fault defects with their new metal pockets and view each in 3D; simulate PXRD and pore metrics; write a formation-energy DFT bundle. | [10.5281/zenodo.24993920](https://doi.org/10.5281/zenodo.24993920) |
| [MXHetero](https://github.com/zakir2022/mxhetero) | Interfaces | Build Ti3C2, Ti2C, V2C, Nb2C or Mo2C slabs with O, OH, F or HF/HCl-LiF mixed terminations; match them with COF-366-M, C2N, graphene or the loaded layer; browse matches by strain and size; build the heterostructure in 3D; save VASP, Quantum ESPRESSO, CP2K or QuantumATK input sets. | [10.5281/zenodo.24994158](https://doi.org/10.5281/zenodo.24994158) |
| [OpenFrameCat](https://github.com/zakir2022/openframecat) | Catalysis data | Plan every metal, intermediate and spin-state job for the loaded framework and save the bundle; add finished bundles to a local database; site table with ΔG values and limiting potentials for HER, CO2RR and NO3RR, a volcano plot and CSV export. A synthetic demo dataset shows the workflow. | [10.5281/zenodo.24994484](https://doi.org/10.5281/zenodo.24994484) |

Model training beyond a features CSV, ML-potential benchmarks and fine-tuning
stay on each tool's command line.

![FrameFlaw defects in the Tools tab](docs/screenshots/tools-frameflaw.png)

## Build tab

Make periodic COFs and MOFs from a node, a linker and a net (sql, hcb, kgm, hxl, dia, pcu, fcu, srs), with AA, AB, ABC, serrated or inclined layer stacking, interpenetration, swappable metal clusters and your own blocks as SMILES or drawn; make polymers (chains, or periodic 1D, 2D and 3D) from a repeat unit. Bond-length and overlap checks, a 3D preview, then load into the view for DFT inputs. See [docs/build-tab.md](docs/build-tab.md).

## Databases and literature

The Databases tab finds a starting structure online and loads it into the
builder:

| Database | Search by | Notes |
|---|---|---|
| [PubChem](https://pubchem.ncbi.nlm.nih.gov/) | name, CAS number, CID, SMILES (`smiles: CCO`), formula | Loads the 3D conformer (or the 2D drawing when there is none). |
| [Materials Project](https://next-gen.materialsproject.org/) | formula (`TiO2`), elements (`Fe-O`), `mp-149` | Needs your own free API key. Studio keeps it in the system keychain (never a plain file) and reads `MP_API_KEY` too. |
| [COD](https://www.crystallography.net/cod/) | formula (`C6 H6`), words, 7-digit COD ID | Measured crystal structures, including many MOFs and COFs. |

Search literature (SciFinder), on the Structure and Databases tabs, opens
SciFinder-n in your browser and copies the molecule's CAS number, name, SMILES
or formula, ready to paste. SciFinder-n has no open interface for other
programs, so Studio reads nothing from it: the search runs under your own
institutional login. Libraries that use a proxy link can set it under
*SciFinder address and access*.

Please cite the database and the original paper of every structure you use.

## Vibrations and phonons

Normal modes: Vibrations › Open frequency output reads a Gaussian or ORCA
frequency job, a VASP OUTCAR from IBRION = 5–8, a ph.x dynamical-matrix file or
a Molden file. Click a row of the mode table, or a band in the IR spectrum, to
animate that mode; amplitude, speed and arrows can be changed. For VASP and
Quantum ESPRESSO the IR intensities are worked out from the Born effective
charges when the run computed them (LEPSILON / epsil). Save the spectrum as CSV
or SVG, the mode table as CSV, or the animation as a multi-frame XYZ.

![IR spectrum and an animated mode](docs/screenshots/vibrations-ir.png)

Phonons: with a crystal loaded, choose the program, supercell and
displacement and save the displaced supercells (with `phonopy_disp.yaml`, a
README and a run script). After the runs, Read finished runs takes
`phonopy_disp.yaml` with all the `vasprun.xml`, OUTCAR or pw.x outputs (and
`BORN` for polar crystals), matches each output to its displacement by its
positions, and draws the band structure along the standard path with the DOS.
Imaginary branches are drawn in red below zero. Plot band.yaml plots a
phonopy run made outside the Studio.

![Phonon band structure and DOS of NaCl](docs/screenshots/vibrations-phonons.png)

## MD analysis

Open the MD tab and pick all files of one run at once:

| Program | Files |
|---|---|
| VASP | `XDATCAR` + `OSZICAR` (+ `INCAR` or `OUTCAR` for the time step), or `vasprun.xml` |
| CP2K | `PROJECT-pos-1.xyz` + `PROJECT-1.ener` (+ `PROJECT-1.cell`, `PROJECT-1.stress` or the `.inp`) |
| Quantum ESPRESSO | the pw.x output of an `md` or `vc-md` run |

The tab finds where the run is equilibrated (the start that gives the most
uncorrelated samples, J. D. Chodera, *J. Chem. Theory Comput.* **12**, 1799
(2016)), marks it on every trace and leaves the part before it out of all
averages, the RDF and the MSD. Click a trace to move the start. Diffusion
coefficients come from a straight-line fit of the MSD (6 *D t*; 4 *D t*
in-plane and 2 *D t* along z for slabs), averaged over all time origins.
Save numbers (CSV) writes the traces, g(r), n(r), MSD and D values.

Write MD input sets up NVT or NVE runs on the structure in the builder:
VASP (CSVR, Nosé-Hoover, Nosé-Hoover chain, Langevin or Andersen), CP2K (CSVR
or Nosé-Hoover chain) and Quantum ESPRESSO (SVR, Nosé-Hoover, Berendsen or
Andersen), with the thermostat time constant converted to each program's
keyword.

![MD tab with traces and the trajectory player](docs/screenshots/md.png)

## Server

The Server button at the top right switches to the cluster view. It uses paramiko, so it works the same on Windows, macOS and Linux.

* Connect with a key file (OpenSSH or PEM format; convert PuTTY `.ppk` keys with PuTTYgen > Export OpenSSH key), a password, or the SSH agent (Pageant on Windows). Logins that ask for a second factor (Duo, one-time codes) are supported, and a gateway (jump host) can be set. *Import from ~/.ssh/config* turns the hosts you already use with `ssh` into server entries.
* Files: this computer on the left, the cluster on the right. Upload or download with the buttons or by dragging between the panes; whole folders are copied, with a progress bar and Cancel. Drop files from your desktop onto the cluster pane. Double-click a text file to view or edit it on the server; *Open in Results* reads an output file straight into the Results panel.
* Terminal: as many terminals as you like, sharing the same login (so a second factor is asked only once). *Terminal here* opens one in the folder you are looking at.
* Jobs: in the Calculation panel, tick *Add submit script*, fill in the cluster settings, and press *Submit to server*. Studio writes the inputs and the script into a new folder under the server's jobs folder (`~/reticore-jobs` by default) and runs `sbatch` or `qsub` there. The Jobs tab lists your jobs in the queue (`squeue` / `qstat`), lets you cancel them, and keeps the folders of jobs submitted from Studio.

Security: Studio checks each server's host key the way `ssh` does. Keys in `~/.ssh/known_hosts` are trusted; for a new server the fingerprint is shown for you to compare before it is saved, and a changed key is refused. Passwords, passphrases and one-time codes are never written to a file. If you tick *Remember*, the password or passphrase is stored in the operating system's keychain (Windows Credential Manager, macOS Keychain, GNOME Keyring or KWallet); plain-text keyrings are refused. Server entries hold only the host, user name, port, key file path and folders.

## Installation

Download the installer for your computer from the
[Releases](../../releases) page and double-click it:

* Windows: `ReticoreStudio-<version>-Windows-Setup.exe`. Adds a Start menu entry and a desktop shortcut. Until the installer is signed, Windows may say "Windows protected your PC": click *More info*, then *Run anyway*.
* macOS: `ReticoreStudio-<version>-macOS.dmg`. Drag the app to Applications. The first time, right-click it and choose Open, because the app is not yet signed.
* Linux: `ReticoreStudio-<version>-Linux.tar.gz`. Unpack and double-click `ReticoreStudio`.

Python, reticore, FrameGap, FrameFlaw, MXHetero and OpenFrameCat are
bundled, so nothing else has to be installed.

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

## Running from source

The app is a small local web server (FastAPI, calling reticore) and a page
that draws with [3Dmol.js](https://3dmol.org) (BSD-3-Clause, bundled under
`static/vendor`). The launcher starts the server on 127.0.0.1 with a random
per-session token and shows the page in a native window through
[pywebview](https://pywebview.flowrl.com).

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
  codes/        Siesta, Jaguar and QuantumATK writers and readers, Build POTCAR
  static/       index.html, studio.css, studio.js, codes.js, tools.js,
                help-videos.json, vendor/3Dmol-min.js
  figures/      publication figures: journal styles, readers, plots, export
  static/       index.html, studio.css, studio.js, figures.js, vendor/3Dmol-min.js
packaging/      PyInstaller spec, Windows installer script, icons
tests/          API tests; tests/data holds sample outputs (see its README)
```

Video help: each "?" button opens the YouTube link for its section from
`src/reticore_studio/static/help-videos.json`. Keys are `structure`, `sites`,
`calculation` (and `calculation.<program>`), `potcar`, `results`,
`results.fed`, `tools` (and `tools.<tool>`). A button stays hidden while its
link is empty. A program or tool key falls back to its section's link.

## Roadmap

* XMVB/VBSite: valence-bond structure picker and XMVB input writer.
* Cluster carving (reticore.cluster) from a selected site.

## Citing

If you use Reticore Studio in published work, please cite it (see `CITATION.cff`,
or GitHub's "Cite this repository" button) together with
[reticore](https://github.com/zakir2022/reticore):

> Ullah, Z. Reticore Studio: a point-and-click workbench for the reticore tool
> suite. Zenodo. https://doi.org/10.5281/zenodo.24967542

This DOI covers all versions and always resolves to the latest one. Each release
also has its own DOI, listed on the Zenodo page; version 0.3.1 is
[10.5281/zenodo.25076978](https://doi.org/10.5281/zenodo.25076978). If you used one of the
tools in the Tools tab, please also cite that tool by its own DOI (listed in
[Tools](#tools) and under the Cite button in the app).

## License

Copyright (C) 2026 Zakir Ullah. Reticore Studio is written and owned by Zakir Ullah.

- Free under the [GNU AGPL-3.0-or-later](LICENSE) with
  [attribution terms](NOTICE): anyone who shares or serves a modified version
  must publish its source under the same licence, keep the author's name and
  notices, and must not present it as their own work.
- Commercial licence for use without those conditions, for example in
  closed-source or company software: contact [azazay1@gmail.com](mailto:azazay1@gmail.com).

Reticore Studio 0.1.0, 0.1.1 and 0.2.0 were published under MIT and stay MIT. Details are in [LICENSING.md](LICENSING.md). Contributions are accepted under the
[Contributor Licence Agreement](CLA.md).

3Dmol.js, bundled in the app, is BSD-3-Clause (see `static/vendor/3Dmol-LICENSE.txt`).
