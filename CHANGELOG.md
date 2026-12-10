# Changelog

## 0.2.0 (2026-12-09)

* New **Tools** tab with FrameGap, FrameFlaw, MXHetero and OpenFrameCat built in. Each panel shows the tool's version and DOI and has a Cite button (citation text and BibTeX); Tools › How to cite the tools lists all four.
* FrameGap: conduction pathway and 0D–3D label with conjugated atoms selected in 3D, band-edge alignment chart, multi-file screening table, model loading and training from a features CSV, HSE06 job bundles.
* FrameFlaw: model COFs, framework analysis, symmetry-unique defects with new metal pockets viewed in 3D, simulated PXRD and pore metrics, formation-energy bundles.
* MXHetero: MXene slabs with single or mixed terminations, lattice-match table, heterostructure builder, VASP/QE/CP2K/QuantumATK input sets.
* OpenFrameCat: job planning and bundles for the loaded framework, a local results database, site table, volcano plot and CSV export, plus a synthetic demo dataset.
* The four tools are installed with Reticore Studio, inside every installer; the installer self-test runs each of them in the finished app.
* Step-by-step user guide with screenshots (docs/user-guide.md), opened from Help › User guide.
* Linux: when no window toolkit (Qt or GTK) can start, the app now opens in the web browser instead of crashing.
* VASP 5 OUTCARs: the Results panel now counts ionic steps (it showed 0 before).

## 0.1.0 (2026-12-08)

First public release.

* Desktop app with its own window (native web view) and installers for Windows, macOS and Linux.
* Structure viewer and builder: open and save six formats, periodic-table element picker, add atoms, change elements, delete, hybridisation-aware hydrogens, bond lengths, supercells, unit cell, box, undo and redo, measurement of distances, angles and dihedrals, image atoms for bonds across the cell edge.
* Sites panel: N4, N2 and open-metal-site detection with symmetry merging, metal placement and adsorbates.
* Calculation panel: VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS inputs with preview and zip export; charge and multiplicity check.
* Results panel: ORCA, Gaussian, GAMESS, VASP, Quantum ESPRESSO and CP2K outputs; UV-Vis spectrum; free-energy diagrams and limiting potential.
* Works without WebGL (panels stay usable), falls back to the web browser if the window cannot start, writes a log file, and ships a troubleshooting console on Windows.
* Every installer build launches the frozen app on each platform and fails if it does not work.
