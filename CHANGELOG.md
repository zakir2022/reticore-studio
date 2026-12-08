# Changelog

## 0.1.0 (2026-12-08)

First public release.

* Desktop app with its own window (native web view) and installers for Windows, macOS and Linux.
* Structure viewer and builder: open and save six formats, periodic-table element picker, add atoms, change elements, delete, hybridisation-aware hydrogens, bond lengths, supercells, unit cell, box, undo and redo, measurement of distances, angles and dihedrals, image atoms for bonds across the cell edge.
* Sites panel: N4, N2 and open-metal-site detection with symmetry merging, metal placement and adsorbates.
* Calculation panel: VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS inputs with preview and zip export; charge and multiplicity check.
* Results panel: ORCA, Gaussian, GAMESS, VASP, Quantum ESPRESSO and CP2K outputs; UV-Vis spectrum; free-energy diagrams and limiting potential.
* Works without WebGL (panels stay usable), falls back to the web browser if the window cannot start, writes a log file, and ships a troubleshooting console on Windows.
* Every installer build launches the frozen app on each platform and fails if it does not work.
