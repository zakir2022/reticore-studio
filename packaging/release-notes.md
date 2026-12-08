First public release of Reticore Studio, a point-and-click desktop workbench for the
reticore tool suite. Everything is done with the mouse; no Python or terminal needed.

**Download** the installer for your computer below:

* **Windows:** `ReticoreStudio-0.1.0-Windows-Setup.exe`. If Windows says "Windows protected your PC", click *More info*, then *Run anyway* (the installer is not yet code-signed).
* **macOS:** `ReticoreStudio-0.1.0-macOS.dmg`. Drag the app to Applications; the first time, right-click it and choose *Open*.
* **Linux:** `ReticoreStudio-0.1.0-Linux.tar.gz`. Unpack and run `ReticoreStudio`.

**What it does**

* **Structure:** open CIF, XYZ, POSCAR, PDB, Gaussian and Quantum ESPRESSO files, or build molecules atom by atom; measure distances, angles and dihedrals; add hydrogens; supercells, unit cells and boxes; undo and redo.
* **Sites:** find N4 pockets, N2 chelates and open metal sites, place a metal and add adsorbates.
* **Calculation:** write VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS inputs from simple forms.
* **Results:** read outputs for energies, convergence, final geometry and TD-DFT UV-Vis spectra; draw free-energy diagrams with the limiting potential.

Built on [reticore](https://github.com/zakir2022/reticore) 0.4.0 and 3Dmol.js.
