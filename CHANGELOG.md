# Changelog

## 0.3.1 (2026-12-11)

### Help

* Help > Video tutorials lists all 26 YouTube tutorials in three groups: the complete guide (12 episodes and building a COF or MOF from scratch), the input-file guides for VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian, GAMESS, SIESTA, Jaguar and QuantumATK plus Build POTCAR, and the FrameGap, FrameFlaw, MXHetero, OpenFrameCat and reticore tool videos.
* The "?" button next to a section title opens the matching video. On the Calculation tab it opens the guide for the selected program; on the Tools tab it opens the selected tool's video.

### Fixes

* macOS: the installer self-test no longer hangs on the first run. The result is written before the stack-dump timer is stopped, and the timer is stopped on a background thread, so a dump caught during the first-run matplotlib font cache can no longer block it.
* Light interface: the distance box in measure mode is a white box with a grey border, so the distance is readable again instead of black text on a dark bar.

## 0.3.0 (2026-12-10)

### Licence

- From 0.3.0 the software is licensed under the GNU AGPL-3.0-or-later with
  attribution terms (see `NOTICE`), or under a commercial licence from the author
  (see `LICENSING.md`). Releases 0.1.0 to 0.2.0 were published under MIT and stay MIT.
- Contributions are accepted under the Contributor Licence Agreement (`CLA.md`);
  a CLA check runs on pull requests.
- Every source file carries a copyright and SPDX licence header.

### Interface

* New light interface in the style of desktop chemistry programs: white 3D view (View > Black background switches it), orthographic camera, icon toolbar, text tabs in rows, plain group boxes and buttons. The dark theme and the theme switch are removed. Messages go to the status bar; errors open a message box. The empty window shows a line of links instead of the welcome cards.
* The bundled examples are centred in their cell, so the molecule is no longer cut across the cell edges.
* Plain ball-and-stick logo in place of the gradient one (app icon, favicon, splash and README).
* Screenshots in the docs and the demo clip retaken in the new interface.

### New tabs

* Build tab: COFs and MOFs from a node, a linker and a net (sql, hcb, kgm, hxl, dia, pcu, fcu, srs), with a library of metal clusters (Zn4O, paddlewheel, Zr6, metal swappable), 26 organic blocks and custom blocks from SMILES or drawn in the 3D view; AA, AB, ABC, serrated, inclined and monolayer stacking with an automatic interlayer distance; 2-fold interpenetration; primitive or conventional cells. Polymers as periodic 1D/2D/3D or finite H-capped chains from a SMILES or a drawn repeat unit. Imine, hydrazone, azine, β-ketoenamine and triazine linkages, with COF-42, ACOF-1, TpPa-1 and CTF-1 presets. Every build is checked for new-bond lengths, overlaps, density and cavity size before it is loaded. The built cell saves as CIF, POSCAR or XYZ.
* Conformers tab: conformer search with RDKit ETKDG v3 or a systematic torsion grid, MMFF94, MMFF94s or UFF minimisation, an energy window and symmetry-aware RMSD merging; conformers kept per stereoisomer with Boltzmann populations, shown in 3D with a sortable table and XYZ, SDF and CSV export. Relaxed or rigid torsion scans with the barrier. Chirality: R/S, E/Z and r/s labels by the CIP rules, unset centres flagged, chiral or meso, stereoisomer lists and inversion of a single centre. The ticked conformers go to ORCA or Gaussian as job folders, and the outputs re-rank them by QM energy or Gibbs energy. Boltzmann-averaged ECD and VCD spectra and optical rotation from the ORCA or Gaussian outputs of the conformers.
* Databases tab: search PubChem (molecules by name, CAS number, CID, SMILES or formula), the Materials Project (crystals by formula, element system or mp-id) and the Crystallography Open Database (by formula, words or COD ID), preview the result in 3D with its key data, and load it into the builder in one click.
  * Materials Project searches use your own free API key, kept in the system keychain (never in a plain file) and never sent to the window; `MP_API_KEY` is also read.
  * Search literature (SciFinder): opens SciFinder-n in your browser with your own institutional login and copies the molecule's CAS number, name, SMILES or formula to paste into the search box. The SciFinder address can be changed for library proxy links.
* Excited tab: a guided intersystem crossing (ISC) and reverse ISC (RISC) study, Gaussian then ORCA, in five steps.
  1. Gaussian inputs for S0, S1 (TD-DFT) and T1 (unrestricted DFT or TD-DFT triplets) optimisations with frequencies, chained through checkpoints, plus a run script that calls formchk.
  2. Reads the three `.fchk` files (and `.log` files for checks): adiabatic S1, T1 and ΔE_ST, imaginary-frequency and same-molecule checks, ZPE-corrected values; converts each Gaussian Hessian to an ORCA `.hess` file and writes the ORCA SOC-TD-DFT inputs at the T1 and S1 geometries.
  3. Reads the ORCA SOCME tables and writes the ESD(ISC) inputs for k_ISC and k_RISC (sublevels summed for ISC, averaged for RISC, as in the ORCA manual), with an optional Herzberg–Teller route (TROOTSSL 1, 0, −1) and optional ESD(FLUOR) and ESD(PHOSP) jobs.
  4. Reads the ESD outputs and combines sublevel jobs.
  5. Draws the energy diagram (S0, S1, T1, ΔE_ST, k_ISC, k_RISC, k_F, k_P) with a detailed-balance check, and saves it as PNG or SVG.
* TS tab: VASP NEB/CI-NEB set-up (end points lined up across the cell, IDPP or linear images, image checks, 00..NN folders with a VTST INCAR, KPOINTS and run script) and NEB results from the run folder, a zip or neb.dat with a spline through the band forces, forward and reverse barriers and a PNG/SVG plot. Gaussian Opt=(TS,CalcFC)/QST2/QST3 and ORCA OptTS or NEB-TS searches with frequencies and IRC, and an output check of the imaginary modes, the IRC profile and the ORCA NEB path.
* Vibrations tab. Normal modes from Gaussian, ORCA, VASP (IBRION 5–8), Quantum ESPRESSO (`.dyn`) and Molden files are animated in 3D with displacement arrows; the mode table and the IR spectrum select each other, with adjustable line width and CSV/SVG export. Imaginary modes are flagged, and Push along mode displaces the structure to restart an optimisation.
  * IR intensities for VASP and Quantum ESPRESSO from Born effective charges.
  * Phonons with phonopy: displaced supercells for VASP and Quantum ESPRESSO, force collection matched by atom positions (with BORN for LO–TO splitting), band structure along the standard path, DOS, Γ-point modes to animate, and FORCE_SETS / phonopy_params.yaml to continue in phonopy. Plots an existing `band.yaml` too.
  * phonopy is now a dependency and ships inside the installers.
* MD tab for ab initio molecular dynamics. Open the files of one run together: VASP (XDATCAR, OSZICAR, OUTCAR, INCAR or vasprun.xml, also variable-cell runs), CP2K (-pos-1.xyz, -1.ener, -1.cell, -1.stress or the .inp) or Quantum ESPRESSO (pw.x md output), or any ASE trajectory.
  * Temperature, potential and conserved energy, pressure and volume traces. The equilibration start is found automatically (largest number of uncorrelated samples, Chodera 2016) and shown as a marker; click a trace to move it. Averages with σ and the error of the mean, and the conserved-energy drift in meV/atom/ps.
  * g(r) and the coordination number n(r) for every element pair, with first peak, first minimum and first-shell CN.
  * Mean-square displacement per element (all time origins, unwrapped across the cell, centre-of-mass drift removed) with D in cm²/s, its fit error, in-plane and z components, and a check that the fit window is diffusive.
  * Trajectory player in the 3D view with a slider, play/pause and speed; load any frame into the builder.
  * Write MD input: NVT or NVE inputs for VASP (CSVR, Nosé-Hoover, Nosé-Hoover chain, Langevin, Andersen), CP2K (CSVR, Nosé-Hoover chain) and Quantum ESPRESSO (SVR, Nosé-Hoover, Berendsen, Andersen), with the keywords from each program's manual. CSV export of all analysis results.
* Surface tab. Work functions from a VASP LOCPOT, a Quantum ESPRESSO pp.x cube file or an average.x avg.dat: planar and macroscopic averages, vacuum levels, Φ for each face, the dipole step and slab dipole when a dipole correction is on; E_F read from OUTCAR, vasprun.xml or the pw.x output.
  * Band-alignment diagrams: band edges and metal work functions against vacuum, band offsets, type I/II/III junctions, Schottky–Mott barriers and water redox levels at a chosen pH.
  * Input lines for a work-function run in VASP (LVHAR, LDIPOL, IDIPOL, DIPOL) and Quantum ESPRESSO (tefield, dipfield, edir, emaxpos, eopreg, eamp, pp.x plot_num = 11, average.x), with the dipole centre taken from the loaded slab.
* Surface energy tab: slabs cut by Miller index with terminations, layers, vacuum and fixed planes; Tasker polarity checks; layer and vacuum convergence sets written for Quantum ESPRESSO, CP2K, SIESTA, VASP and QuantumATK; energies read back into γ, the linear fit, γ(Δμ) and a Wulff shape ([docs](docs/surface-energy.md)).
* Orbitals tab: frontier orbitals from cube files, .fchk/.molden or VASP PARCHG side by side with two-colour lobes and an isovalue slider; ESP on the 0.001 a.u. density surface with a colour bar; Bader charges from ACF.dat with POTCAR/OUTCAR valences, coloured atoms, table and CSV; AB − A − B density differences with plane-averaged profiles. PNG (600 dpi) and SVG export, and the Gaussian, ORCA and VASP lines that write the files.
* QTAIM tab: reads .wfx, .wfn, .fchk and Molden files and evaluates the density, gradient and Hessian exactly from the basis functions. Finds nuclear, bond, ring and cage critical points with a Poincaré–Hopf check, traces bond paths, and reports ρ, ∇²ρ, G, V, H, |V|/G and ellipticity at each bond critical point with the interaction type and Espinosa and Emamian hydrogen-bond energies (table and CSV). NCI: RDG vs sign(λ2)ρ scatter plot and coloured RDG isosurfaces, cube files and a VMD script. Compares with Multiwfn when it is installed.
* Notebook tab: every calculation built, read or submitted in Studio is kept in a project folder (one SQLite file) with its inputs, results, tags and notes; search, compare in a sortable table with relative energies, and export a reproducibility bundle with a README, CSV, manifest and every input. Cluster jobs from the Server window are linked to their entries.

### Calculation

* Siesta, Jaguar and QuantumATK in the Calculation tab. Pick settings with the mouse and save a ready-to-run job:
  * Siesta: an `.fdf` file and a run script. Covers single point, relaxation or variable-cell relaxation; PBE, PBEsol, revPBE, RPBE, BLYP, LDA and vdW-DF functionals; optional D3; SZ to DZP basis; spin and fixed moment; k-points; band lines, PDOS and Mulliken charges.
  * Jaguar: an `.in` file. Covers single point, optimisation, frequencies, IR and transition-state search; functionals with the dispersion corrections Jaguar offers for each; Pople, LACVP and def2 bases; PBF, PCM and SMD solvation; and TDDFT.
  * QuantumATK: an atkpython script. Covers LCAO or plane-wave calculators with PBE, RPBE, BLYP or hybrids; optional D3; relaxation; band structure, DOS, Mulliken and vibrational modes. The script also writes a summary file that Studio reads.
  * Keywords and defaults follow each program's manual.
* Conditions panel: one set of temperature, pressure, solvent, electrolyte, pH and electrode potential, written with each program's own keywords (Gaussian SCRF and Freq, ORCA CPCM/SMD and %freq, GAMESS $PCM, VASP PSTRESS, VASPsol and VASPsol++, Quantum ESPRESSO press, Environ and ESM/GC-SCF, CP2K pressure, SCCS and thermochemistry). A program without a keyword for a condition gets a note, and a combination that cannot be written correctly is refused. The free-energy diagram takes the temperature and an SHE or RHE reference from the same panel. See docs/conditions.md.
* Build POTCAR for VASP. Point Studio at the potential folder of your own VASP licence and pick a variant per element; the VASP-recommended potentials are the default. Studio writes the POTCAR in POSCAR order, then checks the elements, the functional and ENCUT against ENMAX (1.3 × ENMAX for cell relaxations). No POTCAR data is included in Studio.
* Cluster job scripts: saving a job folder can add a SLURM, PBS Pro, PBS/Torque or SGE submit script with nodes, cores, memory, wall time, partition or queue, account, module lines, setup lines and the program's executable. Cluster settings are saved as named profiles, so each cluster is filled in once.
  * Each program is started the way it expects: `srun`/`mpirun` for VASP, Quantum ESPRESSO, CP2K and Siesta; ORCA by its full path on one node; `g16` as one task with N cores; `rungms` for GAMESS; `$SCHRODINGER/jaguar run -PARALLEL N -WAIT`; `mpiexec.hydra ... atkpython` for QuantumATK.
  * The input follows the request: ORCA's `%pal nprocs` and `%maxcore` (75 % of the memory per core), Gaussian's `%nprocshared` and `%mem` (85 % of the request) and GAMESS's `MWORDS` are set from the cores and memory the script asks for.

### Server

* New Server window: a built-in SSH connection to clusters on Windows, macOS and Linux, so PuTTY, MobaXterm or WinSCP are no longer needed. Key, password and SSH-agent logins, second factors (Duo, one-time codes), gateways (jump hosts) and import from `~/.ssh/config`.
* Server files: two-pane browser (this computer and the cluster) with folder upload and download, drag and drop, progress and cancel; view and edit text files on the server; open an output file on the server straight into the Results panel.
* Server terminals: any number of terminals over the same login, opened in the folder you are looking at.
* Submit to server: the Calculation panel uploads the job folder with its submit script into a new folder and runs `sbatch`/`qsub`; the Jobs tab shows your queue (`squeue`/`qstat`), cancels jobs and keeps the folders of jobs submitted from Studio.
* Security: host keys are checked as `ssh` does (new fingerprints are shown before they are trusted, changed keys are refused); passwords and passphrases are never written to a file and are remembered only in the system keychain (plain-text keyrings are refused).

### Results

* Results reads the following files:
  * Siesta: output, `.bands` and `.DOS` files.
  * Jaguar: output files.
  * QuantumATK: the summary file or the log.
  * New charts: energy and force per step, SCF convergence, band structures with gap, DOS, orbital levels with HOMO-LUMO gap, and IR spectra.
  * New tables: frequencies, thermochemistry and Mulliken charges, with CSV export.
  * Several output files can be opened at once.
* Publication figures in the Results tab, drawn with matplotlib so the preview is the exported file:
  * DOS and PDOS from vasprun.xml, DOSCAR (+ POSCAR for element names) or Quantum ESPRESSO dos.x and projwfc.x files; grouped by element and s/p/d/f, spin-down mirrored, energies referenced to the Fermi level (from the files, or typed in).
  * Band structures from vasprun.xml (+ KPOINTS for the labels), EIGENVAL (+ POSCAR) or QE bands.x; true k distances, Γ and path breaks, gap and direct/indirect marked.
  * IR and Raman spectra from ORCA and Gaussian frequency runs: Gaussian or Lorentzian broadening with the FWHM printed, frequency scale factor, ε in L mol⁻¹ cm⁻¹ from km/mol, Raman intensities from activities (laser wavelength and temperature), imaginary modes reported and left out.
  * UV-Vis from TD-DFT with ε from the oscillator strengths, in nm, eV or cm⁻¹, with an oscillator-strength axis.
  * Free-energy diagrams at U = 0 and at the limiting potential; SCF and optimisation convergence (VASP, ORCA, Gaussian, QE, CP2K); volcano plots from the OpenFrameCat table or any CSV, with the HER line or two fitted legs.
  * ACS, RSC, Elsevier, Wiley and Nature presets (column widths, fonts, font sizes, line weights) with warnings below a journal's minimums; Okabe-Ito, Paul Tol and greyscale palettes; editable axis titles, legend text, state and k-point labels and panel letters.
  * Export SVG and PDF (text stays editable), PNG and LZW-compressed RGB TIFF at 300, 600 or 1200 dpi, and the plotted numbers as CSV.
* The installer self-test now exports a figure as TIFF, PDF and SVG in the finished app.
* Error doctor (Results › Error doctor). Reads the output of a failed VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian, GAMESS, Siesta, Jaguar or QuantumATK run, shows the evidence lines, explains the likely cause and what to change, cites the manual, wiki or developers' forum for every rule, and writes a corrected input with a line-by-line diff. ORCA, Gaussian, GAMESS and Siesta inputs are rebuilt from the output when no input is given. Restarts use the last geometry; imaginary modes get a geometry displaced along the mode (ORCA, Gaussian, and a new POSCAR from a VASP OUTCAR). Fifteen example failures are built in.
* Methods paragraph: writes the Computational details section from the Calculation tab's job or from VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS inputs and outputs (program and version, functional, basis or PAW/pseudopotentials and cutoffs, dispersion, DFT+U, k-points, smearing, solvation, charge and spin, convergence, job type), each with its reference. Citations as numbers, author-year or LaTeX keys; the reference list exports as BibTeX or RIS. Anything the files do not say is listed for you instead of guessed.

### Interface and packaging

* Light and dark themes (dark by default, the switch is remembered), Inter font, a welcome screen with quick starts and tab icons.
* New logo: a hexagonal framework with a metal centre, used for the app icon, favicon, title bar, welcome screen and README.
* Opening card and About credit with the author, website, ORCID, Google Scholar, GitHub and the DOI.
* "?" video help: a button next to each section title opens that section's YouTube tutorial. The links are kept in `static/help-videos.json`, and a button stays hidden until its section has a link.
* Images in the repository carry no embedded metadata; `tools/strip_media_metadata.py` strips it and a test keeps it out.
* RDKit (Build and Conformers tabs), phonopy (Vibrations), matplotlib (publication figures) and paramiko, keyring and websockets (Server) ship inside the installers.

## 0.2.0 (2026-12-09)

* New Tools tab with FrameGap, FrameFlaw, MXHetero and OpenFrameCat built in. Each panel shows the tool's version and DOI and has a Cite button (citation text and BibTeX); Tools › How to cite the tools lists all four.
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
