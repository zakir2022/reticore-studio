# Surface energy tab

Surface energies from slab calculations, made for teaching: every step a
student would do by hand (cut, check, converge, fit, compare facets) is a
button, and each number comes with the condition it depends on.

![A Cu(111) slab cut from bulk copper, seen from the side with its periodic images](screenshots/surface-energy-slab.png)

## 1 · Bulk crystal

Pick a textbook crystal (Cu, Ag, Au, Pt, Pd, Ni, Al, Fe, W, Si, MgO, NaCl,
ZnO, rutile TiO2, CeO2, SrTiO3) or use the loaded structure (any CIF or
POSCAR with a 3D cell). For real work, relax the lattice constant with the
same functional and settings first and cut from the relaxed cell; otherwise
the slabs are strained and γ drifts with thickness (the linear fit in step 4
shows how much).

## 2 · Cut a slab

* Miller indices refer to the standard conventional cell found by spglib
  (fcc (111), rutile (110), wurtzite (001) = (0001)). Any hkl works.
* Studio builds the smallest stoichiometric block with (hkl) as its face
  (two lattice vectors in the plane and one through the stack of planes), so a
  layer is always a whole number of formula units. The panel lists its
  atomic planes, spacing, surface cell and area.
* Termination chooses which atomic plane is at the bottom. For each
  termination the panel shows the top face, whether the slab is
  stoichiometric, whether its two faces are equivalent (a symmetry operation of
  the slab swaps them) and its Tasker type from formal charges: 1 (neutral
  planes), 2 (charged planes, no dipole) or 3 (polar).
* Same face on top adds one more plane of the bottom kind, so both faces
  end alike. For compounds this can make the slab non-stoichiometric; the
  panel says so.
* Fix bottom planes holds atomic planes at their bulk positions; they get
  grey halos in the 3D view and selective-dynamics flags in every input.
* In-plane repeat makes a supercell in the surface plane (for adsorbates,
  or for CP2K, which runs at the Γ point only).

The slab is shown from the side with its periodic images, and a stack diagram
gives each plane's height and element.

![A polar ZnO(0001) cut: the panel says why it has no finite γ](screenshots/surface-energy-polar.png)

## 3 · Plan the calculations

A convergence set for the slab of step 2: γ against the number of layers (at
the chosen vacuum) and against the vacuum (at the chosen number of layers),
plus other facets for the Wulff shape. Every facet also gets a bulk
reference cut with the same in-plane cell and k-mesh as its slabs, which
removes most of the k-point error from E_slab − n·E_bulk.

Static twins (on by default when planes are fixed) add a single-point copy
of each slab, so the relaxed face can be separated from the frozen one.

Save the job folders writes a zip with one folder per job for

| Program | Licence | Relaxed slab | Static | Fixed planes | Dipole correction |
|---|---|---|---|---|---|
| Quantum ESPRESSO (default) | free | `calculation = 'relax'` | `'scf'` | `0 0 0` flags | `tefield`, `dipfield`, `edir = 3` |
| CP2K | free | `GEO_OPT` | `ENERGY` | `&FIXED_ATOMS` | `SURFACE_DIPOLE_CORRECTION` |
| SIESTA | free | `MD.TypeOfRun CG` | single point | `Geometry.Constraints` | `Slab.DipoleCorrection` |
| VASP | licence | `IBRION = 2`, `ISIF = 2` | `NSW = 0` | selective dynamics | `LDIPOL`, `IDIPOL = 3` |
| QuantumATK | licence | `relax` | `scf` | `fixed` | Neumann boundary (`slab=True`) |

plus `jobs.json` (what each folder is), `README.txt` and `run_all.sh`.
Molecular codes (ORCA, Gaussian, GAMESS) have no periodic cell and cannot run
a slab; if the Calculation tab is set to one, this tab says so.

Try it now with EMT runs the whole set in seconds with ASE's
effective-medium potential, for Al, Cu, Ag, Au, Ni, Pd and Pt only. It is a
toy model, not DFT, and is labelled as such; it lets a class see the
convergence plots and the Wulff shape before any DFT job has finished.

## 4 · Energies and γ

Type the energies, or Read finished jobs (folder) to pick the whole
folder: each OUTCAR, `pw.out`, `cp2k.out`, `siesta.out` or `atk_result.json`
is matched to its job by folder name (or, failing that, by atom count). Then,
for each slab:

* γ = (E_slab − n·E_bulk) / 2A for a stoichiometric, non-polar slab;
* two different faces: the value is marked as their average;
* fixed bottom planes + static twin: γ_relaxed = (E_relaxed − n·E_bulk)/A − γ_unrelaxed,
  with γ_unrelaxed = (E_static − n·E_bulk)/2A shown next to it; without the
  twin the value is marked as mixed;
* polar (Tasker 3): no γ, with the reason;
* non-stoichiometric: no single γ. For a binary compound, give the
  energies of the elements in their reference states and Studio draws
  γ(Δμ) between the two stability limits (Δμ from ΔH_f/y to 0).

Plots: γ against layers, with the linear fit E_slab(n) = n·ε + 2Aγ
(Fiorentini and Methfessel, *J. Phys.: Condens. Matter* 8, 6525 (1996)), the
bulk mismatch ε − E_bulk and the drift it causes per layer; E_slab against n
with the intercept 2Aγ marked; γ against vacuum; a band of ±0.01 J/m² around
the last point and the first thickness or vacuum from which γ stays inside
it. Units: J/m², eV/Å² or meV/Å². Every plot saves as PNG, SVG or CSV; the
table saves as CSV.

![γ against the number of layers for Cu(111) with the linear fit](screenshots/surface-energy-convergence.png)

## 5 · Wulff shape

The best γ of each facet (the fit where there is one, else the thickest
slab) fills the facet list; add or edit facets by hand. Studio applies the
crystal's point group to each facet, intersects the planes at distances
proportional to γ, and draws the polyhedron (drag to turn) with the area
fraction of each family. Facets whose γ is too high to appear are listed.

![Wulff shape of Cu from the (111), (100) and (110) surface energies](screenshots/surface-energy-wulff.png)

## A worked example for a class (Quantum ESPRESSO)

1. Surface energy › Crystal: *Cu, fcc* › Use this crystal.
2. Miller indices **111**, 5 layers, 15 Å vacuum, fix 0 planes › Cut slab.
3. Layers to try `3 4 5 6 7 9`, vacuum `6 8 10 15 20`, other facets `100 110`
   › Make the job list › Try it now with EMT to see the whole method.
4. Program *Quantum ESPRESSO* › Save the job folders. Put `Cu.UPF` in
   each folder (or set `pseudo_dir`) and run `pw.x -in pw.in > pw.out`.
5. Read finished jobs (folder) on the unzipped folder: the table, plots,
   fit and Wulff shape fill in.

For reference, PBE gives about 1.3 J/m² for Cu(111); experiment (averaged
over facets, from the liquid) about 1.8 J/m².

## Code

* `src/reticore_studio/slabs.py`: oriented units, terminations, slabs,
  stoichiometry, face equivalence and Tasker polarity.
* `src/reticore_studio/surface_energy.py`: γ, fits, convergence, γ(Δμ),
  Wulff construction and the EMT demo.
* `src/reticore_studio/surface_energy_api.py`: the `/api/surfen/*` endpoints,
  batch writers and output reading.
* `src/reticore_studio/static/surface_energy.js` and `.css`: the tab.
* `tests/test_surface_energy.py`.
