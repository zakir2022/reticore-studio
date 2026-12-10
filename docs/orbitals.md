# Orbitals tab: HOMO/LUMO, ESP maps, Bader charges and density differences

![HOMO and LUMO side by side](screenshots/orbitals.png)

## Frontier orbitals

Orbitals › Open orbital files… and pick one or more of:

* cube files of single orbitals (Gaussian `cubegen`, ORCA `%plots` or `orca_plot`, PySCF, Multiwfn, CP2K) or one cube holding several orbitals;
* a Gaussian `.fchk` or a `.molden` file (ORCA: `orca_2mkl job -molden`), from which Studio makes HOMO−n … LUMO+n itself, with their energies and the HOMO–LUMO gap;
* VASP `PARCHG` files. These hold |ψ|², so they are drawn in one colour.

Choose *Two side by side*, *One* or *All in a grid*. The isovalue slider shows how much of the orbital the surface holds; 0.02–0.05 a.u. is usual in papers. Pick the lobe colours (red/blue, blue/yellow, purple/orange, green/magenta, teal/gold or your own pair), the opacity and solid or mesh surfaces. Rotating one panel turns them all.

## Electrostatic potential map

Open density + ESP… with two files: the density and the potential on a grid.

* Gaussian: `cubegen 0 Density=SCF job.fchk dens.cube -3 h` then `cubegen 0 Potential=SCF job.fchk esp.cube -1 h dens.cube` (the `-1` reuses the density grid).
* ORCA 6.1+: `orca_plot job.gbw -i`, plot type 2 for the density and 43 for the ESP, Gaussian cube format.
* VASP: CHGCAR with LOCPOT (`LVHAR = .TRUE.`); the sign of LOCPOT is flipped so red still means electron-rich.

The ESP is coloured on the 0.001 a.u. density surface (editable) with a colour bar in kcal/mol, V or a.u. If the two grids differ, the ESP is interpolated onto the density grid. Studio warns when the surface touches the edge of the cube box.

## Bader charges

Studio reads `ACF.dat` from the Henkelman group's [bader program](https://henkelmanlab.org/code/bader/) (a separate download with its own terms; not bundled). Choose ACF.dat, the structure it was run on (CHGCAR, POSCAR or the cube file) and, for VASP, the POTCAR or OUTCAR. Net charge = valence (ZVAL) − Bader population. Atoms are coloured by charge with labels, and there is a table, a per-element summary and a CSV. Make CHGCAR_sum… adds AECCAR0 and AECCAR2 like `chgsum.pl`; Run bader… appears when `bader` is on the PATH.

VASP recipe: `LAECHG = .TRUE.`, `LCHARG = .TRUE.` and a fine FFT grid, then `bader CHGCAR -ref CHGCAR_sum`. Cube files from Gaussian or ORCA work too: `bader density.cube`.

## Charge-density difference

Choose the whole system (AB) and the fragments (A, B, …), computed in the same cell with the same grid. Δρ = ρ(AB) − ρ(A) − ρ(B) is drawn in yellow (electrons gained) and cyan (electrons lost), with the plane-averaged Δρ and the displaced charge Δq along the c axis.

## Pictures for papers

PNG (600 or 300 dpi, with the resolution stored in the file) or SVG at 85 mm (one column) or 178 mm (two columns), 7 pt Arial captions, white, dark or transparent background. In the SVG the captions and colour bar stay vector; the 3D panels are embedded images.

## How to make the files

How to make the files writes the exact lines for the loaded structure: a `cubegen` script for Gaussian, a `%plots` block and the `orca_plot` steps for ORCA, and INCAR fragments for VASP (PARCHG, Bader, ESP and density difference).
