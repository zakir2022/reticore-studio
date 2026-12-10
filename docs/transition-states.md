# Transition states: NEB, TS searches and IRC

The TS tab sets up and checks transition-state calculations. It has four
panels:

| Panel | Program | What it does |
|---|---|---|
| VASP NEB | VASP + VTST | Takes the relaxed initial and final structures, interpolates the images (IDPP or linear), checks them and saves the `00 … NN` folders with INCAR, KPOINTS, a run script and a README. |
| NEB results | VASP + VTST | Reads the finished run (folder, `.zip`, or `neb.dat`) and draws the energy profile with the forward and reverse barriers. |
| Gaussian / ORCA | Gaussian 16, ORCA 6 | Writes a TS search followed by Freq and IRC: `Opt=(TS,CalcFC)`, QST2 or QST3 for Gaussian; `OptTS` or `NEB-TS` for ORCA. |
| Check TS + IRC | Gaussian, ORCA | Reads the output, counts the imaginary frequencies, animates any mode, and plots the IRC (and the ORCA NEB path). |

![NEB set-up](screenshots/ts-1-neb-setup.png)

## VASP NEB / CI-NEB

End points. Set the initial (00) and final structures from the viewer or
from a file (POSCAR, CONTCAR, CIF, XYZ). They must hold the same atoms in the
same order. Atoms that crossed a cell face between the two relaxations are
moved to the periodic image nearest their initial position, so they do not
travel through the whole cell.

Image check. Before anything is written the Studio reports:

* the path length (root-sum-square displacement, minimum image) and the
  largest step between neighbouring images, with the number of images that
  gives steps of about 0.8 Å;
* the shortest interatomic distance in each image; pairs closer than 0.6 × the
  sum of covalent radii are flagged (the case for `nebavoid.pl`);
* the atoms that move most;
* a 3D playback of the band.

INCAR. The NEB tags follow the VTST documentation:

```
ICHAIN = 0
IMAGES = 5
SPRING = -5           # negative: nudged elastic band
LCLIMB = .TRUE.       # climbing image
IBRION = 3            # with POTIM = 0: VASP's own optimizer off,
POTIM = 0             #   the VTST optimizer below takes over
IOPT = 3              # 1 LBFGS, 2 CG, 3 Quick-Min, 7 FIRE
EDIFFG = -0.05
```

`EDIFF = 1E-6`, `LWAVE` and `LCHARG` off. A usual route is Quick-Min or FIRE
first, then a restart with LBFGS once the band is close. The POTCAR is not
written; the README gives the element order. Copy the end-point OUTCARs into
`00` and the last folder: VASP does not compute the end points. The number of
cores must be a multiple of `IMAGES`.

## NEB results

Open the run folder (or a `.zip` of it, or `neb.dat` from `nebbarrier.pl`).
From each image the Studio reads the last `energy(sigma->0)`, the force along
the band (`NEB: projections on to tangent (spring, REAL)`) and the largest
atomic force (`FORCES: max atom, RMS`); distances come from the CONTCARs (or
POSCARs), or from the `NEB: distance to prev, next image` lines when only
OUTCARs are given. If an end point has no OUTCAR, type its energy.

The curve is a cubic Hermite spline through the images with slopes
dE/ds = −F∥, as `nebspline.pl` draws it. The panel shows the forward and
reverse barriers and the reaction energy (eV and kJ/mol), the highest image,
the image table, and warnings for intermediates (an interior minimum), an end
point that is the highest point, and images with large forces. It saves the
plot (PNG at 2240 × 1320 or SVG, white background), `neb.dat`,
`spline.dat` and `movie.xyz`.

![NEB energy profile](screenshots/ts-3-neb-energy-profile.png)

## Gaussian and ORCA TS searches

| Choice | Input written |
|---|---|
| Gaussian, from a guess | `#p B3LYP/Def2SVP EmpiricalDispersion=GD3BJ Opt=(TS,CalcFC,NoEigenTest,RecalcFC=5,MaxCycles=100) Freq` |
| Gaussian, QST2 | `Opt=(QST2,CalcFC)` with reactant and product (same atom order) |
| Gaussian, QST3 | `Opt=(QST3,CalcFC)` with reactant, product and TS guess |
| Gaussian IRC | `--Link1--` job: `IRC=(RCFC,MaxPoints=30,StepSize=10) Geom=AllCheck Guess=Read`, force constants from the checkpoint, both directions; LQA optional |
| ORCA, from a guess | `! … OptTS Freq IRC` with `%geom Calc_Hess true; Recalc_Hess 5 end` and `%irc MaxIter 30; Direction both end` |
| ORCA, NEB-TS | `! … NEB-TS Freq IRC` with `%neb NEB_End_XYZFile "product.xyz"; NImages 8; PreOpt false end`, optional `NEB_TS_XYZFile` |

The level of theory, solvent (PCM in Gaussian, CPCM in ORCA), charge and
multiplicity are set in the panel; the charge and multiplicity are checked
against the electron count. D3(BJ) is used, except for M06-2X (zero damping)
and ωB97X-D (built in). ORCA's r2SCAN-3c and PBEh-3c composites are offered
for ORCA only.

![ORCA OptTS input](screenshots/ts-4-orca-optts-irc-input.png)

## Checking a TS and its IRC

Open a Gaussian `.log` or ORCA `.out` (or an ORCA `_IRC_Full_trj.xyz`):

* Imaginary frequencies. One gives a first-order saddle point. None means
  a minimum. More than one means a higher-order saddle; save the geometry
  displaced ± along the extra mode and optimise again. A single imaginary
  frequency below 50 cm⁻¹ is flagged as possibly numerical noise.
* Animation. Click any frequency to play the mode in 3D; set the
  amplitude; save it as a multi-frame XYZ.
* IRC. The Gaussian `Summary of reaction path following` table or ORCA's
  `IRC PATH SUMMARY` is plotted relative to the TS (kcal/mol) with the
  barriers from each end. The Gaussian IRC geometries are also played back.
  The ends of an IRC are only approximate minima: optimise them before
  quoting barriers.
* ORCA NEB. The `PATH SUMMARY` of NEB, NEB-CI or NEB-TS is plotted with
  the climbing image and the optimised TS.

![Imaginary mode](screenshots/ts-6-gaussian-imaginary-mode.png)
![IRC profile](screenshots/ts-7-gaussian-irc-profile.png)

## References

* VTST tools, nudged elastic band and optimizers: <https://theory.cm.utexas.edu/vtsttools/neb>
* G. Henkelman, B. P. Uberuaga, H. Jónsson, *J. Chem. Phys.* **113**, 9901 (2000). <https://doi.org/10.1063/1.1329672>
* S. Smidstrup, A. Pedersen, K. Stokbro, H. Jónsson, *J. Chem. Phys.* **140**, 214106 (2014). <https://doi.org/10.1063/1.4878664>
* Gaussian 16 manual, Opt and IRC: <https://gaussian.com/opt/>, <https://gaussian.com/irc/>
* ORCA 6.1 manual, NEB and IRC: <https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/neb.html>
