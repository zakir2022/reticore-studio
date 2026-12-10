# Conformers tab: conformer search, torsion scans, chirality and circular dichroism

![Conformer ensemble of (S)-ibuprofen with all conformers overlaid](screenshots/conformers-ensemble.png)

The Conformers tab finds the low-energy shapes of a molecule, shows them in the 3D view with their energies and Boltzmann populations, and writes ORCA or Gaussian jobs for the ones you pick. It also works out the stereochemistry: R/S and E/Z labels, centres that are not set, the stereoisomers and how they relate to each other.

## The molecule

Choose Structure in the viewer (anything you opened or built, with all its hydrogens) or Type a SMILES. For a structure, Studio reads the bonds and bond orders from the 3D geometry and the total charge, so the atom numbers stay the ones you see in the viewer. Show in 3D builds a SMILES as a 3D structure and loads it.

## Chirality and stereoisomers

Check stereochemistry lists every stereocentre and stereo double bond with its CIP label (R/S, E/Z, and r/s for pseudo-asymmetric centres) and labels them in 3D. A red ? and *not set* mark one whose configuration is not defined, for example a SMILES written without `@` or `/`. Studio says whether the molecule is chiral or not (meso compounds are recognised) and how many stereoisomers it has in all.

* Invert next to a centre builds the other configuration of that one centre (a diastereomer, or the enantiomer if it is the only centre), minimised and fitted onto the old structure.
* Mirror image reflects the whole structure: the enantiomer, with the same geometry and energy.
* List stereoisomers fills in the centres that are not set, or with *All, not only unset* gives every stereoisomer, each marked *same*, *enantiomer* or *diastereomer* compared with the loaded one, with a single MMFF94 energy and a Load button.

![Stereoisomers of tartaric acid](screenshots/conformers-chirality.png)

## Conformer search

| Setting | Default | |
|---|---|---|
| Method | Random (ETKDG) | RDKit ETKDG v3 embedding, or a *systematic torsion grid* over the rotatable bonds (120°, 60° or 30° steps; a random subset of the grid if it is too large) |
| Structures to try | auto | 60 to 600 by the number of rotatable bonds |
| Force field | MMFF94 | MMFF94, MMFF94s or UFF; UFF is used automatically when MMFF has no parameters (metals) |
| Energy window | 10 kcal/mol | |
| RMSD to merge | 0.5 Å | heavy atoms plus OH/NH hydrogens, with symmetry, so equivalent atoms swapped are not a new conformer |
| Stereoisomers | as loaded | centres that are not set are searched in each configuration; *All* searches every stereoisomer |

Each stereoisomer is searched on its own and every minimised geometry is checked against the stereoisomer it should be. Energies and Boltzmann populations are given within each stereoisomer, because stereoisomers do not interconvert by turning bonds; the table header of each isomer gives its lowest energy against the others (enantiomers come out equal). A structure loaded from the viewer is minimised too and marked yours on the conformer it becomes.

Click a row to see that conformer, ◀ ▶ to step through them, Overlay all to see the whole ensemble at once. Change the temperature or the unit (kcal/mol, kJ/mol) and the populations update at once. Tick conformers by hand or with Tick 95% of population / Tick within 3 kcal/mol, then save them as XYZ, SDF (with energies) or a CSV table.

## Torsion scan

Pick a rotatable bond and a step. Studio turns it through 360° with the rest of the molecule relaxed (or rigid) and plots the energy profile with the barrier and the minimum. Each angle is reached from the starting structure and step by step from either side, and the lowest is kept, so the profile does not jump when another part of the molecule flips. Click a point to see that geometry.

![Torsion scan of ibuprofen](screenshots/conformers-torsion-scan.png)

## Sending conformers to ORCA or Gaussian

Choose ORCA or Gaussian, the method and basis set (PBE0/def2-SVP by default; r2SCAN-3c and other composite methods work in ORCA), an optional solvent (CPCM in ORCA, SMD in Gaussian), optimisation and frequencies. Save N jobs… writes a zip with one folder per ticked conformer, `run_all.sh`, `ensemble.xyz` and `ensemble.csv`. The charge comes from the SMILES or the charge field and the multiplicity from the structure; D3(BJ) dispersion is added.

When the jobs are done, Read QM results… and pick the `.out` / `.log` files (they are matched by their `conf_..` names). The table gains ΔE or ΔG (QM) and the QM populations, sorted by the QM energy; the Gibbs energy is used when every conformer of a stereoisomer has one. Jobs that did not finish normally or have imaginary frequencies are flagged.

## Circular dichroism and optical rotation

The ECD, VCD and optical rotation of a chiral molecule are what tell its enantiomers apart: the two mirror images give the same spectrum with every band's sign flipped. Comparing the computed sign pattern (the Cotton effects) with the measured spectrum is how the absolute configuration is assigned.

In Optimise with ORCA or Gaussian, tick what to compute:

| | ORCA | Gaussian |
|---|---|---|
| ECD | a second job (`$new_job`) on the optimised geometry: `%tddft nroots N tda false end` | a `--Link1--` step: `TD=(NStates=N) Geom=Check Guess=Read` |
| VCD | `%freq DoVCD true end` in the frequency job (analytic Hessian) | `Freq=VCD` |
| [α]D | – | a `--Link1--` step: `Polar=OptRot CPHF=RdFreq` at 589.3 nm |

The ECD step uses its own functional (CAM-B3LYP by default, a common choice for ECD; diffuse basis functions such as def2-SVPD or aug-cc-pVDZ help for the higher states) and the same solvent model.

Read QM results… finds the rotatory strengths in the outputs (ORCA 5 and 6, both gauges, the velocity gauge preferred because it does not depend on the origin; Gaussian `R(velocity)`), the VCD rotational strengths (ORCA `VCD SPECTRUM`, Gaussian `Rot. str.`) and Gaussian's `[Alpha]`. Results from any other program can be read as a plain table with one transition per line: energy in eV (or wavelength in nm), R in 10⁻⁴⁰ cgs and optionally the oscillator strength, with `# E = -386.123 Eh` for the conformer's energy.

![ECD of (R)-3-methylcyclohexanone: Boltzmann average over two conformers and the (S) mirror image](screenshots/conformers-ecd.png)

*In the picture: (R)-3-methylcyclohexanone, rotatory strengths from CAM-B3LYP/def2-SVP TD-DFT on the two lowest conformers, read as plain tables. The n→π\* band near 300 nm comes out positive for (R), as measured for (R)-(+)-3-methylcyclohexanone.*

The Circular dichroism panel then draws the Boltzmann average over the conformers of each stereoisomer, weighted by the QM populations (Gibbs energies when every conformer has one) or else the force-field ones, as a solid line, and the mirror image, the other enantiomer, as a dashed line labelled with its configuration. ECD bands are Gaussians of half-width σ in eV (P. J. Stephens, N. Harada, *Chirality* 22, 229 (2010)), with an optional shift; VCD bands are Lorentzians of half-width γ in cm⁻¹ with a frequency scale factor. Show each conformer's weighted curve, the band positions, the UV spectrum (from the oscillator strengths), or load an experimental spectrum (two columns) to overlay it, scaled. The strongest Cotton effects are listed with their sign, and [α]D is given for both enantiomers. Save the curves as CSV or the plot as SVG.

The panel is always at the bottom of the tab, so finished outputs can be opened without a search first: Open ECD / VCD outputs… reads ORCA or Gaussian outputs, or plain tables, of one molecule. When their names match the conformers of the current search (`conf_01.out` ...) they join that ensemble; otherwise they are drawn as an ensemble of their own, weighted by their Gibbs energies when every file has one, else by their electronic energies, and the two curves are labelled *calculated* and *other enantiomer*.

## Notes

Force-field energies are a screening tool: always re-rank at the QM level before quoting populations. Very flexible molecules (more than about 12 rotatable bonds) need more structures than the automatic count, and macrocycles benefit from the ETKDG search rather than the grid.

References: S. Riniker, G. A. Landrum, *J. Chem. Inf. Model.* 55, 2562 (2015) (ETKDG); T. A. Halgren, *J. Comput. Chem.* 17, 490 (1996) (MMFF94); R. M. Hanson et al., *J. Chem. Inf. Model.* 58, 1755 (2018) (CIP rules, as implemented in RDKit's new CIP labeller); RDKit, https://www.rdkit.org; P. J. Stephens, N. Harada, *Chirality* 22, 229 (2010) (ECD band shapes and assignment).
