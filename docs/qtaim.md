# QTAIM and NCI analysis

The QTAIM tab analyses the electron density of a molecule from its
wavefunction file. It has two parts:

* Atoms in molecules (QTAIM). Finds every critical point of ρ (nuclear,
  bond, ring and cage), traces the bond paths, and reports at each bond
  critical point (BCP) ρ, ∇²ρ, the Hessian eigenvalues, the kinetic (G),
  potential (V) and total (H = G + V) energy densities, |V|/G, G/ρ and the
  ellipticity. Each bond is classed as shared-shell, intermediate or
  closed-shell, and hydrogen bonds get an energy estimate.
* Non-covalent interactions (NCI). The reduced density gradient (RDG)
  against sign(λ₂)ρ: the scatter plot, and RDG isosurfaces coloured blue
  (strong attraction, hydrogen bonds), green (van der Waals) and red (steric
  repulsion), with a colour bar.

![Bond critical points and bond paths of the water dimer](screenshots/qtaim-water-dimer.png)

![NCI isosurface and RDG scatter plot of the water dimer](screenshots/nci-water-dimer.png)

## Getting a wavefunction file

| Program | What to do | File to open |
|---|---|---|
| Gaussian | add `Output=WFX` to the route and a file name after the geometry | `.wfx` |
| Gaussian | or keep the `.chk` and run `formchk job.chk job.fchk` | `.fchk` |
| ORCA | run the job, then `orca_2aim job` | `.wfx` (older ORCA: `.wfn`) |
| ORCA | or `orca_2mkl job -molden` | `.molden.input` |
| PySCF, Psi4, Molpro, Turbomole | write a Molden file | `.molden` |

How to make one… in the panel writes a Gaussian or ORCA job for the
current structure with these keywords already in. Tick *Correlated density*
for an MP2 density (Gaussian `Density=Current`, ORCA relaxed MP2 natural
orbitals).

Avoid ECP basis sets on the atoms you analyse (def2 basis sets use ECPs after
Kr): the core density is then missing. Use an all-electron basis instead.

## How it works

The density, its gradient and Hessian, and G are computed exactly from the
basis functions (no grid), in `wavefunction.py`. Pure (spherical) functions
are expanded into Cartesian Gaussians; Molden files are checked against the
orbital norms so ORCA's own normalisation and sign conventions are handled.

The critical point search (`qtaim.py`) starts Newton-Raphson from the
nuclei, the midpoints of atom pairs and the centres of atom triangles and
tetrahedra (the same starting points Multiwfn uses), keeps the converged
points, and checks the Poincaré–Hopf relation n − b + r − c = 1. If that
fails, it searches again from random points; *Thorough search* does this
from the start. Bond paths follow ∇ρ uphill from each BCP to the two
attractors.

At each BCP: V = ¼∇²ρ − 2G (local virial theorem), H = G + V,
ε = λ₁/λ₂ − 1. Classification (Espinosa et al. 2002): |V|/G > 2
shared-shell, 1–2 intermediate, < 1 closed-shell. Hydrogen-bond energies:
E_HB = V/2 (Espinosa, Molins, Lecomte 1998), which is known to overestimate,
and BE ≈ −223.08 ρ + 0.7423 kcal/mol for neutral complexes (Emamian, Lu,
Kruse, Emamian 2019).

NCI: s = |∇ρ| / (2(3π²)^⅓ ρ^⁴ᐟ³) on a box grid (0.25, 0.15 or 0.10 bohr),
with s set to 100 where ρ > 0.05 au so covalent regions are not drawn.
*Save cubes + VMD script* writes both cube files, the scatter data as CSV,
and a VMD script for the usual NCI picture.

## Checks

The test suite (`tests/test_qtaim.py`) uses B3LYP/def2-SVP water dimer and
benzene wavefunctions computed with PySCF and saved as Molden, .wfn, .wfx and
.fchk:

* ρ, ∇ρ, ∇²ρ and G agree with PySCF's own evaluator to 1e-14 (Molden) and to
  the printed precision (about 1e-8) for .wfn, .wfx and .fchk. Gaussian's own
  .fchk and .wfn files for the same calculation, including s to h functions in
  pure and Cartesian form, give the same density. ORCA Molden files
  integrate to the right number of electrons.
* Water dimer: 6 NCP, 5 BCP, Poincaré–Hopf satisfied; one O···H hydrogen
  bond.
* Benzene: 12 NCP, 12 BCP, 1 RCP at the ring centre; C–C ρ = 0.308 au,
  ellipticity 0.21 (Bader's aromatic C–C ε ≈ 0.23); ring centre ρ = 0.020 au.
* Cubane (checked during development, not in the suite): 16 NCP, 20 BCP, 6 RCP, 1 CCP.

Water dimer hydrogen bond (S22 geometry, O···H 1.95 Å) at three levels:

| Level | ρ (au) | ∇²ρ (au) | H (au) | \|V\|/G | E_HB = V/2 | BE from ρ |
|---|---|---|---|---|---|---|
| HF/aug-cc-pVTZ | 0.0231 | 0.0851 | +0.0005 | 0.98 | −6.4 | −4.4 |
| B3LYP/aug-cc-pVTZ | 0.0252 | 0.0794 | −0.0002 | 1.01 | −6.4 | −4.9 |
| MP2/aug-cc-pVTZ | 0.0235 | 0.0850 | +0.0001 | 1.00 | −6.6 | −4.5 |

(energies in kcal/mol). These fall in Koch and Popelier's hydrogen-bond
ranges (ρ 0.002–0.034 au, ∇²ρ 0.024–0.139 au), agree with the published
water dimer values H ≈ +0.0007 au and |V|/G ≈ 0.97 at O···H = 1.947 Å
([Exploring the Non-Covalent Bonding in Water Clusters](https://pmc.ncbi.nlm.nih.gov/articles/PMC10049637/)),
and the ρ-based estimate is close to the CCSD(T) binding energy of about
5.0 kcal/mol, while V/2 overestimates it as expected.

## Multiwfn

[Multiwfn](http://sobereva.com/multiwfn/) by Tian Lu is a free, open-source
wavefunction analysis program. It is not bundled. If it is installed
(`Multiwfn_noGUI` or `Multiwfn` on the PATH, in `$Multiwfnpath`, or a path
you give), Run Multiwfn and compare runs its topology search on the same
file (main function 2: search from nuclei, pair midpoints, triangles and
pyramids, generate paths, write CPprop.txt) and lists the differences. You
can also run it yourself and use Compare a CPprop.txt…. Please cite
Multiwfn when you use it: T. Lu, F. Chen, J. Comput. Chem. 33, 580 (2012).

## References

* R. F. W. Bader, *Atoms in Molecules: A Quantum Theory*, Oxford (1990).
* U. Koch, P. L. A. Popelier, J. Phys. Chem. 99, 9747 (1995).
* E. Espinosa, E. Molins, C. Lecomte, Chem. Phys. Lett. 285, 170 (1998).
* E. Espinosa, I. Alkorta, J. Elguero, E. Molins, J. Chem. Phys. 117, 5529 (2002).
* S. Emamian, T. Lu, H. Kruse, H. Emamian, J. Comput. Chem. 40, 2868 (2019).
* E. R. Johnson, S. Keinan, P. Mori-Sánchez, J. Contreras-García, A. J. Cohen, W. Yang, J. Am. Chem. Soc. 132, 6498 (2010).
