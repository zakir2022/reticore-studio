# Test grids for the Orbitals tab

Water, B3LYP/6-31G*, computed with PySCF 2.15 `pyscf.tools.cubegen`
(Gaussian cube format, bohr):

| file | content | grid |
|---|---|---|
| water_homo.cube | HOMO (1b1), signed | 20³, 5 bohr margin |
| water_lumo.cube | LUMO (4a1), signed | 20³ |
| water_density.cube | total SCF density | 20³ |
| water_esp.cube | electrostatic potential | 16³ (a different grid on purpose, to test re-gridding) |

HOMO −7.91 eV, LUMO +1.86 eV at this level.
