# ISC and RISC rates: Gaussian, then ORCA

The Excited tab walks through the study that is usually done by hand:
geometries and Hessians in Gaussian, spin–orbit coupling and rates in ORCA.
Each step writes a job folder (zip) with a README and a run script, and reads
the outputs of the step before.

| Step | Program | What the Studio writes or reads |
|---|---|---|
| 1 | Gaussian | `01_S0_opt_freq.gjf` (DFT), `02_S1_opt_freq.gjf` (TD-DFT root 1, starts from the S0 checkpoint), `03_T1_opt_freq.gjf` (unrestricted triplet, or TD-DFT triplet root), `run_gaussian.sh` (runs them in order, then `formchk`). |
| 2 | Studio | Reads `S0.fchk`, `S1.fchk`, `T1.fchk` and the `.log` files. Shows adiabatic S1, T1, ΔE_ST (and 0–0 values with ZPE), checks for imaginary frequencies, and writes `S0.hess`, `S1.hess`, `T1.hess` (the Gaussian Hessians in ORCA's format), the `.xyz` geometries and `04_soc_T1geom.inp`, `04_soc_S1geom.inp`. |
| 3 | ORCA | SOC-TD-DFT (`DOSOC TRUE`, `RI-SOMF(1X)`) at the T1 geometry (for ISC) and at the S1 geometry (for RISC). The Studio reads the `CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS` table and writes the ESD inputs. |
| 4 | ORCA | `05_isc_S1_to_T1.inp` and `06_risc_T1_to_S1.inp` (`ESD(ISC)`), optional `07_fluorescence_S1.inp` (`ESD(FLUOR)`) and `08_phosphorescence_T1.inp` (`ESD(PHOSP)`, three sublevels). The Studio reads the rates. |
| 5 | Studio | Energy diagram with ΔE_ST and the rates; save as PNG (white background, 2400 × 1680) or SVG. |

## The rules it applies

These follow the ORCA 6.1 manual, *Excited State Dynamics* and *Intersystem
Crossing Rates*:

* DELE is the adiabatic electronic energy difference, initial minus final
  state, each at its own optimised geometry, without zero-point energy.
  It is positive for ISC (S1 → T1) and negative for RISC (T1 → S1).
* The ESD input uses the geometry of the final state, so the SOC is
  computed twice: at the T1 geometry for ISC and at the S1 geometry for RISC.
* SOCME for S1 → T1 (final state a triplet) sums the three sublevels:
  SOCME = √(|Z|² + |X|² + |Y|²). For T1 → S1 (final state a singlet) they are
  averaged: SOCME = √((|Z|² + |X|² + |Y|²)/3). ORCA wants it in atomic units
  (1 a.u. = 219 474.63 cm⁻¹). The manual's acetophenone row (3.19 cm⁻¹ →
  1.45 × 10⁻⁵ a.u.) is one of the tests.
* With Herzberg–Teller switched on, each triplet sublevel is its own
  TD-DFT job (`TROOTSSL 1, 0, -1`, `DOHT TRUE`); the Studio sums the three
  ISC rates and averages the three RISC rates. Use it when the SOCME is small
  (below about 5 cm⁻¹).
* Phosphorescence is the average of the three sublevel rates (`IROOT 1, 2, 3`).
* Duschinsky rotation (`USEJ TRUE`) is always on: ISC rates depend strongly
  on it.

ORCA's `B3LYP/G` is used when Gaussian runs `B3LYP`, so both use the same
VWN correlation. Dispersion maps GD3BJ → D3BJ and GD3 → D3ZERO; PCM solvents
map to CPCM.

## Check under the diagram

For S1 and T1 in equilibrium, detailed balance gives
k_RISC ≈ (k_ISC / 3) · exp(−ΔE_ST / k_BT): the 1/3 is the three triplet
sublevels against one singlet, and the exponential is the uphill gap. It
ignores the vibrational partition functions, so it is a check, not a
replacement: a ratio far from 1 usually means a wrong DELE or SOCME in one of
the two runs. For S1 = 2.15 eV, T1 = 1.71 eV and k_ISC = 1.54 × 10¹⁰ s⁻¹ it
gives about 1.7 × 10² s⁻¹, against 2.17 × 10² s⁻¹ from ESD.

## References

* ORCA 6.1 manual, Excited State Dynamics:
  <https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/esd.html>
* B. de Souza, F. Neese, R. Izsák, *J. Chem. Phys.* **148**, 034104 (2018),
  fluorescence rates with the path-integral approach.
  <https://doi.org/10.1063/1.5010895>
* B. de Souza, G. Farias, F. Neese, R. Izsák, *J. Chem. Theory Comput.* **15**,
  1896 (2019), phosphorescence rates with TD-DFT.
  <https://doi.org/10.1021/acs.jctc.8b00841>

## Test files

`tests/data/isc` holds formaldehyde S0, S1 and T1 `.fchk` files with real
B3LYP/def2-SVP geometries, energies and Hessians (computed with PySCF and
written in Gaussian's `.fchk` layout; `make_samples.py`). The `.log`, SOC and
ESD outputs (`samples_text.py`) follow the Gaussian and ORCA layouts but their
couplings and rates are illustrative, not program results.
