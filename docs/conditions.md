# Conditions panel

The Conditions box in the Calculation tab holds one set of reaction conditions for every program: temperature, gas pressure, hydrostatic pressure on the cell, implicit solvent, electrolyte, pH and electrode potential. When you preview or save a job, each condition is written in the chosen program's own keywords. If a program has no keyword for a condition, nothing is written and the panel says so. A wrong or unknown keyword is never written; a combination that cannot be written correctly is refused with a message.

![Conditions panel for VASP](screenshots/conditions.png)

U, pH and temperature are shared with the free-energy diagram in the Results tab. The pH term there uses kT ln10 at the chosen temperature, and U can be given against SHE or RHE.

Siesta, Jaguar and QuantumATK rows apply once those builders are in the window.

## Gaussian

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | Yes | Freq Temperature=T Pressure=P (K, atm) | [Gaussian 16 manual: Freq, Temperature= and Pressure= (K, atm)](https://gaussian.com/freq/) |
| Temperature (molecular dynamics) | No | No molecular dynamics in this builder. |  |
| Hydrostatic pressure on the cell | No | Molecules have no cell. Use Pressure for thermochemistry instead. |  |
| Implicit solvent | Yes | SCRF=(PCM\|CPCM\|SMD,Solvent=name) | [Gaussian 16 manual: SCRF (PCM, CPCM, SMD; Solvent=)](https://gaussian.com/scrf/) |
| Electrolyte | No | The molecular solvent models here have no electrolyte. |  |
| Constant electrode potential | No | Molecular codes cannot hold an electrode potential. U and pH still shift the free-energy diagram. |  |

## ORCA

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | Yes | ! Freq and %freq Temp T Pressure P end | [ORCA 6.1 manual 4.7 Thermochemistry: %freq Temp (K), Pressure (atm)](https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/thermochemistry.html) |
| Temperature (molecular dynamics) | No | No molecular dynamics in this builder. |  |
| Hydrostatic pressure on the cell | No | Molecules have no cell. Use Pressure for thermochemistry instead. |  |
| Implicit solvent | Yes | ! CPCM(name); SMD adds %cpcm smd true SMDsolvent "name" end. No IEF-PCM. | [ORCA 6.0 manual 7.50 Implicit solvation: ! CPCM(solvent), %cpcm smd true SMDsolvent](https://www.faccts.de/docs/orca/6.0/manual/contents/detailed/solvationmodels.html) |
| Electrolyte | No | The molecular solvent models here have no electrolyte. |  |
| Constant electrode potential | No | Molecular codes cannot hold an electrode potential. U and pH still shift the free-energy diagram. |  |

## GAMESS

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | Partly | RUNTYP=HESSIAN (or HSSEND after an optimisation) and $FORCE TEMP(1)=T. GAMESS has no pressure keyword: thermochemistry is at 1 atm. | [GAMESS input manual: $FORCE TEMP(1), $STATPT HSSEND (thermochemistry at 1 atm only)](https://www.msg.chem.iastate.edu/gamess/documentation.html) |
| Temperature (molecular dynamics) | No | No molecular dynamics in this builder. |  |
| Hydrostatic pressure on the cell | No | Molecules have no cell. Use Pressure for thermochemistry instead. |  |
| Implicit solvent | Partly | $PCM SOLVNT=name with IEF=-10 (C-PCM) or IEF=-3 (IEF-PCM). SMD and solvents without built-in data (acetonitrile, DMF) are not written. | [GAMESS input manual: $PCM SOLVNT, IEF=-10 (C-PCM), IEF=-3 (IEF-PCM)](https://www.msg.chem.iastate.edu/gamess/documentation.html) |
| Electrolyte | No | The molecular solvent models here have no electrolyte. |  |
| Constant electrode potential | No | Molecular codes cannot hold an electrode potential. U and pH still shift the free-energy diagram. |  |

## Jaguar

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | Yes | ifreq=1 tmpini=T press=P (K, atm) | Jaguar command reference, gen section: ifreq, tmpini (K), press (atm) |
| Temperature (molecular dynamics) | No | No molecular dynamics in this builder. |  |
| Hydrostatic pressure on the cell | No | Molecules have no cell. Use Pressure for thermochemistry instead. |  |
| Implicit solvent | Yes | isolv=7 (PCM) or 8 (SMD) and solvent=name | Jaguar command reference, solvation keywords: isolv=7 (PCM), 8 (SMD), solvent |
| Electrolyte | No | The molecular solvent models here have no electrolyte. |  |
| Constant electrode potential | No | Molecular codes cannot hold an electrode potential. U and pH still shift the free-energy diagram. |  |

## VASP

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | No | Thermochemistry is done with the free-energy corrections, not in this input. |  |
| Temperature (molecular dynamics) | Yes | TEBEG = TEEND = T when the run is MD (IBRION=0) | [VASP wiki: TEBEG / TEEND (K), molecular dynamics with IBRION=0](https://www.vasp.at/wiki/index.php/TEBEG) |
| Hydrostatic pressure on the cell | Yes | ISIF=3 and PSTRESS = 10 x P(GPa) kB | [VASP wiki: PSTRESS (kB) with ISIF=3](https://www.vasp.at/wiki/index.php/PSTRESS) |
| Implicit solvent | Yes | VASPsol: LSOL=.TRUE., EB_K=epsilon (needs a VASPsol build) | [VASPsol (Mathew, Hennig et al.): LSOL, EB_K, TAU, LAMBDA_D_K](https://github.com/henniggroup/VASPsol) |
| Electrolyte | Yes | LAMBDA_D_K = Debye length (VASPsol) or C_MOLAR (VASPsol++) | [VASPsol (Mathew, Hennig et al.): LSOL, EB_K, TAU, LAMBDA_D_K](https://github.com/henniggroup/VASPsol) |
| Constant electrode potential | Yes | VASPsol++ EFERMI_ref, or a NELECT scan for the grand-canonical energy | [VASPsol++ README: ISOL=2, C_MOLAR, EFERMI_ref (constant potential)](https://github.com/VASPsol/VASPsol) |

## Quantum ESPRESSO

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | No | Thermochemistry is done with the free-energy corrections, not in this input. |  |
| Temperature (molecular dynamics) | Yes | tempw = T when calculation='md' | [Quantum ESPRESSO INPUT_PW: press (kbar), tempw (K), assume_isolated='esm', esm_bc, lgcscf/gcscf_mu (eV), lfcp + &FCP fcp_mu (eV)](https://www.quantum-espresso.org/Doc/INPUT_PW.html) |
| Hydrostatic pressure on the cell | Yes | calculation='vc-relax' with press = 10 x P(GPa) kbar | [Quantum ESPRESSO INPUT_PW: press (kbar), tempw (K), assume_isolated='esm', esm_bc, lgcscf/gcscf_mu (eV), lfcp + &FCP fcp_mu (eV)](https://www.quantum-espresso.org/Doc/INPUT_PW.html) |
| Implicit solvent | Yes | Environ: environ.in, run pw.x --environ | [Environ input reference: environ.in, environ_type, env_static_permittivity, env_electrolyte_ntyp, cion, zion, temperature; run pw.x --environ](https://environ.readthedocs.io/en/latest/input/environ_input.html) |
| Electrolyte | Yes | Environ env_electrolyte_ntyp=2, cion, zion=1 | [Environ input reference: environ.in, environ_type, env_static_permittivity, env_electrolyte_ntyp, cion, zion, temperature; run pw.x --environ](https://environ.readthedocs.io/en/latest/input/environ_input.html) |
| Constant electrode potential | Yes | ESM vacuum-slab-metal with lgcscf/gcscf_mu or lfcp/&FCP fcp_mu | [Quantum ESPRESSO INPUT_PW: press (kbar), tempw (K), assume_isolated='esm', esm_bc, lgcscf/gcscf_mu (eV), lfcp + &FCP fcp_mu (eV)](https://www.quantum-espresso.org/Doc/INPUT_PW.html) |

## CP2K

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | Partly | TC_TEMPERATURE, TC_PRESSURE when RUN_TYPE VIBRATIONAL_ANALYSIS | [CP2K input reference: VIBRATIONAL_ANALYSIS THERMOCHEMISTRY, TC_TEMPERATURE (K), TC_PRESSURE (Pa)](https://manual.cp2k.org/trunk/CP2K_INPUT/VIBRATIONAL_ANALYSIS.html) |
| Temperature (molecular dynamics) | Yes | &MD ENSEMBLE NVT TEMPERATURE T, CSVR thermostat, when RUN_TYPE MD | [CP2K input reference: MOTION/MD ENSEMBLE, TEMPERATURE (K), THERMOSTAT TYPE CSVR](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/MD.html) |
| Hydrostatic pressure on the cell | Yes | RUN_TYPE CELL_OPT and &CELL_OPT EXTERNAL_PRESSURE (bar) | [CP2K input reference: MOTION/CELL_OPT EXTERNAL_PRESSURE (bar)](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/CELL_OPT.html) |
| Implicit solvent | Partly | &SCCS RELATIVE_PERMITTIVITY (electrostatic part only) | [CP2K input reference: FORCE_EVAL/DFT/SCCS (RELATIVE_PERMITTIVITY, ANDREUSSI RHO_MAX/RHO_MIN)](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/SCCS.html) |
| Electrolyte | No | The SCCS model has no electrolyte; not written. | [CP2K input reference: FORCE_EVAL/DFT/SCCS (RELATIVE_PERMITTIVITY, ANDREUSSI RHO_MAX/RHO_MIN)](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/SCCS.html) |
| Constant electrode potential | No | No constant-potential setup is written for CP2K. |  |

## Siesta

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | No | Thermochemistry is done with the free-energy corrections, not in this input. |  |
| Temperature (molecular dynamics) | Partly | MD.TargetTemperature for Nose/Anneal runs | [Siesta manual: MD.TargetPressure (GPa) with MD.VariableCell; MD.TargetTemperature](https://docs.siesta-project.org/projects/siesta/en/latest/) |
| Hydrostatic pressure on the cell | Partly | MD.TargetPressure P GPa, only with 'Relax atoms and cell' | [Siesta manual: MD.TargetPressure (GPa) with MD.VariableCell; MD.TargetTemperature](https://docs.siesta-project.org/projects/siesta/en/latest/) |
| Implicit solvent | No | Siesta has no implicit solvent model; not written. |  |
| Electrolyte | No | Not available for this program. |  |
| Constant electrode potential | No | Not available in Siesta; not written. |  |

## QuantumATK

| Condition | Written | How | Manual |
|---|---|---|---|
| Temperature and gas pressure (thermochemistry) | No | Thermochemistry is done with the free-energy corrections, not in this input. |  |
| Temperature (molecular dynamics) | No | Not available for this program. |  |
| Hydrostatic pressure on the cell | Partly | OptimizeGeometry(target_stress=P*GPa), only with 'Optimise atoms and cell' | [QuantumATK manual: OptimizeGeometry target_stress (a single value is the external pressure)](https://docs.quantumatk.com/manual/Types/OptimizeGeometry/OptimizeGeometry.html) |
| Implicit solvent | No | Implicit solvent is not written into the QuantumATK script. |  |
| Electrolyte | No | Not available for this program. |  |
| Constant electrode potential | No | Not written for QuantumATK. |  |

## Electrode potential and pH

* On the RHE scale, U(SHE) = U(RHE) - kT ln10 pH.
* For constant-potential runs the target Fermi level is E_F = -(U(SHE) + 4.44) eV, with the SHE at 4.44 V against vacuum (Trasatti, Pure Appl. Chem. 58, 955, 1986). The 4.44 V is editable in the panel, because the reference of the Fermi level depends on the solvation model.
* VASP: VASPsol++ holds the Fermi level at EFERMI_ref (ISOL = 2, needs an electrolyte). The NELECT scan writes run_nelect_scan.sh, which runs one job per extra-electron offset so the grand energy can be fitted against U = -(E_F + FERMI_SHIFT) - 4.44.
* Quantum ESPRESSO: ESM vacuum-slab-metal (esm_bc = 'bc3') with either grand-canonical SCF (lgcscf, gcscf_mu) or the fictitious charge particle (lfcp, &FCP fcp_mu). The slab is moved so that it is centred at z = 0, as ESM requires. Environ is not combined with ESM here.
* The free-energy diagram uses the computational hydrogen electrode (Norskov et al., J. Phys. Chem. B 108, 17886, 2004).
