# Test data

Sample outputs used by `tests/test_codes.py`.

| Files | Source | Licence |
|---|---|---|
| `siesta/cg.out`, `siesta/fe_spin.out`, `siesta/pdos_kp_pol.out` | Reference outputs of the Siesta test suite (`Tests/08.GeometryOptimization`, `02.SpinPolarization`, `06.DensityOfStates`), <https://gitlab.com/siesta-project/siesta>. The original developer's build paths are replaced by `/path/to/siesta`; nothing else is changed. | Siesta is GPL-3.0; these are program outputs used as test fixtures. |
| `jaguar/*.out` | Jaguar 13.3 regression outputs from cclib (`data/Jaguar/basicJaguar13.3`), <https://github.com/cclib/cclib>. Unchanged. | BSD-3-Clause, © cclib developers. |
| `siesta/si.bands`, `siesta/si.DOS` | Synthetic. These files follow the `.bands` and `.DOS` formats in the Siesta manual. | AGPL-3.0-or-later (this repository) |
| `quantumatk/si_summary.json` | Synthetic. This file follows the summary format that Studio's QuantumATK script writes. | AGPL-3.0-or-later (this repository) |

The POTCAR tests create stub files at run time, labelled
"SYNTHETIC TEST STUB". No VASP potential data is in this repository.
