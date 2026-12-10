# Methods paragraph

The Results tab writes the "Computational details" section of a paper for you.
Press From the Calculation tab to describe the job you just set up, or
Open calculation files… and pick any mix of inputs and outputs (INCAR,
KPOINTS, POTCAR, POSCAR, OUTCAR, vasprun.xml, pw.x input or output, CP2K input
or output, ORCA, Gaussian or GAMESS input or output). Studio reads the program
and version, functional, basis set or PAW/pseudopotentials and cutoffs,
dispersion correction, DFT+U, k-point grid, smearing, solvation, charge and
spin, convergence criteria and the kind of job (optimisation, frequencies,
TD-DFT, MD), and writes the paragraph with a citation for each item.

* Citations as numbers `[1]`, author–year, or LaTeX `\cite{}` keys.
* Export the reference list as BibTeX or RIS, or copy it as text.
* Every DOI in the reference library was checked against its Crossref record
  (Reticore Studio's own against DataCite); run
  `python scripts/check_references.py` to check them again. Gaussian has no
  DOI and is cited as software.
* Nothing is guessed: anything the files do not say, or that the library has
  no reference for, is listed under "Check before you submit", and every
  detected setting can be corrected in the panel.

![Methods paragraph](screenshots/methods-paragraph.png)
