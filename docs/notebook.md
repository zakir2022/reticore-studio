# Project notebook

The Notebook tab keeps every calculation of a study in one place, so you
can find it again, compare it with the others and hand the whole study to
someone else.

![Notebook tab](screenshots/notebook.png)

## What gets saved

With *Save every calculation I build, read or submit* ticked (the default),
Studio adds an entry when you

* save a job folder in the Calculation tab: the structure, the program,
  its settings and every input file, with status *planned*;
* open an output in the Results tab: the energy, convergence, forces,
  magnetisation, final geometry, HOMO-LUMO or band gap and Fermi level, and
  the output file itself (files over 25 MB are summarised but not copied).
  If a *planned*, *submitted* or *running* entry has the same formula and
  program, the result is added to it instead of making a new entry;
* submit a job to a cluster from the Server window: the server, job id,
  scheduler and folder, with status *submitted*. Reading an output from that
  folder later fills in the results of the same entry.

+ Current structure adds the structure in the 3D view by hand.

## One entry

Click an entry to edit its title, status, tags and notes, see its results,
view or save its files, attach another output, load the structure or the
final geometry in 3D, or set up the Calculation tab with the same settings.
When the server connection is available, *Check the queue* asks the
scheduler whether the job is still pending or running.

![Notebook entry](screenshots/notebook-entry.png)

## Compare

*Compare in a table* shows the ticked entries (or all of those that match
the search) side by side. Click a heading to sort. Energies are shown
relative to the lowest one or to any entry you choose, in eV, meV, kJ/mol or
kcal/mol. *Save as CSV* gives the same table for a spreadsheet.

![Compare table](screenshots/notebook-compare.png)

## Reproducibility bundle

*Export bundle* writes a zip with

* `README.md`: the project description, a table of all calculations, the
  software versions and how to rerun them;
* `notebook.csv` and `manifest.json`: the results and settings;
* `calculations/<id>_<name>_<program>/` for each entry: `structure.xyz`
  (and `.cif` for periodic cells), the final geometry, `inputs/`, `outputs/`,
  `entry.json` and `notes.md`.

POTCAR and pseudopotential files are never included.

## Projects

A project is a folder. Its notebook is a single SQLite file in it,
`reticore-notebook.sqlite`, so you can copy, sync or back up the folder and
open it on another computer. *Switch…* opens another folder or starts a new
project; Studio remembers the recent ones. The first project is
`Reticore Projects/My project` in your home folder.
