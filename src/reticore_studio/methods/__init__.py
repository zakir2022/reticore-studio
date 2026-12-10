# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Methods paragraph writer.

Reads the input files Studio writes (or any VASP, Quantum ESPRESSO, CP2K,
ORCA, Gaussian or GAMESS input or output), works out how the calculation was
set up, and writes the "Computational details" paragraph with a citation for
every method, exportable as BibTeX or RIS.

* :mod:`.detect` reads the files into a flat settings dictionary.
* :mod:`.writer` turns the settings into the paragraph and reference list.
* :mod:`.references` holds the checked reference library and the exporters.
"""

from .detect import detect_files
from .writer import write_methods

__all__ = ["detect_files", "write_methods"]
