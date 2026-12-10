# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
# PyInstaller hook for RDKit, used by the Build tab (building blocks from
# SMILES) and the Conformers tab (conformer search, stereochemistry): its
# force-field and CIP parameter files ship as package data, its C++
# extension modules sit under rdkit.Chem, and its shared libraries live next
# to the package. Kept out of the spec so the branches that add packages
# there do not collide.
from PyInstaller.utils.hooks import collect_data_files, collect_dynamic_libs, collect_submodules

datas = collect_data_files("rdkit")
binaries = collect_dynamic_libs("rdkit")
hiddenimports = collect_submodules("rdkit.Chem")
