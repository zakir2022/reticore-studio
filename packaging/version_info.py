# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
# Windows file-version resource for the PyInstaller exe (read by the spec).
import re
from pathlib import Path

_init = Path(__file__).parent.parent / "src" / "reticore_studio" / "__init__.py"
VERSION = re.search(r'__version__ = "([^"]+)"', _init.read_text()).group(1)
_nums = tuple(int(x) for x in re.findall(r"\d+", VERSION)[:3]) + (0,)
_nums = (_nums + (0, 0, 0, 0))[:4]


def version_resource():
    from PyInstaller.utils.win32.versioninfo import (
        FixedFileInfo, StringFileInfo, StringStruct, StringTable, VarFileInfo, VarStruct,
        VSVersionInfo,
    )

    strings = [
        StringStruct("CompanyName", "Zakir Ullah"),
        StringStruct("FileDescription", "Reticore Studio"),
        StringStruct("FileVersion", VERSION),
        StringStruct("InternalName", "ReticoreStudio"),
        StringStruct("LegalCopyright", "Copyright (C) 2026 Zakir Ullah. AGPL-3.0-or-later or commercial licence."),
        StringStruct("OriginalFilename", "ReticoreStudio.exe"),
        StringStruct("ProductName", "Reticore Studio"),
        StringStruct("ProductVersion", VERSION),
    ]
    return VSVersionInfo(
        ffi=FixedFileInfo(filevers=_nums, prodvers=_nums),
        kids=[
            StringFileInfo([StringTable("040904B0", strings)]),
            VarFileInfo([VarStruct("Translation", [0x0409, 1200])]),
        ],
    )
