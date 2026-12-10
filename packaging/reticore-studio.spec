# PyInstaller recipe for the double-click Reticore Studio app.
# Build with:  pyinstaller packaging/reticore-studio.spec --noconfirm
import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_dynamic_libs, collect_submodules, copy_metadata

HERE = Path(SPECPATH)
sys.path.insert(0, str(HERE))
from version_info import version_resource  # noqa: E402

VERSION_RES = version_resource() if sys.platform == "win32" else None
# The four companion tools ship inside the app (Tools tab), each with its data files.
TOOLS = ["framegap", "frameflaw", "mxhetero", "openframecat"]
datas = collect_data_files("reticore_studio") + collect_data_files("reticore") + collect_data_files("ase")
datas += collect_data_files("spglib")
for _t in TOOLS:
    # package metadata too: the Tools tab reads each tool's installed version from it
    datas += collect_data_files(_t) + copy_metadata(_t)
datas += copy_metadata("reticore")
binaries = collect_dynamic_libs("spglib")
hidden = (
    [m for _t in TOOLS for m in collect_submodules(_t)]
    + collect_submodules("spglib")
    + collect_submodules("reticore")
    + collect_submodules("ase.io")
    + collect_submodules("uvicorn")
    + ["multipart", "python_multipart", "webview"]
)

a = Analysis(
    [str(HERE / "studio_entry.py")],
    datas=datas,
    binaries=binaries,
    hiddenimports=hidden,
    excludes=["tkinter", "matplotlib.tests", "numpy.tests", "scipy.tests", "pytest"],
)
pyz = PYZ(a.pure)
icon = str(HERE / ("icon.ico" if sys.platform == "win32" else "icon.png"))
exe = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name="ReticoreStudio",
    console=False,          # no terminal window
    icon=icon,
    version=VERSION_RES,
)
# Same program with a console window that shows the log, for troubleshooting.
exe_debug = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name="ReticoreStudio-debug",
    console=True,
    icon=icon,
    version=VERSION_RES,
)
coll = COLLECT(exe, exe_debug, a.binaries, a.datas, name="ReticoreStudio")

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name="Reticore Studio.app",
        icon=icon,
        bundle_identifier="io.github.zakir2022.reticorestudio",
        version=None,
        info_plist={
            "NSHighResolutionCapable": True,
            "CFBundleName": "Reticore Studio",
            "CFBundleDisplayName": "Reticore Studio",
            "NSHumanReadableCopyright": "Copyright (c) 2026 Zakir Ullah. MIT License.",
        },
    )
