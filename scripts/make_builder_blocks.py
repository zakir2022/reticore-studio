# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Embed the organic building blocks of the reticular builder once, with
RDKit, and store their coordinates in src/reticore_studio/data/builder_blocks.json.

Run after changing reticular.ORGANIC:  python scripts/make_builder_blocks.py
Shipping the coordinates keeps library builds fast and identical on every
computer; custom SMILES are still embedded on the fly.
"""

import json
from pathlib import Path

import numpy as np

from reticore_studio import reticular as R

out = []
for key, (label, smi, note) in R.ORGANIC.items():
    b = R.embed_smiles(smi, key, label, note, n_conf=60, seed=11)
    out.append({
        "key": key, "label": label, "smiles": smi, "note": note, "kind": "organic",
        "symbols": b.symbols,
        "positions": np.round(b.positions, 4).tolist(),
        "conns": [{"anchor": int(c["anchor"]), "dir": np.round(c["dir"], 5).tolist(), "order": int(c["order"])} for c in b.conns],
    })
    print(f"{key:14s} {b.n}-c  {len(b.symbols):3d} atoms")
path = Path(R.__file__).parent / "data" / "builder_blocks.json"
path.write_text(json.dumps({"generator": "scripts/make_builder_blocks.py", "blocks": out}, separators=(",", ":")) + "\n")
print("wrote", path)
