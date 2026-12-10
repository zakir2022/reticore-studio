# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Images in the repository must carry pixel data only, no embedded metadata.

Screenshots copied through some file services pick up provenance, EXIF/XMP or
text chunks. Run ``python tools/strip_media_metadata.py <files>`` to clean them.
"""
import struct
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PNG_ALLOWED = {b"IHDR", b"PLTE", b"IDAT", b"IEND", b"tRNS", b"gAMA", b"cHRM", b"sRGB", b"iCCP",
               b"sBIT", b"pHYs", b"bKGD", b"acTL", b"fcTL", b"fdAT"}
SKIP = {".git", ".venv", "venv", "build", "dist", "node_modules"}


def _images():
    for p in sorted(ROOT.rglob("*")):
        if p.is_file() and not SKIP.intersection(p.relative_to(ROOT).parts) and \
                p.suffix.lower() in {".png", ".jpg", ".jpeg", ".gif"}:
            yield p


def _png_extra_chunks(b):
    i, extra = 8, []
    while i + 8 <= len(b):
        ln, t = struct.unpack(">I4s", b[i:i + 8])
        if t not in PNG_ALLOWED:
            extra.append(t.decode("latin1"))
        i += 12 + ln
    return extra


def _jpeg_extra_segments(b):
    i, extra = 2, []
    while i + 4 <= len(b) and b[i] == 0xFF:
        m = b[i + 1]
        if m in (0xDA, 0xD9):
            break
        ln = int.from_bytes(b[i + 2:i + 4], "big")
        if m == 0xFE or (0xE1 <= m <= 0xEF and m not in (0xE2, 0xEE)):
            extra.append(hex(m))
        i += 2 + ln
    return extra


def _gif_extra_blocks(b):
    flags, i, extra = b[10], 13, []
    if flags & 0x80:
        i += 3 * (2 ** ((flags & 7) + 1))
    while i < len(b) and b[i] != 0x3B:
        if b[i] == 0x21:
            label = b[i + 1]
            if label == 0xFE or (label == 0xFF and b[i + 3:i + 14] not in (b"NETSCAPE2.0", b"ANIMEXTS1.0")):
                extra.append(hex(label))
            i += 2
        elif b[i] == 0x2C:
            lf = b[i + 9]
            i += 10 + (3 * (2 ** ((lf & 7) + 1)) if lf & 0x80 else 0) + 1
        else:
            break
        while b[i]:
            i += 1 + b[i]
        i += 1
    return extra


@pytest.mark.parametrize("path", list(_images()), ids=lambda p: str(p.relative_to(ROOT)))
def test_image_has_no_embedded_metadata(path):
    b = path.read_bytes()
    if b[:8] == b"\x89PNG\r\n\x1a\n":
        extra = _png_extra_chunks(b)
    elif b[:2] == b"\xff\xd8":
        extra = _jpeg_extra_segments(b)
    elif b[:6] in (b"GIF87a", b"GIF89a"):
        extra = _gif_extra_blocks(b)
    else:
        extra = []
    assert not extra, f"{path.name} has metadata blocks {extra}; run tools/strip_media_metadata.py on it"
