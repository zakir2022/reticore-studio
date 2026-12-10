#!/usr/bin/env python3
# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Remove embedded metadata (C2PA, EXIF, XMP, text chunks, comments) from PNG, JPEG, GIF, WebP and MP4/MOV files.

Pixel data is not touched for images. Videos are remuxed with ffmpeg (stream copy, no re-encode).
Usage: python tools/strip_media_metadata.py FILE [FILE ...]   (files are rewritten in place)
"""
import os, shutil, struct, subprocess, sys, tempfile

PNG_KEEP = {b'IHDR', b'PLTE', b'IDAT', b'IEND', b'tRNS', b'gAMA', b'cHRM', b'sRGB', b'iCCP', b'sBIT', b'pHYs', b'bKGD',
            b'acTL', b'fcTL', b'fdAT'}


def strip_png(b):
    out = [b[:8]]; i = 8
    while i + 8 <= len(b):
        ln, t = struct.unpack('>I4s', b[i:i + 8]); end = i + 12 + ln
        if t in PNG_KEEP:
            out.append(b[i:end])
        i = end
        if t == b'IEND':
            break
    return b''.join(out)


def strip_jpeg(b):
    out = [b[:2]]; i = 2
    while i < len(b):
        if b[i] != 0xFF:
            raise ValueError('bad JPEG marker')
        m = b[i + 1]
        if m == 0xFF:
            i += 1; continue
        if m == 0xDA or m == 0xD9:
            out.append(b[i:]); break
        if 0xD0 <= m <= 0xD7 or m == 0x01:
            out.append(b[i:i + 2]); i += 2; continue
        ln = int.from_bytes(b[i + 2:i + 4], 'big'); seg = b[i:i + 2 + ln]
        keep = True
        if m == 0xFE or 0xE1 <= m <= 0xEF and m not in (0xE2, 0xEE):
            keep = False  # COM, EXIF/XMP (APP1), APP3..APP13, APP15 (incl. APP11 JUMBF/C2PA)
        if m == 0xE2 and not seg[4:16].startswith(b'ICC_PROFILE'):
            keep = False  # APP2 that is not an ICC profile (e.g. MPF)
        if keep:
            out.append(seg)
        i += 2 + ln
    return b''.join(out)


def _gif_sub_blocks(b, i):
    while True:
        n = b[i]; i += 1 + n
        if n == 0:
            return i


def strip_gif(b):
    flags = b[10]; i = 13
    if flags & 0x80:
        i += 3 * (2 ** ((flags & 7) + 1))
    out = [b[:i]]
    while i < len(b):
        c = b[i]
        if c == 0x3B:
            out.append(b[i:i + 1]); break
        if c == 0x21:
            label = b[i + 1]; start = i
            end = _gif_sub_blocks(b, i + 2)
            if label == 0xFF:
                app = b[i + 3:i + 3 + 11]
                if app in (b'NETSCAPE2.0', b'ANIMEXTS1.0'):
                    out.append(b[start:end])
            elif label in (0xF9, 0x01):  # graphic control, plain text
                out.append(b[start:end])
            # 0xFE comment dropped
            i = end; continue
        if c == 0x2C:
            start = i; lf = b[i + 9]; i += 10
            if lf & 0x80:
                i += 3 * (2 ** ((lf & 7) + 1))
            i += 1  # LZW min code size
            i = _gif_sub_blocks(b, i)
            out.append(b[start:i]); continue
        raise ValueError('bad GIF block %r at %d' % (c, i))
    return b''.join(out)


def strip_webp(b):
    out = []; i = 12
    while i + 8 <= len(b):
        t = b[i:i + 4]; ln = struct.unpack('<I', b[i + 4:i + 8])[0]; end = i + 8 + ln + (ln & 1)
        if t not in (b'EXIF', b'XMP ', b'C2PA'):
            out.append(b[i:end])
        i = end
    body = b'WEBP' + b''.join(out)
    return b'RIFF' + struct.pack('<I', len(body)) + body


def strip_video(path):
    fd, tmp = tempfile.mkstemp(suffix=os.path.splitext(path)[1]); os.close(fd)
    subprocess.run(['ffmpeg', '-v', 'error', '-y', '-i', path, '-map', '0', '-c', 'copy', '-map_metadata', '-1',
                    '-map_chapters', '-1', '-fflags', '+bitexact', '-flags:v', '+bitexact', '-flags:a', '+bitexact',
                    '-movflags', '+faststart', tmp], check=True)
    return tmp


def main(paths):
    for p in paths:
        ext = os.path.splitext(p)[1].lower()
        if ext in ('.mp4', '.mov', '.m4v', '.webm', '.mkv'):
            tmp = strip_video(p); shutil.copyfile(tmp, p); os.remove(tmp); print('stripped', p); continue
        b = open(p, 'rb').read()
        if b[:8] == b'\x89PNG\r\n\x1a\n':
            nb = strip_png(b)
        elif b[:2] == b'\xff\xd8':
            nb = strip_jpeg(b)
        elif b[:6] in (b'GIF87a', b'GIF89a'):
            nb = strip_gif(b)
        elif b[:4] == b'RIFF' and b[8:12] == b'WEBP':
            nb = strip_webp(b)
        else:
            print('skip', p); continue
        if nb != b:
            with open(p, 'wb') as f:
                f.write(nb)
            print('stripped', p)


if __name__ == '__main__':
    main(sys.argv[1:])
