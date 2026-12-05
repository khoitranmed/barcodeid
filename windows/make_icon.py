"""Draw windows/barcodeid.ico, the icon of the Windows package, from code (no image file, no third-party library).

A rounded square in #1D4E89 with a white capital B made of a stem and two bowls; 16, 32 and 48 px as 32-bit bitmaps,
256 px as PNG, every pixel anti-aliased from 4 x 4 samples. The output is the same bytes on every run.
    python make_icon.py [out.ico]      (default: barcodeid.ico next to this file)"""
from __future__ import annotations

import struct
import sys
import zlib
from pathlib import Path

SIZES = (16, 32, 48, 256)
BLUE = (0x1D, 0x4E, 0x89)
SAMPLES = 4
CORNER = 0.18          # corner radius of the square, as a fraction of its side

# The letter B in unit coordinates (0..1, y downwards): stroke width W, stem at X0, top/middle/bottom strokes.
W, X0, TOP, MID, BOT = 0.11, 0.30, 0.20, 0.50, 0.80
BOWLS = ((TOP, MID + W / 2, 0.66),     # upper bowl: top, bottom, right edge
         (MID - W / 2, BOT, 0.70))     # lower bowl, a little wider


def _in_square(x: float, y: float) -> bool:
    r = CORNER
    cx = min(max(x, r), 1 - r)
    cy = min(max(y, r), 1 - r)
    return (x - cx) ** 2 + (y - cy) ** 2 <= r * r


def _in_bowl(x: float, y: float, top: float, bottom: float, right: float, inset: float) -> bool:
    """The D shape of one bowl (inset 0) or its counter (inset W): a rectangle closed by a half disc."""
    radius = (bottom - top) / 2
    cx, cy = right - radius, (top + bottom) / 2
    t, b, left, rr = top + inset, bottom - inset, X0 + inset, radius - inset
    if rr <= 0 or not (t <= y <= b):
        return False
    return (left <= x <= cx) or (x > cx and (x - cx) ** 2 + (y - cy) ** 2 <= rr * rr)


def _in_letter(x: float, y: float) -> bool:
    return any(_in_bowl(x, y, t, b, r, 0) and not _in_bowl(x, y, t, b, r, W) for t, b, r in BOWLS)


def render(size: int) -> list[list[tuple[int, int, int, int]]]:
    """RGBA rows, top row first."""
    rows = []
    step = 1 / (size * SAMPLES)
    for py in range(size):
        row = []
        for px in range(size):
            square = letter = 0
            for sy in range(SAMPLES):
                y = (py * SAMPLES + sy + 0.5) * step
                for sx in range(SAMPLES):
                    x = (px * SAMPLES + sx + 0.5) * step
                    if _in_square(x, y):
                        square += 1
                        letter += _in_letter(x, y)
            n = SAMPLES * SAMPLES
            if square == 0:
                row.append((0, 0, 0, 0))
                continue
            f = letter / square            # share of white inside the square
            rgb = tuple(round(c + (255 - c) * f) for c in BLUE)
            row.append((*rgb, round(255 * square / n)))
        rows.append(row)
    return rows


def _png(rows) -> bytes:
    size = len(rows)
    raw = b"".join(b"\x00" + bytes(v for px in row for v in px) for row in rows)

    def chunk(kind: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data) & 0xFFFFFFFF)

    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", size, size, 8, 6, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def _bmp(rows) -> bytes:
    size = len(rows)
    header = struct.pack("<IiiHHIIiiII", 40, size, size * 2, 1, 32, 0, 0, 0, 0, 0, 0)
    pixels = b"".join(bytes((b, g, r, a)) for row in reversed(rows) for r, g, b, a in row)
    mask = b"\x00" * (((size + 31) // 32) * 4 * size)          # transparency comes from the alpha channel
    return header + pixels + mask


def icon_bytes() -> bytes:
    images = [(s, _png(render(s)) if s >= 256 else _bmp(render(s))) for s in SIZES]
    out = struct.pack("<HHH", 0, 1, len(images))
    offset = 6 + 16 * len(images)
    for s, data in images:
        out += struct.pack("<BBBBHHII", s % 256, s % 256, 0, 0, 1, 32, len(data), offset)
        offset += len(data)
    return out + b"".join(data for _, data in images)


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("barcodeid.ico")
    target.write_bytes(icon_bytes())
    print(f"{target}: {target.stat().st_size} bytes")
