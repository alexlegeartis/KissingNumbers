"""Rebuild the four E8 blocks, 12 packet lists and three orthogonal frames."""
import argparse
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "verifications" / "improved" / "dim33-35-e8-packets"
packets = run_path(str(BASE / "verify.py"))
require = packets["require"]


def lines():
    for i in range(1, 4):
        for j in range(i):
            for sign in (1, -1):
                yield tuple(2 * ((k == j) + sign * (k == i)) for k in range(4))


def frames():
    yield [tuple(4 * s * (k == i) for k in range(4)) for i in range(4) for s in (-1, 1)]
    for parity in (0, 1):
        yield [v for v in product((-2, 2), repeat=4) if v.count(-2) % 2 == parity]


def build():
    section = json.loads((BASE / "section.json").read_text())
    rows = [w + (0,) * 4 for w in packets["section"](section)]
    lists = json.loads((HERE / "d36.json").read_text())
    require(len(lists) == 12 and sum(map(len, lists)) == 808, "packet count")
    for u, entries in zip(lines(), lists):
        words = [w for code in entries for w in packets["packet"](code, section["orientations"])]
        require(len(words) == 8 * len(entries), "packet size")
        for s in (-1, 1):
            rows.append((0,) * 4 + tuple(2 * s * t for t in u))
            rows.extend(w + tuple(s * t for t in u) for w in words)
    # Two incomplete packets, one on each of two perpendicular lines.
    for u, words in [
        ((2, 0, 0, 2), [(61, 0, 173, 172), (109, 172, 253, 0)]),
        ((0, 2, 2, 0), [(61, 108, 109, 0), (173, 0, 253, 108)]),
    ]:
        for w in words:
            for tail in (u, tuple(-t for t in u)):
                rows.extend((w + tail, w[2:] + w[:2] + tail))
    for i, frame in enumerate(frames(), 1):
        for u in frame:
            for j in range(4):
                rows.append(tuple(16 * i if k == j else 0 for k in range(4)) + u)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="directory for d36.bin")
    args = parser.parse_args()
    groups = packets["E8"]["alphabet"]()
    largest, lengths = packets["products"](groups)
    rows = build()
    # Use the same exact product checker, now with four Euclidean tail entries.
    packets["METRIC"][36] = np.eye(4, dtype=np.int32)
    n = packets["check"](36, rows, largest, lengths)
    require(n == 428480 + 808 * 128 + 24 + 1536 + 128 == 533592, "population")
    print(f"PASS  36D  E8  {n:,} points  {len(rows):,} products  norm^2 32  dot <= 16")
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
        packets["E8"]["export"](args.export, 36, rows, groups)


if __name__ == "__main__":
    main()
