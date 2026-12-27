"""Reconstruct the three packet codes and check all products exactly."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
# Use only the local E8 alphabet and the byte exporter. No point files are inputs.
E8 = run_path(str(HERE.parent / "dim32-34-four-e8-blocks" / "verify.py"))
OLD = {33: 430530, 34: 432836, 35: 456472}
LINES = {
    33: [(1,)],
    34: [(1, 0), (0, 1), (1, -1)],
    35: [(2, 2, 0), (-2, 2, 0), (2, 0, 2), (-2, 0, 2), (0, 2, 2), (0, -2, 2)],
}
METRIC = {33: [[8]], 34: [[8, 4], [4, 8]], 35: np.eye(3, dtype=np.int32)}
WEIGHT = np.array([E8["weight"](i) for i in range(257)], dtype=np.int16)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ordered_pairs(x, mask):
    """Orient every pair among the eight light labels over x."""
    require(0 <= mask < 1 << 28, "orientation mask")
    labels = [x + 16*y for y in range(16) if (x & y).bit_count() % 2]
    for j, (a, b) in enumerate(combinations(labels, 2)):
        yield (a, b) if mask >> j & 1 else (b, a)


def triangles(choices):
    require(len(choices) == 15, "missing orientation")
    for x, mask in enumerate(choices, 1):
        for i in range(4):
            # For zero difference, the light entries are on the adjacent blocks.
            for s in range(16):
                if (x & s).bit_count() % 2:
                    v = [x + 16*s]*4
                    v[i], v[i ^ 2] = x, 0
                    yield tuple(v)
            triangle = [k for k in range(4) if k != i]
            for a, b in ordered_pairs(x, mask):
                for j, k in zip(triangle, triangle[1:] + triangle[:1]):
                    v = [0]*4
                    v[i], v[j], v[k] = x ^ a ^ b, b, a
                    yield tuple(v)


def doubled(words):
    for text in words:
        w = tuple(bytes.fromhex(text))
        require(sorted(map(int, WEIGHT[list(w)])) == [1]*4, "word type")
        yield w
        yield w[2:] + w[:2]


def section(data):
    rows = []
    for i in range(4):
        rows.append(tuple(256 if i == j else 0 for j in range(4)))
    for i, j in combinations(range(4), 2):
        for t in range(1, 16):
            rows.append(tuple(16*t if k in (i, j) else 0 for k in range(4)))
    rows.extend(w for w in triangles(data["orientations"]))
    require(len(rows) == 4 + 90 + 5520, "core size")
    four = list(doubled(data["four"]))
    rows.extend(w for w in four)
    require(len(four) == 3200, "four-root population")
    return rows


def packet(text, choices):
    """Expand a three-byte parameter into eight distinct product labels."""
    p, h, b = bytes.fromhex(text)
    x, r = h % 16, h >> 4
    require(p in (0, 3) and x and r and WEIGHT[h] == 2, "outer labels")
    require(WEIGHT[b] == 1 and b % 16 != x and WEIGHT[b ^ h] == 1, "middle label")
    for a, c in ordered_pairs(x, choices[x-1]):
        if a ^ c == 16*r:
            w = (0, a, b, c) if p == 0 else (a, b, c, 0)
            yield w
            yield w[2:] + w[:2]


def build(d):
    data = json.loads((HERE / "section.json").read_text())
    rows = [w + (0,)*(d-32) for w in section(data)]
    lines = json.loads((HERE / f"d{d}.json").read_text())
    require(len(lines) == len(LINES[d]), "line count")
    counts = []
    for u, line in zip(LINES[d], lines):
        words = [w for text in line for w in packet(text, data["orientations"])]
        require(len(words) == 8*len(line), "packet size")
        counts.append(len(line))
        for s in (-1, 1):
            rows.append((0, 0, 0, 0) + tuple(2*s*t for t in u))
            rows.extend(w + tuple(s*t for t in u) for w in words)
    return rows, counts


def products(groups):
    """Maximum scalar products, including zero and the special axial family."""
    lengths = np.array(list(map(len, groups)), dtype=np.int64)
    require(len(groups) == 257 and Counter(lengths) == {1: 1, 2: 120, 16: 135, 240: 1},
            "alphabet sizes")
    v = np.concatenate(groups).astype(np.int32)
    require(np.array_equal((v*v).sum(axis=1), np.repeat(8*WEIGHT, lengths)), "local norms")
    offsets = np.cumsum(lengths) - lengths
    gram = v @ v.T
    for i, (start, n) in enumerate(zip(offsets, lengths)):
        block = gram[start:start+n, start:start+n]
        require(np.all(block[np.triu_indices(n, 1)] <= 8*WEIGHT[i] - 16),
                f"two lifts too close in group {i}")
    largest = np.maximum.reduceat(gram, offsets, axis=0)
    return np.maximum.reduceat(largest, offsets, axis=1), lengths


def check(d, rows, largest, lengths):
    w = np.array(rows, dtype=np.int32)
    body = w[:, :4]
    tail = w[:, 4:]
    dual = tail @ np.array(METRIC[d], dtype=np.int32)
    norms = 8*WEIGHT[body].sum(axis=1) + (dual*tail).sum(axis=1)
    require(np.all(norms == 32), "row norm")
    require(np.array_equal(np.diag(largest), 8*WEIGHT), "local diagonal")
    for lo in range(0, len(w), 128):
        hi = min(lo + 128, len(w))
        gram = dual[lo:hi] @ tail[:hi].T
        for col in body.T:
            gram += largest[col[lo:hi, None], col[None, :hi]]
        gram[np.arange(hi-lo), np.arange(lo, hi)] = 0
        if gram.max() > 16:
            i, j = np.argwhere(gram > 16)[0]
            raise ValueError(f"products {i+lo} and {j} have inner product {gram[i, j]}")
    return int(lengths[body].prod(axis=1).sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write the signed-byte coordinate files")
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
    groups = E8["alphabet"]()
    largest, lengths = products(groups)
    claims = []
    for d, old in OLD.items():
        rows, counts = build(d)
        n = check(d, rows, largest, lengths)
        poles = 2*len(counts)
        require(n == 428480 + 128*sum(counts) + poles and n > old,
                f"inconsistent population in {d}D")
        claims.append(dict(dimension=d, comparison=old, lower_bound=n, gain=n-old,
                           packets=counts, poles=poles))
        if args.export:
            E8["export"](args.export, d, rows, groups)
        print(f"{d}D  {n:,} points  {len(rows):,} products  norm^2 32  maximum dot 16")
    require(claims == json.loads((HERE / "claims.json").read_text()), "population ledger")
    print("PASS  All products and lift pairs verified.")


if __name__ == "__main__":
    main()
