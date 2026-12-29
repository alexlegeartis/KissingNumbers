"""Reconstruct the 36D code and verify all lift and product inequalities in integers."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "dim33-35-e8-packets"
packets = run_path(str(BASE / "verify.py"))
require = packets["require"]
WEIGHT = packets["WEIGHT"]
ROOTS = tuple(int(a) for a in np.flatnonzero(WEIGHT == 1))


def section(source, flip):
    """Move two of the four equal-pair triangles per root and retain compatible squares."""
    for row in packets["section"](source):
        if all(WEIGHT[a] == 1 for a in row):
            a, b, c, d = row
            if a == b:
                require(c == d and (a in flip) != (c in flip), "four-root coloring")
                if a in flip:
                    continue
        elif any(0 < z < 16 for z in row):
            i = next(i for i, z in enumerate(row) if 0 < z < 16)
            a = row[i ^ 1]
            require(a == row[i ^ 3] and row[i ^ 2] == 0 and a % 16 == row[i],
                    "equal-pair triangle")
            if i // 2 == (a in flip):
                row = tuple(row[i] if j == i else 0 if j == (i ^ 1) else a for j in range(4))
        yield row


def packet(code, orientations, flip):
    p, h, b = bytes.fromhex(code)
    if h >= 16:
        yield from packets["packet"](code, orientations)
        return
    require(p in (0, 3) and h > 0 and b % 16 != h and WEIGHT[b] == WEIGHT[b ^ h] == 1,
            "equal-pair packet")
    for a in ROOTS:
        if a % 16 == h:
            w = (0, a, b, a) if p == 0 else (a, b, a, 0)
            yield w[2:] + w[:2] if (a in flip) == (p == 3) else w


def lines():
    for i in range(1, 4):
        for j in range(i):
            for sign in (1, -1):
                yield tuple(2 * ((k == j) + sign * (k == i)) for k in range(4))


def frames():
    yield [tuple(4 * s * (k == i) for k in range(4)) for i in range(4) for s in (-1, 1)]
    for parity in (0, 1):
        yield [v for v in product((-2, 2), repeat=4) if v.count(-2) % 2 == parity]


def seed_lines(seed):
    """Complete one side by a linear map on low nibbles and its dual on high nibbles."""
    require(len(seed) == 12 and sum(map(len, seed)) == 468, "seed count")
    entries = [dict(packets=list(line), extra=[]) for line in seed]
    partners = (0, 1, 4, 5, 2, 3, 8, 9, 6, 7, 10, 11)

    def transform(label):
        x, r = label % 16, label // 16
        y = x ^ ((x >> 2) & 1) ^ (x >> 3)
        return y + 16 * (r ^ (12 * (r & 1)))

    for j, line in enumerate(seed):
        for text in line:
            p, h, b = bytes.fromhex(text)
            require(p == 3, "seed placement")
            twin = bytes((0, transform(h), transform(b))).hex()
            entries[partners[j]]["packets"].append(twin)
    return entries


def rebuild(entries, templates):
    """Replace all triples over three low nibbles by four copies of each template."""
    for entry in entries:
        entry["packets"] = [s for s in entry["packets"]
                            if bytes.fromhex(s)[1] % 16 not in (2, 13, 15)]
    require(sum(len(e["packets"]) for e in entries) == 768, "retained packets")
    for j, words in enumerate(templates):
        require(j < 2, "template lines")
        for code in words:
            w = tuple(bytes.fromhex(code))
            require(len(w) == 4 and w.count(0) == 1 and w.index(0) in (0, 2),
                    "template positions")
            require(w[1] % 16 == w[3] % 16 and w[1] % 16 in (2, 13, 15), "outer roots")
            for delta, first, second in [(0, 2, 4), (192, 8, 6)]:
                t = list(w)
                t[w.index(0) ^ 2] ^= delta
                entries[first+j]["extra"].append(bytes(t).hex())
                entries[second+j]["extra"].append(bytes(t[-1:] + t[:-1]).hex())
    return entries


def build(seed=False):
    source = json.loads((BASE / "section.json").read_text())
    data = json.loads((HERE / "d36.json").read_text())
    flip = set(bytes.fromhex(data["flip"]))
    require(len(flip) == 60 and flip <= set(ROOTS), "root coloring")
    rows = [w + (0,) * 4 for w in section(source, flip)]
    require(len(rows) == 4 + 90 + 5520 + 2960, "section size")
    counts = []
    entries = seed_lines(data["seed"])
    if not seed:
        entries = rebuild(entries, data["templates"])
    for u, entry in zip(lines(), entries, strict=True):
        words = [w for code in entry["packets"]
                 for w in packet(code, source["orientations"], flip)]
        require(len(words) == 8 * len(entry["packets"]), "packet size")
        for code in entry["extra"]:
            w = tuple(bytes.fromhex(code))
            require(w.count(0) == 1 and sorted(WEIGHT[list(w)]) == [0, 1, 1, 1], "extra triple")
            words.append(w)
        counts.append(len(words))
        for sign in (-1, 1):
            rows.append((0,) * 4 + tuple(2 * sign * x for x in u))
            rows.extend(w + tuple(sign * x for x in u) for w in words)
    for f, frame in enumerate(frames(), 1):
        for u in frame:
            for i in range(4):
                rows.append(tuple(16 * f if k == i else 0 for k in range(4)) + u)
    return rows, counts


def extend(rows, counts, groups, largest, lengths):
    """Check all new products and their exact maxima against the trimmed code."""
    data = json.loads((HERE / "d36.json").read_text())
    extra = []
    for j, (u, words) in enumerate(zip(lines(), data["add"], strict=True)):
        for text in words:
            w = tuple(bytes.fromhex(text))
            require(len(w) == 4 and sorted(WEIGHT[list(w)]) == [0, 1, 1, 1], "added word")
            extra.extend(w + tuple(s*x for x in u) for s in (-1, 1))
        counts[j] += len(words)
    require(len(extra) == 32 and len(data["trim"]) == 4, "trade size")
    gain = packets["check"](36, extra, largest, lengths)

    # Each edited row remains a subset of a previously checked product.
    # Extend the local maximum table on the old side of the comparison only.
    old = list(rows)
    columns = [largest]
    for text, indices in data["trim"].items():
        w = tuple(bytes.fromhex(text)) + (0,)*4
        j = old.index(w)
        i = w.index(205)
        require(sorted(WEIGHT[list(w[:4])]) == [0, 1, 1, 2], "trimmed triangle")
        keep = [int(x, 16) for x in indices]
        require(len(set(keep)) == len(keep) == 8, "eight heavy lifts")
        subset = groups[205][keep]
        columns.append(np.array([int((g @ subset.T).max()) for g in groups[:257]])[:, None])
        old[j] = w[:i] + (len(groups),) + w[i+1:]
        groups.append(subset)
        gain -= (16 - len(keep)) * 2 * 2
    table = np.hstack(columns)
    a, b = np.array(extra), np.array(old)
    dots = a[:, 4:] @ b[:, 4:].T
    for i in range(4):
        dots += table[a[:, i, None], b[:, i]]
    require(dots.max() <= 16 and gain == 128, "trade compatibility")
    return old + extra, gain


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write d36.bin as rows of 36 signed bytes")
    parser.add_argument("--seed", action="store_true", help="also check the 936-packet construction")
    args = parser.parse_args()
    rows, counts = build()
    groups = packets["E8"]["alphabet"]()
    largest, lengths = packets["products"](groups)
    packets["METRIC"][36] = np.eye(4, dtype=np.int32)
    n = packets["check"](36, rows, largest, lengths)
    require(n == 424640 + 16 * sum(counts) + 24 + 1536, "total size")
    if args.seed:
        initial, _ = build(seed=True)
        require(packets["check"](36, initial, largest, lengths) == 546008, "seed population")
        old, new = set(initial), set(rows)
        require(len(old - new) == 2 * 960 and len(new - old) == 2 * 1040, "word exchange")
        print("PASS  546,008 points before replacing 960 words by 1040")
    rows, gain = extend(rows, counts, groups, largest, lengths)
    n += gain
    previous = 538136
    claim = dict(dimension=36, comparison=previous, lower_bound=n, gain=n-previous,
                 triples=counts, products=len(rows))
    require([claim] == json.loads((HERE / "claims.json").read_text()), "population ledger")
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
        packets["E8"]["export"](args.export, 36, rows, groups)
        print("SHA-256", sha256((args.export / "d36.bin").read_bytes()).hexdigest())
    print(f"PASS  36D  {n:,} points  {len(rows):,} products  norm^2 32  maximum dot 16")


if __name__ == "__main__":
    main()
