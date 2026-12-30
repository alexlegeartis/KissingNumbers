"""Centered QR48 layers and the linked double circulant in 39 dimensions."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
QR = run_path(str(HERE.parent / "dim38-39-dodecad/verify.py"))
SPARSE = run_path(str(QR["PROJECTIVE"]))
require, project, inner = (QR[key] for key in ("require", "project", "inner"))
FIRST = (26, 14, 8, 27, 25, 4, 1, 3, 22, 5)
SECOND = (19, 20, 34, 16, 33, 10, 18, 23, 31, 12)
LINE = sorted(FIRST + SECOND)


def centered(d, code, lift):
    scale, frame = QR["FRAMES"][d]
    rows = []
    for i, axis in enumerate(frame):
        for s in (1, -1):
            center = (1 << i) ^ (15 if s < 0 else 0)
            for j in range(4, 12):
                m = center ^ (1 << j)
                rows.append((m, lift(m), tuple(s * t for t in axis)))
    # All eight shared marks use the same axis. Distance chooses its sign.
    for m in range(16):
        if m.bit_count() % 2 == 0:
            s = 1 if (m ^ 1).bit_count() == 1 else -1
            rows.append((m, lift(m), tuple(s * t for t in frame[0])))
    _, old = QR["dense"](d, code, lift)
    require(
        len(rows) == len(old)
        and {(m, b) for m, b, _ in rows} == {(m, b) for m, b, _ in old},
        "body set",
    )
    heads = Counter(h for _, _, h in rows)
    require(
        all(heads[h] == heads[tuple(-v for v in h)] for h in heads), "balanced heads"
    )
    for h in heads:
        values = sorted([scale] * 36 + list(map(abs, h)), reverse=True)
        require(
            inner(h, h) == 4 * scale**2
            and sum(values[:8]) ** 2 <= 80 * scale**2
            and (2 * sum(values[:2])) ** 2 <= 80 * scale**2,
            "norm or sparse interface",
        )
    distances = {}
    for (_, x, h), (_, y, g) in combinations(rows, 2):
        u = x ^ y
        if u not in distances:
            distances[u] = min((u ^ z).bit_count() for z in code)
        require(
            (36 - 2 * distances[u]) * scale**2 + inner(h, g) <= 20 * scale**2,
            "dense interface",
        )
    return scale, rows


def layer_word(x):
    """Multiply by 1+z+z^2+z^3+z^5 modulo z^10-1, then shift three bits."""
    y = (1 << 0) | (1 << 3) | (1 << 6)
    for i in (0, 1, 2, 3, 5):
        y ^= ((x << i) | (x >> (10 - i))) & 1023
    bits = sum(
        ((u >> i) & 1) << j
        for u, axis in ((x, FIRST), (y, SECOND))
        for i, j in enumerate(axis)
    )
    eps = [1 - 2 * ((y >> i) & 1) for i in (0, 3, 6)]
    frame = QR["FRAMES"][39][1]
    tail = tuple(sum(e * (a // 2) for e, a in zip(eps, col)) for col in zip(*frame))
    return project(bits, LINE), tail


def coset_distances(P, items):
    """All 256 cosets of the 20-position projection, represented by residual bits."""
    pivots = {}

    def reduce(x):
        for b in sorted(pivots, reverse=True):
            if x >> b & 1:
                x ^= pivots[b]
        return x

    for v in sorted(P):
        x = reduce(v)
        if x:
            pivots[x.bit_length() - 1] = x
    require(
        len(pivots) == 12 and len(P) == 4096 and all(not x.bit_count() % 2 for x in P),
        "even projection",
    )
    dist = {0: 0}
    for j in range(20):
        u = reduce(1 << j)
        for x, m in list(dist.items()):
            dist[x ^ u] = min(dist.get(x ^ u, 21), m + 1)
    require(len(dist) == 256, "quotient")
    shifts = {}
    for _, v, h in items:
        shifts.setdefault(h, set()).add(reduce(project(v, LINE)))
    good = []
    corners = list(product((-2, 2), repeat=3))
    for x in dist:
        nearest = {
            h: min(dist[x ^ y] for y in offsets) for h, offsets in shifts.items()
        }
        for t in corners:
            # At such a corner the squared norm is 32. The dense scale is 3.
            best = max(3 * (20 - 2 * m) + inner(t, h) for h, m in nearest.items())
            require(best > 0 and best**2 > 90 * 32, "corner witness")
        if min(nearest.values()) >= 3:
            require(set(nearest.values()) == {3}, "six tight directions")
            good.append(x)
    require(good == [reduce(200)], "only one allowed sign coset")
    require(
        all(w in P and w.bit_count() == 4 for w in (480, 4800, 480 ^ 4800)),
        "quartet partition",
    )


def linked(code, items, octads):
    require(len(set(LINE)) == 20 and min(LINE) >= 0 and max(LINE) < 36, "20 positions")
    require(max(len(set(o) & set(LINE)) for o in octads) == 6, "octad overlap")
    for i in (36, 37, 38):
        require(
            sum(
                i in o
                and len(set(o) & set(LINE)) == 6
                and len(set(o) & {36, 37, 38}) == 1
                for o in octads
            )
            == 48,
            "one free octad sign",
        )
    extra = [layer_word(x) for x in range(1024)]
    require(
        min((x ^ y).bit_count() for (x, _), (y, _) in combinations(extra, 2)) == 6,
        "internal distance",
    )
    P = {project(x, LINE) for x in code}
    coset_distances(P, items)
    # Translating by P permutes each projected code, with multiplicity two.
    nearest = Counter()
    for _, v, h in items:
        z = project(v, LINE) ^ 200
        w = Counter((z ^ x).bit_count() for x in P)
        require(min(w) >= 3, "projected distance")
        nearest[h] += 2 * w[3]
    require(sorted(nearest.values()) == [156] * 4 + [240] * 2, "nearest multiplicities")
    # t=(14-sqrt(170))/13 satisfies 0<t<3/40 and (14+2t)^2=10(20+3t^2).
    require(170 < 14**2 and 170 * 40**2 > (14 * 40 - 39) ** 2, "tail bound")
    require((6 * 40 + 9) ** 2 < 40 * 40**2, "sparse margin")
    for word, tail in extra:
        require((word ^ 200) in P and inner(tail, tail) == 27, "linked row")
        dots = {h: inner(tail, h) for h in nearest}
        require(set(dots.values()) == {-18, 18}, "cube diagonal")
        require(
            sum(n for h, n in nearest.items() if dots[h] == 18) == 552, "contact count"
        )
    return extra


def verify(folder):
    with (HERE / "claims.json").open() as file:
        ledger = json.load(file)
    require([r["dimension"] for r in ledger] == [38, 39], "dimensions")
    full = SPARSE["supports40"]()
    code, lift = QR["shorten"]()
    for r in ledger:
        d = r["dimension"]
        scale, items = centered(d, code, lift)
        order = LINE + sorted(set(range(d)) - set(LINE)) if d == 39 else list(range(d))
        octads = {
            tuple(sorted(order[j] for j in o)) for o in SPARSE["supports"](d, full)
        }
        count, pairs = SPARSE["check_sparse"](d, octads)
        extra = linked(code, items, octads) if d == 39 else []
        dense = len(code) * len(items)
        size = dense + 128 * count + 4 * pairs + len(extra)
        require(
            (dense, count, 4 * pairs, len(extra))
            == (r["dense"], r["octads"], r["roots"], r["added"]),
            "population",
        )
        require(
            size == r["lower_bound"] == r["comparison"] + r["gain"]
            and comb(size, 2) == r["pairs"],
            "ledger",
        )
        if folder is not None:
            QR["export"](folder, d, scale, code, items, octads)
            path = folder / f"d{d}.bin"
            with path.open("ab") as out:
                for word, tail in extra:
                    row = bytearray(d)
                    for i, j in enumerate(LINE):
                        row[j] = (-scale if word >> i & 1 else scale) % 256
                    row[36:] = bytes(x % 256 for x in tail)
                    out.write(row)
            require(
                path.stat().st_size == d * size
                and sha256(path.read_bytes()).hexdigest() == r["raw_int8_sha256"],
                "coordinate digest",
            )
        print(f"PASS {d}D  {size} points  {len(extra)} linked rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export", type=Path, help="Directory for raw signed-byte coordinates"
    )
    verify(parser.parse_args().export)
