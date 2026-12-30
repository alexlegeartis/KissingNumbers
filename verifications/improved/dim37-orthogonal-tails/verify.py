"""Reconstruct 37D and check all layers with integers in Z[sqrt(2)]."""

import argparse
import json
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MAIN = [
    0xFF,
    0xFFFF,
    0xFFFF00,
    0xFFFF0000,
    0x56A9,
    0x3535,
    0x1B1B,
    0x56782E,
    0x350035,
    0x1B001B,
    0x5678002E,
    0x35000035,
    0x1B00001B,
    0x6B4CCB2,
    0x3AA0003,
    0xCD2F074,
    0xA960A,
]
GOLAY = [
    0xFF,
    0xFFFF,
    0xFFFF00,
    0x56A9,
    0x3535,
    0x1B1B,
    0x56782E,
    0x350035,
    0x1B001B,
    0x6B47E,
    0x3AA03,
    0xC2274,
]
PERM = [
    4,
    6,
    3,
    27,
    30,
    28,
    10,
    34,
    8,
    1,
    33,
    7,
    25,
    32,
    31,
    9,
    18,
    23,
    22,
    16,
    20,
    14,
    15,
    21,
    35,
    5,
    26,
    11,
    29,
    24,
    2,
    0,
    12,
    17,
    36,
    19,
    13,
]
BODY = (1 << 32) - 1
BLOCKS = [255 << (8 * i) for i in range(4)]
SUPPORT = [BODY ^ m for m in BLOCKS]
LAYOUT = (((0, 1), (2, 3)), ((0, 2), (1, 4)), ((0, 3, 4), (1, 2)), ((1, 3), (2, 4)))
ZERO = (0,) * 5
STARS = [
    (9, [10, 11, 34, 35]),
    (12, [9, 29, 31, 34]),
    (13, [3, 11, 34, 36]),
    (17, [3, 4, 6, 34]),
    (21, [5, 6, 16, 34]),
    (22, [3, 5, 19, 34]),
    (23, [10, 12, 34, 36]),
    (25, [29, 31, 32, 34]),
    (29, [0, 5, 31, 34]),
    (30, [4, 6, 23, 34]),
    (34, [2, 4, 12, 21]),
    (34, [3, 8, 9, 29]),
    (34, [5, 13, 15, 16]),
    (34, [17, 25, 26, 30]),
    (34, [18, 20, 22, 23]),
]


def span(vectors):
    seen = {}
    words = [0]
    for v in vectors:
        while v:
            if v.bit_length() not in seen:
                seen[v.bit_length()] = v
                words.extend([x ^ v for x in words])
                break
            v ^= seen[v.bit_length()]
    return words


def axes(t):
    return [i for i in range(37) if t >> i & 1]


def mask(a):
    return sum(1 << j for j in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def leq(a, b, c):
    """a + b sqrt(2) <= c."""
    if b < 0:
        return a <= c or (a - c) ** 2 <= 2 * b * b
    return c >= a and 2 * b * b <= (c - a) ** 2


def lines(layout):
    for group in layout:
        if len(group) == 2:
            i, j = group
            for sign in (-1, 1):
                yield tuple(2 * ((k == i) + sign * (k == j)) for k in range(5)), ZERO
        else:
            assert group == (0, 3, 4)
            yield (2, 0, 0, 2, 0), ZERO
            for s in (1, -1):
                yield (0, 0, 0, 0, 2 * s), (1, 0, 0, -1, 0)


def banks():
    out = [(BODY, 0, MAIN, ZERO, ZERO)]
    for h, p in enumerate(SUPPORT):
        m = (1 << (8 * h)) - 1
        g = [(x & m) | ((x & ~m) << 8) for x in GOLAY]
        offsets = [
            (198144, 589827, 1289, 2565)[h] ^ (x << (8 if h == 0 else 0))
            for x in (0, 27, 46, 53)
        ]
        if h == 2:
            offsets.append(1348)
        for t, (a, b) in zip(offsets, lines(LAYOUT[h]), strict=True):
            for s in (-1, 1):
                out.append((p, t, g, tuple(s * x for x in a), tuple(s * x for x in b)))
    return out


def check_banks(bs):
    total = 0
    for i, (p, t, g, a, b) in enumerate(bs):
        assert not (t & ~p) and all(0 < u and not (u & ~p) for u in g)
        assert p.bit_count() + dot(a, a) + 2 * dot(b, b) == 32 and dot(a, b) == 0
        assert all(leq(abs(x), abs(y), 2) for x, y in zip(a, b))
        code = span(g)
        assert len(code) == 2 ** len(g) and min(v.bit_count() for v in code if v) >= 8
        total += len(code)
        for q, u, l, c, d in bs[:i]:
            both = p & q
            diff = (t ^ u) & both
            distance = min(
                (v ^ diff).bit_count() for v in span(z & both for z in g + l)
            )
            body = both.bit_count() - 2 * distance
            assert leq(dot(a, c) + 2 * dot(b, d), dot(a, d) + dot(b, c), 16 - body)
    assert total == 270336 and len(bs) == 35
    print("Dense", total, "groups", len(bs))


def allowed(t, bs, neg=None, center=None):
    """Weight-one leaves. A star has an extra weight one at its centre."""
    sel = axes(t >> 32)
    weights = [
        (1 + (center == 32 + j))
        * (-1 if neg is not None and neg >> (32 + j) & 1 else 1)
        for j in sel
    ]
    for p, _, _, a, b in bs:
        body = (t & p).bit_count() + int(center is not None and p >> center & 1)
        if neg is None:
            va = sum(abs(a[j]) * x for j, x in zip(sel, weights))
            vb = sum(abs(b[j]) * x for j, x in zip(sel, weights))
        else:
            va = sum(a[j] * x for j, x in zip(sel, weights))
            vb = sum(b[j] * x for j, x in zip(sel, weights))
        if not leq(va, vb, 8 - body):
            return False
    return True


def read_stock(bs):
    stock = list(map(int, (HERE / "supports.txt").read_text().split()))
    assert len(stock) == 2570 and stock == sorted(set(stock))
    assert sorted(PERM) == list(range(37))
    seed = run_path(str(HERE.parent / "dim37-38-qr-merge/supports37.py"))["supports"]
    old = {mask(i for i, j in enumerate(PERM) if v >> j & 1) for v in seed()}
    kept = {v for v in old if allowed(v, bs)}
    present = set(stock) & old
    assert (len(kept), len(present), sum(v >> 34 & 1 for v in stock)) == (
        2331,
        2243,
        275,
    )
    print(
        "Projective start, compatible, retained, inserted, uses of new axis",
        len(old),
        len(kept),
        len(present),
        len(stock) - len(present),
        sum(v >> 34 & 1 for v in stock),
    )
    occupied = set()
    for t in stock:
        assert 0 < t < 1 << 37 and t.bit_count() == 8 and allowed(t, bs)
        for five in combinations(axes(t), 5):
            assert five not in occupied
            occupied.add(five)
    return stock


def compatible(u, v):
    a, x = u
    b, y = v
    return 4 * (a == b) + 2 * (x >> b & 1) + 2 * (y >> a & 1) + (x & y).bit_count() <= 4


def signed(t):
    bits = axes(t)
    for flags in product((0, 1), repeat=len(bits)):
        yield sum(x << j for x, j in zip(flags, bits))


HALF = [0x1900016006, 0x19048000A8, 0x1924048040]


def check_supplements(bs, stock):
    result = HALF
    for t in result:
        assert t.bit_count() == 8 and t >> 32 == 25
        assert all((t & u).bit_count() <= 4 for u in result if u != t)
        assert sorted(s for s in signed(t >> 32) if allowed(t, bs, s << 32)) == [
            0,
            9,
            16,
            25,
        ]
        assert len(half_signs(t)) == 64
    assert len(set(result)) == 3
    assert len(result) == 3
    print("Half octads", list(map(hex, result)))
    assert all(max((t & u).bit_count() for u in stock) <= 4 for t in result)
    stars = [(i, mask(l)) for i, l in STARS]
    for a, x in stars:
        assert x.bit_count() == 4 and not (x >> a & 1)
        assert all(2 * (t >> a & 1) + (t & x).bit_count() <= 4 for t in stock + result)
        assert allowed(x | 1 << a, bs, center=a)
    assert all(compatible(p, q) for p, q in combinations(stars, 2))
    return result, stars


def half_signs(t):
    return [
        s
        for s in signed(t)
        if s.bit_count() % 2 == 0 and (s >> 32 & 1) == (s >> 35 & 1)
    ]


def emit(bs, stock, half, stars, tmp):
    import numpy as np

    tmp.mkdir(parents=True, exist_ok=True)
    # All rows are doubled. The sentinel +/-3 stands for +/-2 sqrt(2).
    width = 37

    def rows(p, signs, scale, extra=None):
        v = np.asarray(signs, dtype=np.uint64)[:, None]
        j = np.arange(width, dtype=np.uint64)
        signs = 1 - 2 * ((v >> j) & 1).astype(np.int8)
        weights = np.array(
            [scale * (1 + (i == extra)) * (p >> i & 1) for i in range(width)], np.int8
        )
        return signs * weights

    words = []
    for p, t, g, a, b in bs:
        z = rows(p, [x ^ t for x in span(g)], 2)
        assert all(not x * y and abs(y) <= 1 for x, y in zip(a, b))
        z[:, 32:] = [2 * x + 3 * y for x, y in zip(a, b)]
        words.append(z)
    for t in stock:
        words.append(rows(t, [x for x in signed(t) if x.bit_count() % 2 == 0], 4))
    shared = np.vstack(words)
    assert shared.shape == (599296, 37)
    forbidden = {1 << i | 1 << j for i, x in stars for j in axes(x)}
    roots = [1 << i | 1 << j for i, j in combinations(range(37), 2)]

    def root_part(supports):
        return np.vstack([rows(t, list(signed(t)), 8) for t in supports])

    additions = np.vstack(
        [
            rows(
                t,
                half_signs(t),
                4,
            )
            for t in half
        ]
    )
    center = np.vstack(
        [
            rows(
                x | 1 << i,
                [
                    s | b << i
                    for s in signed(x)
                    if s.bit_count() % 2 == 0
                    for b in (0, 1)
                ],
                4,
                i,
            )
            for i, x in stars
        ]
    )
    assert len(additions) == 192 and len(center) == 240 and len(forbidden) == 50
    # Common prefix, roots retained, half octads, stars, then roots replaced.
    common = np.vstack([shared, root_part(t for t in roots if t not in forbidden)])
    more = root_part(sorted(forbidden))
    variants = [
        ("d37.bin", 602192, [common, additions, center]),
        ("d37-roots.bin", 602152, [common, more, additions]),
        ("d37-full.bin", 601960, [common, more]),
    ]
    for name, n, parts in variants:
        data = np.vstack(parts)
        assert data.shape == (n, 37) and data.dtype == np.int8
        data.tofile(tmp / name)
        digest = sha256((tmp / name).read_bytes()).hexdigest()
        if name == "d37.bin":
            assert digest == claims()["raw_int8_sha256"]
        print(name, len(data), digest)


def claims():
    [r] = json.loads((HERE / "claims.json").read_text())
    return r


def verify(folder):
    bs = banks()
    check_banks(bs)
    stock = read_stock(bs)
    half, stars = check_supplements(bs, stock)
    missing = {1 << i | 1 << j for i, x in stars for j in axes(x)}
    dense = sum(1 << len(g) for _, _, g, _, _ in bs)
    partial = sum(len(half_signs(t)) for t in half)
    edges = comb(37, 2) - len(missing)
    total = dense + 128 * len(stock) + partial + 16 * len(stars) + 4 * edges
    r = claims()
    assert (
        r["dense"],
        r["full_supports"],
        r["partial_points"],
        r["star_banks"],
        r["root_edges"],
    ) == (dense, len(stock), partial, len(stars), edges)
    assert total == r["lower_bound"] == 602192 and total - r["comparison"] == r["gain"]
    assert r["pairs"] == comb(total, 2) and r["antipodes"] * 2 == total
    if folder is not None:
        emit(bs, stock, half, stars, folder)
    print("PASS 37D", total, "points")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export", type=Path, help="Directory for three signed byte files"
    )
    verify(parser.parse_args().export)
