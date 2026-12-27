#!/usr/bin/env python3
"""Verify the tournament construction in 32D and its two orthogonal extensions."""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
# Share only the local E8 alphabet, elementary arithmetic and row writer.
# The predecessor's word lists, bounds and extra-coordinate metric are unused.
block = run_path(str(HERE.parent / 'dim32-34-four-e8-blocks' / 'verify.py'))
AXIS, bit, weight = block['AXIS'], block['bit'], block['weight']
require = block['require']


def tournaments():
    """Each ordered pair around the square fixes one comparison in a tournament."""
    words = []
    order = set()
    counts = Counter()
    for line in (HERE / 'orbits.txt').read_text(encoding='ascii').splitlines():
        row = tuple(bytes.fromhex(line))
        mate = row[2:] + row[:2]
        require(len(row) == 4 and row < mate and all(weight(a) == 1 for a in row),
                f'invalid representative {line}')
        words.extend([row, mate])
        a, b, c, d = row
        if a % 16 != b % 16:
            a, b, c, d = d, a, b, c
        x, z = a % 16, c % 16
        require(x == b % 16 and z == d % 16 and x != z, f'frame pattern {line}')
        require(all(not bit(z, y // 16) for y in (a, b))
                and all(not bit(x, y // 16) for y in (c, d)), f'cross pair {line}')
        counts[a == b, c == d] += 1
        for i, j in ((a, b), (c, d)):
            if i != j:
                require((j, i) not in order, f'incompatible orientations at {line}')
                order.add((i, j))
    require(counts == {(True, True): 480, (False, False): 1120}, 'orbit split')
    require(len(order) == 372, 'forced comparisons')
    for x in range(1, 16):
        for s, t in combinations([y for y in range(16) if bit(x, y)], 2):
            a, b = x + 16*s, x + 16*t
            if (a, b) not in order and (b, a) not in order:
                r = s ^ t
                order.add((a, b) if bit(s, r & -r) else (b, a))
    require(len(order) == 420, 'tournament size')
    return words, sorted(order)


def core():
    roots, arrows = tournaments()
    for i in range(4):
        yield tuple(AXIS if j == i else 0 for j in range(4))
    for j, k in combinations(range(4), 2):
        for y in range(1, 16):
            yield tuple(16*y if t in (j, k) else 0 for t in range(4))

    for i in range(4):
        triangle = [j for j in range(4) if j != i]
        for j, k in zip(triangle, triangle[1:] + triangle[:1]):
            # A square arrow a -> b prescribes the reversed pair on every triangle.
            for a, b in arrows:
                word = [0]*4
                word[i] = a % 16 + 16*((a // 16) ^ (b // 16))
                word[j], word[k] = b, a
                yield tuple(word)
            if (i ^ 2) not in (j, k):
                for a in range(256):
                    if weight(a) == 1:
                        word = [0]*4
                        word[i], word[j], word[k] = a % 16, a, a
                        yield tuple(word)
    yield from roots


def extension(d):
    # The last two coefficients use orthogonal vectors of squared norm eight.
    for index in range(d - 32):
        s = 1 << index
        for sign in (-1, 1):
            t = (sign, 0) if index == 0 else (0, sign)
            yield (0, 0, 0, 0, 2*t[0], 2*t[1])
            for i in range(4):
                for x in range(1, 16):
                    if bit(x, s):
                        word = [0]*4
                        word[i], word[i ^ 2] = x, x + 16*s
                        yield tuple(word) + t
    if d == 34:
        for i in range(4):
            for t in product((-1, 1), repeat=2):
                yield tuple(4 if j == i else 0 for j in range(4)) + t


def check(rows, start, minima, sizes):
    """Check all product pairs except the already established 32D section."""
    a = np.array(rows, dtype=np.int16)
    h, t = a[:, :4], a[:, 4:]
    norms = np.array([8*weight(i) for i in range(len(sizes))])
    require((norms[h].sum(axis=1) + 8*(t*t).sum(axis=1) == 32).all(), 'product norm')
    for lo in range(start, len(a), 128):
        hi = min(len(a), lo + 128)
        d2 = sum(minima[h[lo:hi, k, None], h[None, :hi, k]] for k in range(4))
        for k in range(2):
            if t[:hi, k].any():
                d2 += 8*(t[lo:hi, k, None] - t[None, :hi, k])**2
        d2[np.arange(hi-lo), np.arange(lo, hi)] = 129
        if d2.min() < 32:
            i, j = np.unravel_index(d2.argmin(), d2.shape)
            raise ValueError(f'products {lo+i} and {j} too close, squared distance {d2[i,j]}')
    return int(sizes[h].prod(axis=1).sum())


def main():
    from saturation import check_shell

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write flat signed-byte rows')
    args = parser.parse_args()
    groups = block['alphabet']()
    minima = block['distance_table'](groups)
    sizes = np.array(list(map(len, groups)), dtype=np.int64)
    body = [v + (0, 0) for v in core()]
    types = Counter(tuple(sorted(map(weight, row[:4]))) for row in body)
    require(types == {(0, 0, 0, 4): 4, (0, 0, 2, 2): 90, (0, 1, 1, 2): 5520,
                      (1, 1, 1, 1): 3200}, 'product counts')
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
    records = []
    for d, old in [(32, 420544), (33, 423042), (34, 426054)]:
        rows = body + list(extension(d))
        require(all(not any(row[4:][d-32:]) for row in rows), 'unused coordinate')
        n = check(rows, 0 if d == 32 else len(body), minima, sizes)
        if d == 32:
            base = n
        records.append(dict(dimension=d, comparison=old, lower_bound=n, gain=n-old, extra=n-base))
        if args.export:
            block['export'](args.export, d, rows, groups)
        print(f'{d}D  {n:,} points  {len(rows):,} products  norm^2 32  min distance^2 >= 32')
    require(records == json.loads((HERE / 'claims.json').read_text()), 'claims ledger')
    print('PASS  All lift sets, products and extra coordinates verified.')
    check_shell(groups, {row[:4] for row in body}, np.array(list(map(weight, range(len(groups))))), AXIS)


if __name__ == '__main__':
    main()
