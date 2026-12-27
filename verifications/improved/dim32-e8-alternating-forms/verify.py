#!/usr/bin/env python3
"""Build a 32D kissing configuration from two alternating forms and position-dependent triangles."""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
SQUARE = HERE.parent / 'dim32-34-e8-tournaments'
tournament = run_path(str(SQUARE / 'verify.py'))
block = tournament['block']
bit, weight, require = block['bit'], block['weight'], block['require']
saturation = run_path(str(SQUARE / 'saturation.py'))
WEIGHTS = np.array(list(map(weight, range(256))), dtype=np.uint8)


def linear(columns):
    values = [0]
    for column in columns:
        values += [v ^ column for v in values]
    return values


M = linear((8, 4, 2, 1))
N = linear((12, 8, 1, 3))


def edges(x, z):
    """Orient the four edges on the plane x.s=1, z.s=0."""
    k = next(y for y in range(1, 16) if x != y and not bit(M[x], y) and not bit(N[x], y))
    q = next(y for y in range(1, 16) if not bit(M[x], y) and bit(N[x], y))
    plane = [s for s in range(16) if bit(x, s) and not bit(z, s)]
    omit = {0, M[x], N[x], M[x] ^ N[x]}
    arrows = [(s, t) for s, t in product(plane, repeat=2)
              if (s ^ t) not in omit and bit(k, s) == bit(q, s ^ t)]
    require(len(arrows) == 4 and {a for a, _ in arrows} == {b for _, b in arrows} == set(plane)
            and all((b, a) not in arrows for a, b in arrows), 'directed cycle')
    return [(x + 16*s, x + 16*t) for s, t in arrows]


def equal_pairs(x, z):
    return [(x + 16*s,)*2 for s in range(16) if bit(x, s) and not bit(z, s)]


def representative(a, b, c, d, shift):
    return (d, a, b, c) if shift else (a, b, c, d)


def frame():
    for form in (M, N, [m ^ n for m, n in zip(M, N)]):
        require(len(set(form)) == 16 and all(not bit(x, form[x]) for x in range(16)),
                'nondegenerate alternating form')
    equal, cycles = [], []
    for x, z in combinations(range(1, 16), 2):
        shift = bit(N[x], z)
        if bit(M[x], z):
            cycles.extend(representative(a, b, c, d, shift)
                          for (a, b), (c, d) in product(edges(x, z), edges(z, x)))
        elif not shift:
            equal.extend(representative(a, b, c, d, p)
                         for (a, b), (c, d), p in product(equal_pairs(x, z), equal_pairs(z, x), (0, 1)))
    require((len(equal), len(cycles)) == (480, 60*16), 'frame counts')
    rows = equal + cycles
    return rows + [row[2:] + row[:2] for row in rows]


def extras():
    lines = (HERE / 'extra.txt').read_text(encoding='ascii').splitlines()
    rows = [tuple(bytes.fromhex(line)) for line in lines]
    require(len(rows) == 468, 'extra word count')
    return rows


def choices():
    """Each option is a list of products to use together."""
    for i in range(4):
        others = [j for j in range(4) if j != i]
        for x in range(1, 16):
            labels = [x + 16*s for s in range(16) if bit(x, s)]
            for a in labels:
                row = [a]*4
                row[i], row[i ^ 2] = x, 0
                yield [[tuple(row)]]
            for a, b in combinations(labels, 2):
                h = x ^ a ^ b
                # Put the default order first. The earlier label on a triangle
                # has a zero in the least significant differing bit.
                if a & ((a ^ b) & -(a ^ b)):
                    a, b = b, a
                options = []
                for u, v in ((a, b), (b, a)):
                    triple = []
                    for j, k in zip(others, others[1:] + others[:1]):
                        row = [0]*4
                        row[i], row[j], row[k] = h, u, v
                        triple.append(tuple(row))
                    options.append(triple)
                yield options


def conflicts(words, roots):
    return sum(WEIGHTS[words[:, j, None] ^ roots[None, :, j]] for j in range(4)) < 4


def triangles(roots):
    """Choose one compatible orientation at each heavy position for each pair."""
    root_array = np.array(roots, dtype=np.uint8)
    forced = 0
    for options in choices():
        if len(options) == 1:
            yield from options[0]
            continue
        data = np.array(options, dtype=np.uint8).reshape(6, 4)
        bad = conflicts(data, root_array).reshape(2, -1).any(axis=1)
        require(not bad.all(), f'no compatible orientation for {options[0]}')
        forced += int(bad.any())
        yield from options[int(bad[0])]
    require(forced == 1631, 'forced comparisons')
    print(f'{forced:,} of 1,680 comparisons fixed by the four-root words')


def construction():
    for i in range(4):
        yield tuple(block['AXIS'] if j == i else 0 for j in range(4))
    for j, k in combinations(range(4), 2):
        for s in range(1, 16):
            yield tuple(16*s if i in (j, k) else 0 for i in range(4))
    roots = frame() + extras()
    require(len(set(roots)) == len(roots) and
            all(len(row) == 4 and all(weight(a) == 1 for a in row) for row in roots),
            'invalid or repeated four-root word')
    yield from triangles(roots)
    yield from roots


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write d32.bin to this directory')
    args = parser.parse_args()
    body = list(construction())
    types = Counter(tuple(sorted(map(weight, row))) for row in body)
    require(types == {(0, 0, 0, 4): 4, (0, 0, 2, 2): 90, (0, 1, 1, 2): 5520,
                      (1, 1, 1, 1): 3348}, 'product counts')
    groups = block['alphabet']()
    minima = block['distance_table'](groups)
    sizes = np.array(list(map(len, groups)), dtype=np.int64)
    rows = [row + (0, 0) for row in body]
    n = tournament['check'](rows, 0, minima, sizes)
    claims = dict(dimension=32, comparison=428480, equal_pairs=480, cycles=60, extras=468,
                  lower_bound=n, gain=n-428480)
    require(claims == json.loads((HERE / 'claims.json').read_text()), 'claims ledger')
    print(f'PASS  32D  {n:,} points  {len(body):,} products  norm^2 32  min distance^2 >= 32')
    saturation['check_shell'](groups, set(body), np.array(list(map(weight, range(len(groups))))),
                              block['AXIS'], populations=(41541, 3348))
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
        block['export'](args.export, 32, rows, groups)


if __name__ == '__main__':
    main()
