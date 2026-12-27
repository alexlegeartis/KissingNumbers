#!/usr/bin/env python3
"""Check independent orientations of signed heavy vectors in dimension 32."""
import argparse
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
SPLIT = HERE.parents[1] / 'verifications/improved/dim32-e8-split-triangles'
split = run_path(str(SPLIT / 'verify.py'))
forms, block = split['forms'], split['block']
weight, require = block['weight'], block['require']
COUNTS = [302, 202, 226, 326]


def construct():
    groups = block['alphabet']()
    table = split['Orientations'](groups)
    words = forms['frame']() + [tuple(bytes.fromhex(line)) for line in
                               (HERE / 'extra.txt').read_text(encoding='ascii').splitlines()]
    require(len(words) == len(set(words)) == 3409 and all(
        len(row) == 4 and all(weight(a) == 1 for a in row) for row in words), 'four-root words')
    data = np.array(words, dtype=np.uint8)
    base = list(split['base_products']())
    moves, counts = [], [0]*4
    for options in forms['choices']():
        if len(options) == 1:
            base.extend(options[0])
            continue
        i, h, bad = table.forbidden(options, data)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        require(not (a & b), 'no allowed orientation')
        free = 255 ^ (a | b)
        counts[i] += free.bit_count()
        moves.append((i, table.rays[h], options, a, free))
    require(counts == COUNTS and len(moves) == 1680 and len(base) == 574, 'orientation counts')
    return groups, base, words, moves


def rank(numbers):
    basis = {}
    for value in numbers:
        z = int(value)
        while z:
            p = z.bit_length()
            if p not in basis:
                basis[p] = z
                break
            z ^= basis[p]
    return len(basis)


def check_family(groups, base, words, moves):
    w = np.array([weight(i) for i in range(len(groups))])
    fixed = split['check'](groups, base + words, w)
    require(fixed == 109264, 'fixed layer size')

    # Check every full product of every option against the base and against
    # every other option. Only the two directions of one comparison can clash.
    m = block['distance_table'](groups)
    rows = [row for _, _, options, _, _ in moves for option in options for row in option]
    require(len(rows) == len(set(rows)) == 10080, 'distinct edges')
    x = np.array(base + rows)
    require((w[x].sum(axis=1) == 4).all(), 'edge norms')
    for lo in range(len(base), len(x), 128):
        hi = min(len(x), lo+128)
        d = sum(m[x[lo:hi, k, None], x[None, :hi, k]] for k in range(4))
        a, b = np.nonzero(d < 32)
        a += lo
        use = a != b
        u, v = a[use] - len(base), b[use] - len(base)
        require(((u//6 == v//6) & (u//3 != v//3)).all(), 'clashing independent options')
    for h, g in enumerate(groups):
        if weight(h) == 2:
            dots = g @ g.T
            np.fill_diagonal(dots, 0)
            require(dots.max() == 0, 'heavy lifts')
    total = fixed + len(moves)*16*3*4
    require(total == 431824, 'population')
    print(f'PASS  {total:,} points, norm squared 32, minimum distance squared at least 32')


def symmetries(groups, base, words, moves):
    require(rank(int.from_bytes(bytes(row), 'little') for row in base[4:] + words) == 32,
            'quotient span')
    roots = np.vstack([v for i, v in enumerate(groups) if weight(i) == 1])
    adjacency = roots @ roots.T != 0
    reached = adjacency[0].copy()
    while True:
        new = adjacency[reached].any(axis=0)
        if np.array_equal(new, reached):
            break
        reached = new
    require(reached.all(), 'connected root graph')

    # Multiplicity of the heavy label in the three-block layer.
    count = np.zeros((4, 256), dtype=int)
    for row in base[94:]:
        i = next(i for i, a in enumerate(row) if weight(a) == 2)
        count[i, row[i]] += 64
    for i, _, options, _, _ in moves:
        count[i, options[0][0][i]] += 192
    for a in range(1, 256):
        if weight(a) == 2:
            expected = 0 if a % 16 == 0 else 512 if a < 16 else 768
            require((count[:, a] == expected).all(), 'heavy multiplicity')

    hist = np.array([np.bincount(column % 16, minlength=16) for column in np.array(words).T])
    require(len(set(map(tuple, np.sort(hist, axis=1)))) == 4, 'distinguish the blocks')
    unique = [x for x in range(1, 16) if (hist == hist[:, x, None]).all(axis=0).sum() == 1]
    require(rank(unique) == 4, 'low labels fixed pointwise')

    classes = asymmetric = 1
    for k in COUNTS:
        n = 1 << k
        classes *= n*(n+1)//2
        asymmetric *= n*(n-1)//2
    require(classes > 2**2108 and asymmetric > 2**2107, 'class counts')
    print(f'PASS  {sum(COUNTS):,} independent antipodal choices, {COUNTS} by position')
    print('PASS  More than 2^2107 noncongruent sets with trivial symmetry group')


def selections(moves, asymmetric):
    bits = (HERE / 'switches.txt').read_text(encoding='ascii').strip()
    require(len(bits) == sum(COUNTS) and set(bits) == set('01'), 'switches')
    stream = iter(map(int, bits))
    for i, rays, options, a, free in moves:
        for j, p in enumerate(rays):
            if (free >> j) & 1:
                side = next(stream)
                if asymmetric:
                    yield i, [p], options[side]
                    yield i, [-p], options[1-side]
                    continue
            else:
                side = (a >> j) & 1
            yield i, [p, -p], options[side]
    require(next(stream, None) is None, 'unused switches')


def coordinates(groups, base, words, moves, asymmetric=False):
    def expand(row, position=-1, lifts=None):
        factors = [lifts if i == position else groups[z] for i, z in enumerate(row)]
        return np.array(list(product(*factors)), dtype=np.int8).reshape(-1, 32)

    batches = [expand(row) for row in base]
    for i, lifts, option in selections(moves, asymmetric):
        batches.extend(expand(row, i, lifts) for row in option)
    batches.extend(expand(row) for row in words)
    result = np.vstack(batches)
    require(result.shape == (431824, 32), 'coordinate size')
    return result


def compare(points):
    groups = block['alphabet']()
    old = forms['frame']() + split['extras']()
    triples, _, _ = split['triangles'](groups, np.array(old, dtype=np.uint8))
    rows = list(split['base_products']()) + triples + old
    known = set(map(bytes, points))
    common = 0
    for row in rows:
        batch = np.array(list(product(*(groups[z] for z in row))), dtype=np.int8).reshape(-1, 32)
        common += sum(bytes(p) in known for p in batch)
    require(common == 431824-20552, 'intersection with the registered configuration')
    print(f'PASS  {common:,} points in common with the registered configuration')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write both examples to a new directory')
    args = parser.parse_args()
    data = construct()
    check_family(*data)
    symmetries(*data)
    points = coordinates(*data)
    compare(points)
    if args.export:
        args.export.mkdir(parents=True)
        points.tofile(args.export / 'd32.bin')
        coordinates(*data, asymmetric=True).tofile(args.export / 'asymmetric.bin')


if __name__ == '__main__':
    main()
