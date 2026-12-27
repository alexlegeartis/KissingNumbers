#!/usr/bin/env python3
"""Construct four doubled E8 blocks and verify the full products by integer distances."""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
AXIS = 256
# Pairing a doubled lattice vector with these rows, dividing by four and
# reducing mod two gives the eight bits of its label, least significant first.
DUAL = np.array([
    [-3, -1, -1, -1, -1, -1, -1,  1],
    [-2, -2, -2,  0,  0,  0,  2,  0],
    [-2, -2,  0, -2,  2,  0,  0,  0],
    [-2,  0,  0, -2,  0,  0, -2, -2],
    [-4,  0,  0,  0,  0,  0,  0,  0],
    [-2, -2, -2,  0,  0,  0,  0, -2],
    [-2, -2,  0, -2,  0,  2,  0,  0],
    [-2,  0, -2,  0, -2,  2,  0,  0],
], dtype=np.int16)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def bit(x, y):
    return (x & y).bit_count() % 2


def weight(z):
    if z == AXIS:
        return 4
    return 2 - bit(z % 16, z // 16) if z else 0


def lattice(prefix, parity, remaining):
    if len(prefix) == 8:
        if sum(prefix) % 4 == 0:
            yield prefix
        return
    for v in range(parity - 4, 5, 2):
        if v*v <= remaining:
            yield from lattice(prefix + (v,), parity, remaining - v*v)


def alphabet():
    rows = [v for p in (0, 1) for v in lattice((), p, 16)]
    require(len(rows) == len(set(rows)) == 2401, 'short vector count')
    a = np.array(rows, dtype=np.int16)
    pairings = a @ DUAL.T
    require(not (pairings % 4).any(), 'nonintegral pairing')
    labels = ((pairings // 4) % 2) @ (1 << np.arange(8))
    groups = [a[labels == i] for i in range(256)]
    groups.append(2*a[(a*a).sum(axis=1) == 8])
    for i, g in enumerate(groups):
        size = {0: 1, 1: 2, 2: 16, 4: 240}[weight(i)]
        require(len(g) == size and ((g*g).sum(axis=1) == 8*weight(i)).all(),
                f'wrong multiplicity or norm in group {i}')
        require({tuple(-v) for v in g} == {tuple(v) for v in g}, f'antipodes in {i}')
    return groups


def distance_table(groups):
    # All local squared distances fit in [0,128]. Compute the exact minimum
    # for each pair of groups, including the case of two distinct lifts.
    v = np.concatenate(groups)
    n = (v*v).sum(axis=1, dtype=np.int16)
    dist = n[:, None] + n[None, :] - 2*(v @ v.T)
    cuts = np.cumsum([0] + [len(g) for g in groups])
    for i, (start, end) in enumerate(zip(cuts, cuts[1:])):
        block = dist[start:end, start:end].copy()
        np.fill_diagonal(block, 129)
        require(block.min() >= 32, f'two lifts too close in group {i}')
    m = np.minimum.reduceat(dist, cuts[:-1], axis=0)
    m = np.minimum.reduceat(m, cuts[:-1], axis=1)
    w = np.array(list(map(weight, range(256))))
    r = np.arange(256)
    require((m[:256, :256] >= 8*w[r[:, None] ^ r]).all(), 'residue distance bound')
    return m


def core():
    for i in range(4):
        yield tuple(AXIS if j == i else 0 for j in range(4))
    for i, j in combinations(range(4), 2):
        for t in range(1, 16):
            yield tuple(16*t if k in (i, j) else 0 for k in range(4))

    for i in range(4):
        triangle = [j for j in range(4) if j != i]
        for x in range(1, 16):
            for r in range(16):
                if bit(x, r):
                    continue
                for j, k in zip(triangle, triangle[1:] + triangle[:1]):
                    if not r and (i ^ 2) in (j, k):
                        continue
                    for s in range(16):
                        if bit(x, s) and not bit(s, r & -r):
                            row = [0]*4
                            row[i] = x + 16*r
                            row[j] = x + 16*s
                            row[k] = x + 16*(s ^ r)
                            yield tuple(row)

    for line in (HERE / 'orbits.txt').read_text().splitlines():
        a = tuple(bytes.fromhex(line))
        b = a[2:] + a[:2]
        require(len(a) == 4 and a < b and all(weight(z) == 1 for z in a),
                f'bad orbit {line}')
        yield a
        yield b


def tail(d):
    # Coefficients in a basis with Gram matrix [[8,4],[4,8]].
    dirs = [(1, 0)] if d == 33 else [(1, 0), (0, 1), (1, -1)]
    for x, y in dirs:
        for sign in (-1, 1):
            yield (0, 0, 0, 0, sign*2*x, sign*2*y)
    for line in (HERE / f'tail{d}.txt').read_text().splitlines():
        idx, hexword = line.split()
        a = tuple(bytes.fromhex(hexword))
        require(0 <= int(idx) < len(dirs) and sorted(map(weight, a)) == [0, 1, 1, 1],
                f'bad tail {line}')
        x, y = dirs[int(idx)]
        for sign in (-1, 1):
            yield a + (sign*x, sign*y)


def tail_norm(x, y):
    return 8*(x*x + x*y + y*y)


def check(rows, dist, groups, start=0):
    # The first 'start' products have already been verified in 32D.
    words = np.array(rows, dtype=np.int16)
    sizes = np.array([len(g) for g in groups], dtype=np.int64)
    norms = np.array([8*weight(i) for i in range(len(groups))])
    h = words[:, :4]
    t = words[:, 4:]
    has_tail = t.any()
    require((norms[h].sum(axis=1) + tail_norm(*t.T) == 32).all(), 'wrong norm')
    for lo in range(start, len(words), 128):
        hi = min(len(words), lo+128)
        d2 = sum(dist[h[lo:hi, k, None], h[None, :hi, k]] for k in range(4))
        if has_tail:
            d2 += tail_norm(*(t[lo:hi, None, :] - t[None, :hi, :]).transpose(2, 0, 1))
        d2[np.arange(hi-lo), np.arange(lo, hi)] = 129
        if d2.min() < 32:
            i, j = np.unravel_index(d2.argmin(), d2.shape)
            raise ValueError(f'products {lo+i} and {j} too close, distance squared {d2[i,j]}')
    return int(sizes[h].prod(axis=1).sum())


def export(path, d, rows, groups):
    with (path / f'd{d}.bin').open('xb') as f:
        for row in rows:
            blocks = [groups[z] for z in row[:4]]
            body = np.array(list(product(*blocks)), dtype=np.int8).reshape(-1, 32)
            if d > 32:
                extra = np.tile(np.array(row[4:][:d-32], dtype=np.int8), (len(body), 1))
                body = np.column_stack([body, extra])
            f.write(body.tobytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='also write flat signed-byte rows')
    args = parser.parse_args()
    groups = alphabet()
    dist = distance_table(groups)
    base = [a + (0, 0) for a in core()]
    types = Counter(tuple(sorted(map(weight, a[:4]))) for a in base)
    require(types == {(0, 0, 0, 4): 4, (0, 0, 2, 2): 90, (0, 1, 1, 2): 5520,
                      (1, 1, 1, 1): 2704}, 'core product counts')
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
    results = []
    for d, old in [(32, 353024), (33, 375804), (34, 404284)]:
        rows = base if d == 32 else base + list(tail(d))
        n = check(rows, dist, groups, 0 if d == 32 else len(base))
        poles = {32: 0, 33: 2, 34: 6}[d]
        results.append(dict(dimension=d, comparison=old, lower_bound=n, gain=n-old,
                            tail_words=(len(rows)-len(base)-poles)//2, poles=poles))
        if args.export:
            export(args.export, d, rows, groups)
        print(f'{d}D  {n:,} points  {len(rows):,} products  norm^2 32  min distance^2 >= 32')
    require(results == json.loads((HERE / 'claims.json').read_text()), 'claims ledger')
    print('PASS  All products and all pairs of distinct lifts verified.')


if __name__ == '__main__':
    main()
