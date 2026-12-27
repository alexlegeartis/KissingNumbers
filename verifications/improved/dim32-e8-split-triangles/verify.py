#!/usr/bin/env python3
"""Verify a 32D configuration with separate triangle orientations on heavy antipodal pairs."""
import argparse
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'dim32-e8-alternating-forms'
forms = run_path(str(PREVIOUS / 'verify.py'))
block, shell = forms['block'], forms['saturation']
weight, require, AXIS = block['weight'], block['require'], block['AXIS']
ALL = 255


def extras():
    return [tuple(bytes.fromhex(line)) for line in
            (HERE / 'extra.txt').read_text(encoding='ascii').splitlines()]


def base_products():
    for i in range(4):
        yield tuple(AXIS if j == i else 0 for j in range(4))
    for j, k in combinations(range(4), 2):
        for s in range(1, 16):
            yield tuple(16*s if i in (j, k) else 0 for i in range(4))


class Orientations:
    def __init__(self, groups):
        # Only zero and root labels occur outside the heavy position.
        reps = np.array([g[0] for g in groups])
        self.light = abs(reps @ reps.T)
        self.rays, self.dots = {}, {}
        for h, g in enumerate(groups):
            if weight(h) == 2:
                v = np.array([r for r in g if tuple(r) < tuple(-r)])
                require(len(v) == 8, 'heavy antipodal pairs')
                self.rays[h] = v
                self.dots[h] = abs(reps @ v.T)

    def forbidden(self, options, roots):
        """For each orientation and four-root word, return the mask of blocked pairs."""
        data = np.array(options).reshape(6, 4)
        i = next(k for k, z in enumerate(options[0][0]) if weight(z) == 2)
        h = options[0][0][i]
        light = sum(self.light[data[:, k, None], roots[None, :, k]] for k in range(4) if k != i)
        light = light.reshape(2, 3, -1).max(axis=1)
        # A heavy lift contributes at most 8. All signs occur independently.
        side, j = np.nonzero(light > 8)
        bad = np.zeros_like(light, dtype=np.uint8)
        blocked = self.dots[h][roots[j, i]] + light[side, j, None] > 16
        bad[side, j] = np.packbits(blocked, axis=1, bitorder='little').ravel()
        return i, h, bad


def triangles(groups, roots):
    table = Orientations(groups)
    index = {}
    split = 0
    triples = []
    # Each slice uses one antipodal pair per heavy label. Keep the underlying
    # labels for checking coverage of individual heavy vectors on the shell.
    slices = [set(base_products()) for _ in range(8)]
    for options in forms['choices']():
        if len(options) == 1:
            triples.extend(options[0])
            for layer in slices:
                layer.update(options[0])
            continue
        i, h, bad = table.forbidden(options, roots)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        require(not (a & b), f'no orientation at {options[0]}')
        split += int(bool(a and b))
        # Keep a uniform orientation whenever possible. On a split, use
        # the default order on every pair on which it is allowed.
        reverse = ALL if a and not b else a
        for rows, mask in zip(options, (ALL ^ reverse, reverse)):
            if not mask:
                continue
            pairs = [p for p in range(8) if mask & (1 << p)]
            for p in pairs:
                slices[p].update(rows)
            label = h
            if mask != ALL:
                if (h, mask) not in index:
                    v = table.rays[h][pairs]
                    index[h, mask] = len(groups)
                    groups.append(np.concatenate([v, -v]))
                label = index[h, mask]
            triples.extend(row[:i] + (label,) + row[i+1:] for row in rows)
    require(len(triples) == 5520 + 3*split, 'triangle count')
    print(f'{split} of 1,680 comparisons require both orientations')
    return triples, slices, split


def check(groups, rows, w):
    # The local check tests distinct lifts within every factor, including
    # each partial heavy factor. Across products, the four minima add.
    minima = block['distance_table'](groups)
    for i, g in enumerate(groups):
        require(((g*g).sum(axis=1) == 8*w[i]).all(), 'local norm')
    a = np.array(rows, dtype=np.int16)
    require((w[a].sum(axis=1) == 4).all(), 'product norm')
    for lo in range(0, len(a), 128):
        hi = min(len(a), lo+128)
        d2 = sum(minima[a[lo:hi, k, None], a[None, :hi, k]] for k in range(4))
        d2[np.arange(hi-lo), np.arange(lo, hi)] = 129
        require(d2.min() >= 32, f'close products in batch beginning at {lo}')
    sizes = np.array(list(map(len, groups)), dtype=np.int64)
    return int(sizes[a].prod(axis=1).sum())


def saturation(groups, w, triples, slices, words):
    base = groups[:AXIS+1]
    require(all(tuple(AXIS if j == i else 0 for j in range(4)) in slices[0]
                for i in range(4)), 'axial products')
    n24, n32 = shell['long_blocks'](base, base[AXIS])
    roots = np.flatnonzero(w == 1)
    bounds = shell['local_bounds'](groups)
    for layer in slices:
        require(len(layer) == 5614, 'incomplete heavy slice')
        shell['heavy_blocks'](bounds[:AXIS+1, :AXIS+1], layer, w[:AXIS+1], roots)
    remain = shell['root_candidates'](bounds, w, roots, triples)
    for lo in range(0, len(remain), 256):
        x = remain[lo:lo+256]
        score = sum(bounds[x[:, j, None], words[None, :, j]] for j in range(4))
        require((score.max(axis=1) > 16).all(), 'uncovered four-root word')
    print(f'{len(roots)**4:,} four-root words, {len(remain):,} after the triangle test')
    n8 = sum(len(base[k]) for k in roots)
    n16 = sum(len(g) for k, g in enumerate(base) if w[k] == 2)
    total = 4*n32 + 12*n24*n8 + 6*n16**2 + 12*n16*n8**2 + n8**4
    require(total == 4858169280, 'shell size')
    print(f'PASS  No further point among the {total:,} vectors in this 32D lattice shell.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write d32.bin to this directory')
    args = parser.parse_args()
    frame = forms['frame']()
    extra = extras()
    roots = frame + extra
    require(len(set(roots)) == len(roots) and
            all(len(row) == 4 and all(weight(a) == 1 for a in row) for row in roots),
            'invalid or repeated four-root word')
    groups = block['alphabet']()
    words = np.array(roots, dtype=np.uint8)
    triples, slices, split = triangles(groups, words)
    w = np.array([weight(i) if i <= AXIS else 2 for i in range(len(groups))])
    rows = list(base_products()) + triples + roots
    n = check(groups, rows, w)
    claims = dict(dimension=32, comparison=430848, frame=len(frame), removed=0,
                  extras=len(extra), split=split, lower_bound=n, gain=n-430848)
    require(claims == json.loads((HERE / 'claims.json').read_text()), 'claims ledger')
    require(n == 377280 + 16*len(roots), 'layer counts')
    print(f'PASS  32D  {n:,} points  {len(rows):,} products  norm^2 32  min distance^2 >= 32')
    saturation(groups, w, triples, slices, words)
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
        block['export'](args.export, 32, rows, groups)


if __name__ == '__main__':
    main()
