#!/usr/bin/env python3
"""Rebuild the four-root graph with separate choices on the eight antipodal pairs."""
import argparse
from pathlib import Path
from runpy import run_path

import numpy as np

from verify import PREVIOUS, Orientations, block, extras, forms, require, shell, weight


def candidates():
    groups = block['alphabet']()
    table = Orientations(groups)
    base = np.array(forms['frame'](), dtype=np.uint8)
    fixed, free = [], []
    for options in forms['choices']():
        if len(options) == 1:
            fixed.extend(options[0])
            continue
        _, _, bad = table.forbidden(options, base)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        require((a, b) in ((0, 0), (0, 255), (255, 0)), 'partial frame constraint')
        if a or b:
            fixed.extend(options[int(bool(a))])
        else:
            free.append(options)
    require((len(fixed), len(free)) == (3360, 720), 'fixed triangle count')
    w = np.array(list(map(weight, range(len(groups)))))
    bounds = shell['local_bounds'](groups)
    words = shell['root_candidates'](bounds, w, np.flatnonzero(w == 1), fixed)
    require(len(words) == 268800, 'triangle filter')
    words = words.astype(np.uint8)
    for i in range(0, len(base), 64):
        words = words[~forms['conflicts'](base[i:i+64], words).any(axis=0)]
    require(len(words) == 40800, 'frame filter')
    # A single word can only use a comparison if no pair loses both options.
    masks = np.array([table.forbidden(options, words)[2] for options in free])
    keep = ~(masks[:, 0] & masks[:, 1]).any(axis=0)
    return words[keep], masks[:, :, keep]


def graph(words, masks):
    size = len(words)
    adjacent = np.empty((size, size), dtype=bool)
    for i in range(0, size, 128):
        adjacent[i:i+128] = forms['conflicts'](words[i:i+128], words)
    # Opposite requests conflict precisely on their common antipodal pairs.
    for a, b in masks:
        left, right = np.flatnonzero(a), np.flatnonzero(b)
        x, y = np.nonzero(a[left, None] & b[None, right])
        adjacent[left[x], right[y]] = True
        adjacent[right[y], left[x]] = True
    np.fill_diagonal(adjacent, False)
    return adjacent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='save words, edges and selected indices as NPZ')
    parser.add_argument('--check-exchanges', action='store_true',
                        help='test exchanges removing at most seven selected words')
    args = parser.parse_args()
    words, masks = candidates()
    require(len(words) == 15120, 'candidate count')
    adjacent = graph(words, masks)
    edges = int(adjacent.sum()) // 2
    require(edges == 2769960, 'edge count')
    lookup = {tuple(v): i for i, v in enumerate(words)}
    chosen = np.array([lookup[v] for v in extras()])
    require(len(set(chosen)) == len(chosen) and not adjacent[np.ix_(chosen, chosen)].any(),
            'invalid independent set')
    require(adjacent[chosen].any(axis=0).sum() == len(words)-len(chosen),
            'the independent set can be extended')
    print(f'PASS  {len(words):,} candidates, {edges:,} conflicts, {len(chosen)} selected')
    if args.check_exchanges:
        run_path(str(PREVIOUS / 'pool.py'))['check_exchanges'](adjacent, chosen)
    if args.export:
        pairs = np.column_stack(np.nonzero(np.triu(adjacent, 1))).astype(np.int32)
        with args.export.open('xb') as f:
            np.savez_compressed(f, words=words, edges=pairs, selected=chosen)


if __name__ == '__main__':
    main()
