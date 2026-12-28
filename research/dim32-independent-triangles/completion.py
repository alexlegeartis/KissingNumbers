#!/usr/bin/env python3
"""Verify the completion bound on the norm-32 shell of four copies of L/2."""
import argparse
from collections import Counter
from itertools import combinations, permutations, product
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from verify import HERE, block, check_family, construct, require, split, weight


def shell_size():
    # Count signed vectors without any angular pruning. Track the coordinate
    # sum mod four and the exact sum of squares through 128.
    local = np.zeros(129, dtype=object)
    for parity in (0, 1):
        a = np.zeros((4, 129), dtype=object)
        a[0, 0] = 1
        for _ in range(8):
            b = np.zeros_like(a)
            for x in range(-10-parity, 12, 2):
                b[:, x*x:] += np.roll(a, x, axis=0)[:, :129-x*x]
            a = b
        local += a[0]
    pair = np.convolve(local, local)[:129]
    total = np.convolve(pair, pair)[128]
    require(total == 5202169910043264960, 'shell size')
    return total


def local_vectors(groups):
    # A candidate block is u/2. The axial points on pairs of coordinates
    # impose |u_i| + |u_j| <= 8. Check the other axial points afterwards.
    rows = []

    def visit(prefix, largest, budget):
        if len(prefix) == 8:
            if sum(prefix) % 4 == 0 and prefix <= tuple(-x for x in prefix):
                rows.append(prefix)
            return
        values = range(prefix[0] % 2 - 8, 9, 2) if prefix else range(-8, 9)
        for x in values:
            if abs(x)+largest <= 8 and x*x <= budget:
                visit(prefix+(x,), max(largest, abs(x)), budget-x*x)

    visit((), 0, 128)
    u = np.array(rows, dtype=np.int16)
    axis = groups[block['AXIS']]
    u = np.vstack([v[(v @ axis.T).max(axis=1) <= 32] for v in np.array_split(u, 64)])
    norm = (u*u).sum(axis=1)
    require((norm % 8 == 0).all(), 'norm units')
    n = norm//8
    require(np.bincount(n).tolist() ==
            [1, 120, 1080, 3360, 8760, 15120, 30240, 34560, 1080], 'block counts')
    flat = np.vstack([groups[t] for t in range(16, 256, 16)])
    score = (u @ flat.T).reshape(len(u), 15, 16).max(axis=2)
    require((score % 4 == 0).all(), 'pair score')
    return u, n, score//4


def rays_and_anchors(groups, base, words, moves):
    table = split['Orientations'](groups)
    roots = [x + 16*s for x in range(1, 16) for s in range(16) if block['bit'](x, s)]
    rays = np.array([groups[0][0]] + [groups[z][0] for z in roots] +
                    [r for h in table.rays for r in table.rays[h]])
    labels = np.r_[0, roots, np.repeat(list(table.rays), 8)]
    ids = {tuple(p): j for j, p in enumerate(rays)}
    root_id = {z: j for j, z in enumerate([0] + roots)}
    require(len(ids) == len(rays) == 1201, 'short rays')

    def encode(row, i, p):
        return tuple(ids[tuple(p)] if j == i else root_id[z] for j, z in enumerate(row))

    chosen = np.loadtxt(HERE / 'anchors.txt', dtype=int)
    require(chosen.shape == (4393,) and 0 <= chosen[0] and chosen[-1] < 44160
            and (np.diff(chosen) > 0).all(), 'anchor indices')
    use = set(chosen)
    fixed, adaptive = [], []
    offset = 0
    for i, lifts, options, a, free in moves:
        for j, p in enumerate(lifts):
            selected = [k for k in range(3) if offset+k in use]
            if (free >> j) & 1:
                if selected:
                    require(len(selected) == 3, 'partial adaptive triangle')
                    adaptive.append([[encode(row, i, p) for row in option] for option in options])
            else:
                rows = options[(a >> j) & 1]
                fixed.extend(encode(rows[k], i, p) for k in selected)
            offset += 3
    require(offset == 40320 and len(fixed) == 3408 and len(adaptive) == 82, 'distinct-root anchors')
    # The complete heavy factor has 16 lifts in its original alphabet order.
    # Record actual row indices for the selected pairs in the exported files.
    indices = list(range(24000))
    for t, row in enumerate(base[94:]):
        i = next(k for k, z in enumerate(row) if weight(z) == 2)
        h = row[i]
        require(h < 16, 'equal-root shift')
        offsets = np.arange(24000+64*t, 24000+64*(t+1)).reshape([len(groups[z]) for z in row])
        for p in table.rays[h]:
            if offset in use:
                fixed.append(encode(row, i, p))
                mask = (groups[h] == p).all(axis=1) | (groups[h] == -p).all(axis=1)
                indices.extend(np.moveaxis(offsets, i, 0)[mask].ravel())
            offset += 1
    for k in chosen[chosen < 40320]:
        indices.extend(range(54720 + 8*k, 54720 + 8*(k+1)))
    four = []
    for t, row in enumerate(words):
        if len(set(row)) == 4:
            four.append([root_id[z] for z in row])
            indices.extend(range(377280 + 16*t, 377280 + 16*(t+1)))
        else:
            require(sorted(Counter(row).values()) == [2, 2], 'unfixed four-root words')
    require(offset == 44160 and len(fixed) == 4147 and len(four) == 2449, 'fixed products')
    require(len(set(indices)) == len(indices) == 98328 and max(indices) < 431824, 'fixed points')
    return rays, labels, np.array(fixed), np.array(adaptive), np.array(four), sorted(indices)


def patterns(u, n, flat, rays, labels):
    # The pair constraint depends only on 15 scores. Use every distinct
    # profile, including the zero profile, to test feasible pairs of lengths.
    profiles = [np.unique(flat[n == i], axis=0) for i in range(9)]
    possible = np.empty((9, 9), dtype=bool)
    for i, a in enumerate(profiles):
        for j, b in enumerate(profiles[:i+1]):
            possible[i, j] = possible[j, i] = ((a[:, None] + b).max(axis=2) <= 8).any()
    shapes = [s for s in product(range(9), repeat=4) if sum(s) == 16 and
              all(possible[a, b] for a, b in combinations(s, 2))]
    require({tuple(sorted(s)) for s in shapes if 0 in s} == {(0, 4, 4, 8)}, 'zero-block case')
    shapes = [s for s in shapes if 0 not in s]
    require(len(shapes) == 75 and all(3 <= sorted(s)[2] and sorted(s)[1] <= 5 for s in shapes),
            'four-block cases')

    # At (8,4,4,0), identify both heavy and root vectors in the original lattice.
    def key(v):
        return min(tuple(v), tuple(-v))

    index = {tuple(v): j for j, v in enumerate(u)}
    original = np.array([index[key(2*p)] for p in rays])
    require(set(original[121:]) == set(np.flatnonzero(n == 8)), 'heavy identification')
    other = n == 4
    other[original[1:121]] = False
    extra = np.unique(flat[other], axis=0)
    require(((profiles[8][:, None] + extra).max(axis=2) > 8).all(), 'non-root next to heavy')
    allowed = (flat[original[121:], None] + flat[original[None, 1:121]]).max(axis=2) <= 8
    require(np.array_equal(allowed, labels[121:, None] % 16 == labels[None, 1:121] % 16),
            'low label next to heavy')
    return np.array(shapes), original


def search(tmp, u, n, flat, rays, fixed, four, shapes):
    exe, source, answer = (tmp / name for name in ('cover', 'scores', 'result'))
    subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-march=native',
                    '-fopenmp', str(HERE / 'cover.cpp'), '-o', str(exe)], check=True)
    with source.open('wb') as f:
        np.array([len(fixed), len(four), len(shapes)], dtype=np.int32).tofile(f)
        for start in range(0, len(u), 2048):
            s = slice(start, start+2048)
            scores = abs(u[s] @ rays.T)
            require((scores % 4 == 0).all(), 'local score')
            np.c_[n[s], flat[s], scores//4].astype(np.uint8).tofile(f)
        for data in (fixed, four, shapes):
            data.astype(np.int32).tofile(f)
    subprocess.run([str(exe), str(source), str(answer)], check=True)
    return np.fromfile(answer, dtype=np.int32).reshape(-1, 4)


def survives(points, scores, products):
    # For an adaptive triangle both directions must block, possibly on
    # different edges. The sign of the heavy lift can match the candidate.
    adaptive = products.ndim == 4
    rows = products.reshape(-1, 4)
    keep = []
    for lo in range(0, len(points), 256):
        x = points[lo:lo+256]
        s = sum(scores[x[:, j, None], rows[None, :, j]] for j in range(4))
        if adaptive:
            s = s.reshape(len(x), -1, 2, 3).max(axis=3).min(axis=2)
        keep.append(x[s.max(axis=1) <= 8])
    return np.vstack(keep) if keep else points


def heavy_case(rays, labels, fixed, adaptive):
    # In the zero-shift case try every pair of *different* root labels.
    # An equal pair goes into the joint bound. Nonzero shifts use incidence counting.
    scores = abs(rays @ rays.T)//2
    roots = np.arange(1, 121)
    for x in range(1, 16):
        a = roots[labels[roots] % 16 == x]
        require(np.array_equal(scores[np.ix_(a, a)], 4*np.eye(8)), 'orthogonal root basis')
    remaining = []
    for i, empty in permutations(range(4), 2):
        j, k = sorted({0, 1, 2, 3} - {i, empty})
        rows = []
        for x in range(1, 16):
            light = roots[labels[roots] % 16 == x]
            for p in np.flatnonzero(labels == x):
                for a, b in permutations(light, 2):
                    row = [0]*4
                    row[i], row[j], row[k] = p, a, b
                    rows.append(row)
        require(len(rows) == 6720, 'heavy case count')
        same = fixed[(fixed[:, i] > 120) & (fixed[:, empty] == 0)]
        remaining.append(survives(np.array(rows), scores, same))
    left = survives(np.vstack(remaining), scores, fixed)
    require(not len(survives(left, scores, adaptive)), 'unequal pair in a zero-shift triangle')
    return 4*15*7*16*48


def four_case(result, original, rays, labels, adaptive):
    # The C++ scan has excluded all blocks outside the original lattice.
    # Identify its survivors before applying any adaptive constraints.
    root_id = {j: k for k, j in enumerate(original[1:121], 1)}
    require(result.shape == (4903, 4) and len(np.unique(result, axis=0)) == 4903
            and set(result.ravel()) <= set(root_id), 'four-block survivors')
    points = np.array([[root_id[j] for j in row] for row in result])
    points = survives(points, abs(rays @ rays.T)//2, adaptive)
    words = labels[points]
    kinds = Counter(tuple(sorted(Counter(row).values())) for row in words.tolist())
    require(kinds == {(2, 2): 4364, (1, 3): 24}, 'remaining four-root words')
    print(f'PASS  {len(result):,} root words, {len(words):,} after the adaptive triangles')
    return words


def charge_bound(groups, words):
    # Check the local hypotheses of the joint counting argument in
    # dim32-e8-split-triangles/optimality.md on this new set of words.
    partners = {}
    double = set()
    for row in words.tolist():
        m = Counter(row)
        require(sorted(m.values()) in ([2, 2], [1, 3], [4]), 'unexpected multiplicities')
        for a, copies in m.items():
            if copies < 2:
                continue
            for b in set(m) - {a}:
                partners.setdefault(a, set()).add(b)
                if copies == 2:
                    double.add((a, b))
    table = split['Orientations'](groups)
    for a in range(1, 256):
        if weight(a) != 1:
            continue
        v = groups[a][0]
        p = table.rays[a % 16]
        p = p*np.sign(p @ v)[:, None]
        require((p @ v == 4).all(), 'ray signs')
        letters = sorted(partners.get(a, set()))
        if not letters:
            continue
        b = np.array([groups[z][0] for z in letters])
        projection = b @ p.T
        require(np.isin(projection, [-8, 0, 8]).all() and
                ((projection != 0).sum(axis=1) == 2).all(), 'partner projections')
        require(all((a, z) not in double or groups[z][0] @ v == 0 for z in letters),
                'double-pair orthogonality')
        for column in projection.T:
            u = b[column != 0]*np.sign(column[column != 0])[:, None]
            require(np.isin(u @ v, [0, 4]).all(), 'partner signs')
            orth = u[u @ v == 0]
            require((orth @ orth.T >= 4).all(), 'partners on a common ray')

    # Units of 1/8. A self target denotes no arrow.
    best = 0
    for target in product(range(4), repeat=4):
        arrows = [(i, j) for i, j in enumerate(target) if i != j]
        occupied = {tuple(sorted(e)) for e in arrows}
        isolated = set(range(4)) - {v for e in arrows for v in e}
        for mask in range(16):
            singles = {i for i in range(4) if (mask >> i) & 1}
            if not singles <= isolated:
                continue
            edges = set(combinations(range(4), 2)) - occupied
            if len(singles) > 1:
                edges = {e for e in edges if singles.isdisjoint(e)}
            units = 4*len(arrows) + 2*len(edges) + 4*len(singles)
            best = max(best, units + int(not arrows and not singles))
    require(best == 24, 'charge at an index')
    return 120*8*16*best//8


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export-fixed', type=Path, help='write row indices to a new file')
    args = parser.parse_args()
    data = construct()
    check_family(*data)
    groups = data[0]
    rays, labels, fixed, adaptive, four, indices = rays_and_anchors(*data)
    u, n, flat = local_vectors(groups)
    shapes, original = patterns(u, n, flat, rays, labels)
    print(f'{shell_size():,} points on the refined shell, {len(u):,} local representatives')
    nonzero = heavy_case(rays, labels, fixed, adaptive)
    print(f'PASS  Zero-block case, scanning {len(shapes)} four-block patterns', flush=True)
    with TemporaryDirectory() as tmp:
        result = search(Path(tmp), u, n, flat, rays, fixed, four, shapes)
    remaining = four_case(result, original, rays, labels, adaptive)
    joint = charge_bound(groups, remaining)
    bound = 24000 + 16*len(four) + nonzero + joint
    require((nonzero, joint, bound) == (322560, 46080, 431824), 'completion bound')
    print(f'PASS  {len(indices):,} fixed points, at most {bound-len(indices):,} more, optimum {bound:,}')
    if args.export_fixed:
        with args.export_fixed.open('x', encoding='ascii') as f:
            f.writelines(f'{i}\n' for i in indices)


if __name__ == '__main__':
    main()
