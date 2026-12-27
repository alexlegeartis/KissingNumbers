#!/usr/bin/env python3
"""Prove a sharp completion bound for a subset of the 431,824 points in 32D."""
import argparse
from collections import Counter
from itertools import product
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from verify import (AXIS, HERE, base_products, block, check, extras, forms, require,
                    shell, triangles, weight)


def representatives(group):
    return [v for v in group if tuple(v) < tuple(-v)]


def reconstruct():
    groups = block['alphabet']()
    labels = np.array([i for i in range(256) if weight(i) == 1])
    heavy = np.array([i for i in range(256) if weight(i) == 2])
    rays = np.array([groups[0][0]] +
                    [v for i in np.r_[labels, heavy] for v in representatives(groups[i])])
    label = np.r_[0, labels, np.repeat(heavy, 8)]
    require(len(rays) == 1201 and len(labels) == 120, 'short ray counts')
    words = forms['frame']() + extras()
    triples, _, _ = triangles(groups, np.array(words, dtype=np.uint8))
    rows = list(base_products()) + triples + words
    w = np.array([weight(i) if i <= AXIS else 2 for i in range(len(groups))])
    require(check(groups, rows, w) == 431824, 'starting configuration')
    return groups, label, rays, rows, triples, words


def double_pair(row):
    return sorted(Counter(row).values()) == [2, 2]


def anchors(groups, rays, label, triples):
    # Split each product with heavy label (x,r), r != 0, by heavy ray.
    # Preserve the product order of verify.py and the lift order within a factor.
    index = {tuple(v): i for i, v in enumerate(rays)}
    root_id = {z: i for i, z in enumerate(label[1:121], 1)}
    edges = []
    for row in triples:
        i = next(i for i, z in enumerate(row) if z > AXIS or weight(z) == 2)
        if row[i] < 16:
            continue
        for v in representatives(groups[row[i]]):
            r = index[tuple(v)]
            require(label[r] // 16 and label[r] % 16, 'heavy label')
            edges.append(tuple(r if k == i else root_id[z] if z else 0
                               for k, z in enumerate(row)))
    require(len(edges) == len(set(edges)) == 40320, 'number of heavy edges')
    ids = np.loadtxt(HERE / 'anchors.txt', dtype=int)
    require(ids.shape == (4930,) and len(set(ids)) == 4930 and
            0 <= ids.min() <= ids.max() < len(edges), 'anchor indices')
    return np.array(edges)[ids]


def short_blocks(groups, rays, label, kept, dot):
    # Pair products contain the complete factors of every label (0,s).
    flat = [groups[s] for s in range(16, 256, 16)]
    best = (rays @ np.vstack(flat).T).reshape(len(rays), 15, 16).max(axis=2)
    h, r = best[121:], best[1:121]
    require(((h[:, None, :] + h[None, :, :]).max(axis=2) > 16).all(),
            'unblocked pair of heavy blocks')
    allowed = (h[:, None, :] + r[None, :, :]).max(axis=2) <= 16
    require(np.array_equal(allowed, label[121:, None] % 16 == label[None, 1:121] % 16),
            'heavy and light blocks must share x')
    # For r=0, exclude unequal root labels by retained products on the same support.
    for i, l in product(range(4), repeat=2):
        if i == l:
            continue
        j, k = sorted({0, 1, 2, 3} - {i, l})
        support = kept[(kept[:, i] > 120) & (kept[:, l] == 0)]
        for x in range(1, 16):
            p = np.flatnonzero(label == x)
            a = 1 + np.flatnonzero(label[1:121] % 16 == x)
            u = support[label[support[:, i]] % 16 != x]
            score = (dot[p[:, None, None, None], u[:, i]] +
                     dot[a[None, :, None, None], u[:, j]] +
                     dot[a[None, None, :, None], u[:, k]])
            require((score.max(axis=3)[:, ~np.eye(8, dtype=bool)] > 16).all(),
                    'unequal pair in a zero-shift triangle')
    # Roots in a fixed x class are an orthogonal basis up to sign.
    for x in range(1, 16):
        a = 1 + np.flatnonzero(label[1:121] % 16 == x)
        require(np.array_equal(dot[np.ix_(a, a)], 8*np.eye(8)), 'root basis')


def uncovered_words(kept, fixed, label, dot):
    # Sign orbits of four-root points which avoid every anchor.
    roots = np.arange(1, 121)
    weights = np.array(list(map(weight, label)))
    rows = shell['root_candidates'](dot, weights, roots, list(map(tuple, kept)))
    rows = rows.astype(np.int16)
    root_id = {z: i for i, z in enumerate(label[1:121], 1)}
    fixed = np.array([[root_id[z] for z in v] for v in fixed], dtype=np.int16)
    # A conflict with another four-root word requires some identical label.
    for j in range(4):
        rows = rows[rows[:, j].argsort()]
        cuts = np.searchsorted(rows[:, j], np.arange(1, 122))
        alive = np.ones(len(rows), dtype=bool)
        for z in roots:
            start, end = cuts[z-1:z+1]
            v = fixed[fixed[:, j] == z]
            x = rows[start:end]
            score = sum(dot[x[:, k, None], v[None, :, k]] for k in range(4))
            alive[start:end] = ~(score > 16).any(axis=1)
        rows = rows[alive]
    return label[rows]


def check_letters(groups, words):
    # For a repeated letter a, orient the eight rays p so that p.a is positive.
    # The table below checks the inner products used in the counting argument.
    partners = {}
    kinds = Counter()
    bit = block['bit']
    for row in words.tolist():
        counts = Counter(row)
        kind = tuple(sorted(counts.values()))
        kinds[kind] += 1
        for a, copies in counts.items():
            if copies < 2:
                continue
            x, s = a % 16, a // 16
            partners.setdefault(a, set())
            for b in counts.keys() - {a}:
                require(not bit(x, b // 16), 'partner has wrong high bits')
                if copies == 2:
                    require(not bit(b % 16, s), 'nonorthogonal double pair')
                partners[a].add(b)
    require(kinds == {(2, 2): 5990, (1, 3): 3334, (4,): 16}, 'four-root classification')
    for a, labels in partners.items():
        v = groups[a][0]
        p = np.array(representatives(groups[a % 16]))
        p *= np.sign(p @ v)[:, None]
        require((p @ v == 4).all(), 'orientation on the eight rays')
        b = np.array([groups[z][0] for z in labels], dtype=np.int16).reshape(-1, 8)
        d = b @ p.T
        require(np.isin(d, [-8, 0, 8]).all() and ((d != 0).sum(axis=1) == 2).all(),
                'each partner uses two rays')
        for col in d.T:
            u = b[col != 0] * np.sign(col[col != 0])[:, None]
            require(np.isin(u @ v, [0, 4]).all(), 'partner sign')
            same = u[u @ v == 0]
            require((same @ same.T >= 4).all(), 'partners orthogonal to a')


def charge_bound():
    # A directed edge i -> j uses heavy position i and omits j. A loop
    # here denotes an absent edge. Units are eighths of one point.
    best = 0
    for target in product(range(4), repeat=4):
        arrows = [(i, j) for i, j in enumerate(target) if i != j]
        occupied = {tuple(sorted(e)) for e in arrows}
        isolated = set(range(4)) - {z for e in arrows for z in e}
        for mask in range(16):
            single = {i for i in range(4) if mask >> i & 1}
            if not single <= isolated:
                continue
            available = [(i, j) for i in range(4) for j in range(i+1, 4)
                         if (i, j) not in occupied]
            if len(single) >= 2:
                available = [(i, j) for i, j in available if i not in single and j not in single]
            units = 4*len(arrows) + 2*len(available) + 4*len(single)
            if not arrows and not single:
                units += 1  # possible all-equal word
            best = max(best, units)
    require(best == 24, 'local charge bound')
    return 120*8*16*best//8


def complete(data):
    groups, label, rays, rows, triples, words = data
    fixed = [row for row in words if not double_pair(row)]
    kept = anchors(groups, rays, label, triples)
    require(len(fixed) == 2449 and len(set(fixed)) == len(fixed), 'fixed four-root words')
    require(set(base_products()) <= set(rows), 'axes and pairs')
    shell['long_blocks'](groups[:AXIS+1], groups[AXIS])
    dot = abs(rays @ rays.T)
    short_blocks(groups, rays, label, kept, dot)
    remaining = uncovered_words(kept, fixed, label, dot)
    check_letters(groups, remaining)
    coupled = charge_bound()
    other = 4*15*7*16*48
    fixed_base = 4*240 + 90*256 + len(fixed)*16
    frozen = fixed_base + len(kept)*8
    bound = fixed_base + other + coupled
    require((frozen, other, coupled, bound) == (102624, 322560, 46080, 431824), 'ledger')
    print(f'PASS  {len(remaining):,} possible four-root words, coupled bound {coupled:,}')
    print(f'PASS  {frozen:,} fixed points, at most {bound-frozen:,} more, optimum {bound:,}')
    return kept


def export_fixed(data, kept, path):
    """Write zero-based indices into the coordinate order of verify.py --export."""
    groups, _, rays, rows, triples, words = data
    # In a product the rightmost factor changes fastest. Grouping by absolute
    # ray contains both signs, also when a heavy factor was split by verify.py.
    ray_id = {tuple(s*v): i for i, v in enumerate(rays) for s in (-1, 1)}
    wanted = set(map(tuple, kept))
    fixed = np.zeros(431824, dtype=bool)
    begin = len(list(base_products()))
    end = begin + len(triples)
    offset = 0
    for i, row in enumerate(rows):
        shape = [len(groups[z]) for z in row]
        size = int(np.prod(shape))
        section = fixed[offset:offset+size]
        if i < begin or (i >= end and not double_pair(words[i-end])):
            section[:] = True
        elif i < end:
            j = next(k for k, z in enumerate(row) if z > AXIS or weight(z) == 2)
            ids = [ray_id[tuple(groups[z][0])] for z in row]
            for t, v in enumerate(groups[row[j]]):
                ids[j] = ray_id[tuple(v)]
                if tuple(ids) in wanted:
                    np.moveaxis(section.reshape(shape), j, 0)[t] = True
        offset += size
    require(offset == len(fixed) and fixed.sum() == 102624, 'fixed point indices')
    with path.open('x', encoding='ascii') as f:
        np.savetxt(f, np.flatnonzero(fixed), fmt='%d')


def write_input(data, f):
    groups, _, rays, rows, _, _ = data
    long = np.array([v for p in (0, 1) for v in shell['long_vectors']((), p, 32)],
                    dtype=np.int16)
    norms = (long*long).sum(axis=1)
    more = [representatives(long[norms == n]) for n in (24, 32)]
    require([len(g) for g in more] == [3360, 8760], 'long ray counts')
    np.array([len(groups), len(rows)], dtype=np.int32).tofile(f)
    for group in groups:
        np.array([len(group)], dtype=np.int32).tofile(f)
        group.astype(np.int8).tofile(f)
    np.vstack([rays, *more]).astype(np.int8).tofile(f)
    np.array(rows, dtype=np.int32).tofile(f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exchanges', type=int, choices=range(1, 25), metavar='1..24',
                        help='also search unrestricted individual deletions on this shell')
    parser.add_argument('--export-fixed', type=Path,
                        help='write the 102,624 fixed row indices to a new text file')
    args = parser.parse_args()
    data = reconstruct()
    kept = complete(data)
    if args.export_fixed:
        export_fixed(data, kept, args.export_fixed)
    if args.exchanges:
        with TemporaryDirectory() as tmp:
            binary = Path(tmp) / 'exchanges'
            subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++17', '-fopenmp',
                            '-march=native', str(HERE / 'exchanges.cpp'), '-o', str(binary)],
                           check=True)
            with (Path(tmp) / 'input').open('w+b') as f:
                write_input(data, f)
                f.seek(0)
                env = dict(os.environ)
                env.setdefault('OMP_NUM_THREADS', '4')
                subprocess.run([str(binary), str(args.exchanges)], stdin=f, env=env, check=True)


if __name__ == '__main__':
    main()
