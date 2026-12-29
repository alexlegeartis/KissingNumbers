#!/usr/bin/env python3
"""Check a sharp completion bound on the integer shell of squared norm 32."""
import argparse
from hashlib import sha256
from collections import Counter
from itertools import product
import os
from pathlib import Path
from runpy import run_path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / 'verifications' / 'improved' / 'dim31-35-e8-exchanges'
source = run_path(str(BASE / 'verify.py'))
split = source['SPLIT']
block = source['BLOCK']
weight, require = block['weight'], block['require']
ROOTS = [i for i in range(256) if weight(i) == 1]
# The last 12 complete heavy labels give 72 products of 256 points.
# On the other three labels keep only three products of four signed points.
PATCH = np.array([[248, 244, 0, 0], [305, 305, 0, 0], [308, 308, 0, 0]])
HEAVY = [i for i in range(256) if weight(i) == 2]


def lines(group):
    return [v for v in group if tuple(v) < tuple(-v)]


def certificate():
    groups = block['alphabet']()
    labels = np.r_[0, ROOTS, np.repeat(HEAVY, 8)]
    rays = np.array([groups[0][0]] +
                    [v for i in ROOTS + HEAVY for v in lines(groups[i])])
    index = {tuple(v): i for i, v in enumerate(rays)}
    require(len(index) == len(labels) == 1201, 'short lines')
    extra = source['labels']((BASE / 'd32.txt').read_text(encoding='ascii'), 4)
    words = split['forms']['frame']() + extra
    triples, _, _ = split['triangles'](groups, np.array(words, dtype=np.uint8))
    base = list(split['base_products']())
    rows = base + triples + words
    weights = np.array([weight(i) if i <= 256 else 2 for i in range(len(groups))])
    require(split['check'](groups, rows, weights) == 431840, 'starting code')
    fixed = [w for w in words if sorted(Counter(w).values()) != [2, 2]]
    require(len(fixed) == 2450 and len(base) == 94, 'fixed products')
    require(np.array_equal(labels[1:121], ROOTS), 'root numbering')
    # Within each part use the original order of triples, then the lift order.
    nonzero, zero = [], []
    rid = {z: i for i, z in enumerate(ROOTS, 1)}
    for row in triples:
        i = next(i for i, z in enumerate(row) if weights[z] == 2)
        for v in lines(groups[row[i]]):
            h = index[tuple(v)]
            bucket = nonzero if labels[h] // 16 else zero
            bucket.append(tuple(h if k == i else rid[z] if z else 0
                                for k, z in enumerate(row)))
    table = nonzero + zero
    require(len(nonzero) == 40320 and len(set(table)) == len(table) == 44160,
            'three-block products')
    ids = np.loadtxt(HERE / 'anchors.txt', dtype=int)
    require(len(ids) == 5052 and np.array_equal(ids, np.unique(ids)) and ids.min() >= 0 and
            ids.max() < len(table), 'anchor indices')
    for row in PATCH:
        i, j = np.flatnonzero(row)
        t = labels[row[i]]
        require(i < j and labels[row[j]] == t and t in (16, 32, 48) and
                tuple(labels[row]) in base, 'partial two-heavy product')
    require(len(np.unique(PATCH, axis=0)) == 3, 'partial product count')
    return groups, rays, labels, fixed, np.array(table)[ids]


def octuples():
    # The axial inequalities imply norm <= 16 and each entry in [-4,4].
    def generate(v, remaining):
        if len(v) == 8:
            if v <= tuple(-t for t in v):
                yield v
            return
        for t in range(-4, 5):
            if t*t <= remaining:
                yield from generate(v + (t,), remaining - t*t)
    return np.array(list(generate((), 16)), dtype=np.int16)


def tables(path, groups, rays, fixed, anchors):
    roots = np.arange(1, 121)
    rank = {label: i for i, label in enumerate(ROOTS)}
    v = octuples()
    support = np.abs(v @ rays[roots].T)
    ok = support.max(axis=1) <= 8
    v, support = v[ok], support[ok]
    require(len(v) == 73937, 'axial cells')
    n = (v*v).sum(axis=1)
    pair = np.column_stack([(v @ groups[16*x].T).max(axis=1) for x in range(1, 16)])
    pair[:, :3] = 0  # The omitted full products cannot be used for pruning.
    data = np.column_stack((n, pair, support))
    require(data.min() >= 0 and data.max() <= 16 and data.shape[1] == 136,
            'integer support table')
    with path.open('wb') as out:
        np.int32(len(anchors)).tofile(out)
        data.astype(np.uint8).tofile(out)
        np.array([[rank[z] for z in w] for w in fixed], dtype=np.uint8).tofile(out)
        for batch in np.array_split(v, 30):
            np.abs(batch @ rays.T).astype(np.uint8).tofile(out)
        anchors.astype(np.int32).tofile(out)
    return v


def extra_tests(v, rays, anchors, rows):
    # One row stands for independent block signs. A single excessive
    # achievable product eliminates every sign choice.
    entries, inverse = np.unique(rows, return_inverse=True)
    scores = np.abs(v[entries] @ rays.T).astype(np.int16)
    indices = inverse.reshape(rows.shape)
    keep = np.ones(len(rows), dtype=bool)
    for pos in range(0, len(anchors), 64):
        h = anchors[pos:pos+64]
        active = np.flatnonzero(keep)
        for lo in range(0, len(active), 4096):
            ix = active[lo:lo+4096]
            peak = sum(scores[indices[ix, j, None], h[None, :, j]] for j in range(4))
            keep[ix] = peak.max(axis=1) <= 16
    return rows[keep]


def classify(v, rays, labels, rows):
    lookup = {tuple(r): int(z) for r, z in zip(rays, labels)}
    char = np.array([lookup.get(tuple(r), -1) for r in v])
    require((char[rows] >= 0).all(), 'unclassified integer block')
    counts, partners = Counter(), {}
    for w in char[rows].tolist():
        pattern = [weight(z) for z in w]
        if sorted(pattern) == [0, 0, 2, 2]:
            require(all(z in (0, 16, 32, 48) for z in w), 'unexpected heavy class')
            counts['two'] += 1
            continue
        if sorted(pattern) == [0, 1, 1, 2]:
            h = w[pattern.index(2)]
            a, b = [z for z in w if weight(z) == 1]
            require(h % 16 == a % 16 == b % 16 != 0, 'different low nibbles')
            require(h >= 16 or a == b, 'unequal pair at shift zero')
            counts['three'] += 1
            continue
        require(pattern == [1, 1, 1, 1], 'unexpected norm pattern')
        c = Counter(w)
        kind = tuple(sorted(c.values()))
        require(kind in ((2, 2), (1, 3), (4,)), 'unexpected root multiplicities')
        counts[str(kind)] += 1
        for a, copies in c.items():
            if copies >= 2:
                for b in c.keys() - {a}:
                    seen = partners.setdefault(a, {})
                    seen[b] = copies == 2 or seen.get(b, False)
    return counts, partners


def coupled_bound(groups, partners):
    # Verify the local hypotheses of the charge argument directly on the
    # surviving partners. A double pair needs orthogonality in both orders.
    for a, others in partners.items():
        v = groups[a][0]
        p = np.array(lines(groups[a % 16]))
        p *= np.sign(p @ v)[:, None]
        require(len(p) == 8 and (p @ v == 4).all(), 'oriented heavy lines')
        u = np.array([groups[b][0] for b in others])
        double = np.array(list(others.values()))
        d = u @ p.T
        require(np.isin(d, [-8, 0, 8]).all() and ((d != 0).sum(axis=1) == 2).all(),
                'two marked lines')
        require((u[double] @ v == 0).all(), 'double-pair partners')
        for col in d.T:
            same = u[col != 0] * np.sign(col[col != 0])[:, None]
            require(np.isin(same @ v, [0, 4]).all(), 'signed partner products')
            orth = same[same @ v == 0]
            require((orth @ orth.T >= 4).all(), 'common positive projection')
    # Charge in eighths of a point. A self-loop means no outgoing arrow.
    most = 0
    for target in product(range(4), repeat=4):
        arcs = [(i, j) for i, j in enumerate(target) if i != j]
        isolated = set(range(4)) - {t for arc in arcs for t in arc}
        pairs = {(i, j) for i in range(4) for j in range(i+1, 4)
                 if target[i] != j and target[j] != i}
        for mask in range(16):
            single = {i for i in range(4) if mask >> i & 1}
            if not single <= isolated:
                continue
            edges = sum(len(single) < 2 or not (single & set(e)) for e in pairs)
            value = 4*len(arcs) + 2*edges + 4*len(single) + int(not arcs and not single)
            most = max(most, value)
    require(most == 24, 'local maximum')
    return 120*8*16*most//8


def fixed_indices(groups, rays, fixed, anchors):
    # Check membership against the byte stream of the published configuration.
    def products():
        for w in split['base_products']():
            if 256 in w or max(w) >= 64:
                yield [groups[i] for i in w]
        for w in fixed:
            yield [groups[i] for i in w]
        for w in np.vstack((anchors, PATCH)):
            yield [(rays[i], -rays[i]) if i else (rays[0],) for i in w]

    rows = np.vstack([np.array(list(product(*p)), dtype=np.int8).reshape(-1, 32)
                      for p in products()])
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        basis, body, _ = source['build'](32, BASE / 'd32.txt')
        block['export'](path, 32, body, basis)
        raw = (path / 'd32.bin').read_bytes()
    require(sha256(raw).hexdigest() ==
            '8eb366b6eb8840a468dc48e36c3bbd6d112a88d10c7de02d0b5f7e832107aad8',
            'published 32D coordinates')
    full = np.frombuffer(raw, dtype='V32')
    wanted = rows.view('V32').ravel()
    order = full.argsort()
    index = order[np.searchsorted(full[order], wanted)]
    require(len(index) == len(np.unique(index)) == 99020 and
            np.array_equal(full[index], wanted), 'fixed point membership')
    return np.sort(index)


def shell_size():
    ways = [1] + [0]*32
    for _ in range(32):
        ways = [sum(ways[n-j*j] for j in range(-5, 6) if j*j <= n)
                for n in range(33)]
    return ways[32]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--export-fixed', type=Path, help='write zero-based indices to a new file')
    args = parser.parse_args()
    require(args.threads >= 1, 'thread count')
    groups, rays, labels, fixed, anchors = certificate()
    indices = fixed_indices(groups, rays, fixed, anchors)
    require(shell_size() == 2601123015997179840, 'integer shell count')
    for x in range(1, 16):
        basis = rays[1:121][labels[1:121] % 16 == x]
        require(np.array_equal(basis @ basis.T, 8*np.eye(8)), 'orthogonal root basis')
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path / 'sieve'
        subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', '-fopenmp',
                        str(HERE / 'enumerate.cpp'), '-o', str(binary)], check=True)
        v = tables(path / 'input', groups, rays, fixed, anchors)
        print(f'{len(v):,} block lines including zero, starting integer sieve', flush=True)
        raw = subprocess.check_output([str(binary), str(path / 'input')],
                                      env=dict(os.environ, OMP_NUM_THREADS=str(args.threads)))
    rows = np.unique(np.frombuffer(raw, dtype=np.int32).reshape(-1, 4), axis=0)
    require(len(rows) == 135934, 'tuple count after the C++ pass')
    require(rows.min() >= 0 and rows.max() < len(v), 'block index')
    print(f'{len(rows):,} tuples before the last anchor tests', flush=True)
    live = extra_tests(v, rays, np.vstack((PATCH, anchors)), rows)
    counts, partners = classify(v, rays, labels, live)
    print(f'{len(live):,} surviving tuples', dict(counts))
    charged = coupled_bound(groups, partners)
    other = 4*15*7*16*48
    fixed_base = 24000 + 16*len(fixed)
    frozen = 960 + 72*256 + 4*len(PATCH) + 16*len(fixed) + 8*len(anchors)
    bound = fixed_base + other + charged
    require(counts == {'two': 1150, 'three': 59766, '(2, 2)': 4251, '(1, 3)': 37},
            'survivor counts')
    require((frozen, other, charged, bound) == (len(indices), 322560, 46080, 431840),
            'completion bound')
    if args.export_fixed:
        with args.export_fixed.open('x', encoding='ascii') as out:
            np.savetxt(out, indices, fmt='%d')
    print(f'PASS  {frozen:,} fixed points, at most {bound-frozen:,} more, optimum {bound:,}')


if __name__ == '__main__':
    main()
