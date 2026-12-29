#!/usr/bin/env python3
"""Verify the three partial-triangle codes by exact integer distances."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / 'dim31-35-e8-exchanges' / 'verify.py'))
SPLIT, BLOCK, PACKETS = OLD['SPLIT'], OLD['BLOCK'], OLD['PACKETS']
require = BLOCK['require']
REFERENCE = {33: 442530, 34: 456534, 35: 482140}
ARCHIVE = 'e2c0ebc4989c16db03d3288573480ce4d1836020621375ff7d08f097dc228a08'


def read_words(d):
    blocks = (HERE / f'd{d}.txt').read_text(encoding='ascii').strip().split('\n\n')
    four = OLD['labels'](blocks[0], 4)
    triples = [OLD['labels'](s, 3) for s in blocks[1:]]
    require(len(triples) == len(PACKETS['LINES'][d]), 'wrong number of tail lines')
    roots = SPLIT['forms']['frame']() + four
    require(len(roots) == 2880 + len(four) == len(set(roots)), 'frame overlap')
    return roots, triples


def compare(d, roots, triples, archive):
    with ZipFile(archive) as source:
        a = np.loadtxt(source.open(f'certificates/section{d}.txt'), dtype=int)[:, :4]
        b = np.loadtxt(source.open(f'certificates/B{d}.txt'), dtype=int)
    reference = [a[np.all(a != 0, axis=1)]]
    reference.extend(b[b[:, 0] == k, 1:] for k in range(len(triples)))
    changes = []
    for old, new in zip(reference, [roots] + triples):
        before, after = set(map(tuple, old.tolist())), set(new)
        changes.append((len(before - after), len(after - before)))
    total = sum(map(len, reference)) - 2880
    require(423360 + 16*total + 2*len(triples) + 384*(d == 35) == REFERENCE[d],
            'reference size')
    print(f'{d}D  (removed, added) for four roots and each tail line  {changes}')


def triangles(groups, requests):
    table = SPLIT['Orientations'](groups)
    rows, labels = [], {}
    dropped = contested = reversed_pairs = 0
    for options in SPLIT['forms']['choices']():
        if len(options) == 1:
            rows.extend(options[0])
            continue
        i, h, bad = table.forbidden(options, requests)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        # One bit per heavy antipodal pair. A set bit prohibits the full
        # triangle in that orientation. Resolve the common bits edge by edge.
        masks = [[0]*3 for _ in range(2)]
        for p in range(8):
            bit = 1 << p
            if a & b & bit:
                contested += 1
                heavy = table.dots[h][requests[:, i], p].astype(np.int32)
                def fits(word):
                    dots = heavy.copy()
                    for k, z in enumerate(word):
                        if k != i:
                            dots += table.light[z, requests[:, k]]
                    return int(dots.max()) <= 16
                choices = [[fits(w) for w in side] for side in options]
                orientation = int(sum(choices[1]) > sum(choices[0]))
                keep = choices[orientation]
                # If only the same edge remains in both directions, it
                # supports both orders of the two orthogonal root labels.
                if choices[0] == choices[1] and sum(keep) == 1:
                    j = keep.index(True)
                    masks[0][j] |= bit
                    masks[1][j] |= bit
                    reversed_pairs += 1
                    dropped += 1
                    continue
                dropped += 3 - sum(keep)
            else:
                orientation = int(bool(a & bit) if b else bool(a))
                keep = [True]*3
            for j, ok in enumerate(keep):
                if ok:
                    masks[orientation][j] |= bit
        # Combine all surviving heavy pairs for a given edge into one factor.
        for side, part in zip(options, masks):
            for word, mask in zip(side, part):
                if not mask:
                    continue
                label = h
                if mask != 255:
                    if (h, mask) not in labels:
                        v = table.rays[h][[p for p in range(8) if mask & (1 << p)]]
                        labels[h, mask] = len(groups)
                        groups.append(np.concatenate([v, -v]))
                    label = labels[h, mask]
                rows.append(word[:i] + (label,) + word[i+1:])
    require(dropped == contested, 'expected exactly one missing edge per contested pair')
    return rows, dropped, reversed_pairs


def verify(d, export=None, reference=None):
    roots, triples = read_words(d)
    if reference:
        compare(d, roots, triples, reference)
    requests = np.array(roots + [w for line in triples for w in line], dtype=np.uint8)
    groups = BLOCK['alphabet']()
    partial, dropped, reversed_pairs = triangles(groups, requests)
    section = list(SPLIT['base_products']()) + partial + roots
    rows = [w + (0,)*(d-32) for w in section]
    for u, line in zip(PACKETS['LINES'][d], triples):
        for sign in (-1, 1):
            rows.append((0,)*4 + tuple(2*sign*t for t in u))
            rows.extend(w + tuple(sign*t for t in u) for w in line)
    if d == 35:
        for i, j, sign in product(range(4), range(3), (-1, 1)):
            w = [0]*7
            w[i], w[4+j] = 16, sign*4
            rows.append(tuple(w))
    # This geometric check does not use any of the search constraints.
    n = OLD['products'](d, groups, rows)
    extras = len(roots) - 2880
    counts = list(map(len, triples))
    expected = 423360 + 16*(extras + sum(counts)) + 2*len(counts) + 384*(d == 35)
    require(n == expected - 8*dropped and n > REFERENCE[d], 'population')
    result = dict(dimension=d, comparison=REFERENCE[d], lower_bound=n, gain=n-REFERENCE[d],
                  extras=extras, lines=counts, missing_edges=dropped, reversed_pairs=reversed_pairs,
                  products=len(rows),
                  pairs=n*(n-1)//2)
    if export:
        BLOCK['export'](export, d, rows, groups)
        data = (export / f'd{d}.bin').read_bytes()
        require(len(data) == n*d, 'coordinate count')
        result['sha256'] = sha256(data).hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dimension', type=int, choices=REFERENCE)
    parser.add_argument('--export', type=Path, help='new directory for signed-byte files')
    parser.add_argument('--compare', type=Path, help='optional original LoopOPT ZIP')
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True)
    if args.compare:
        require(sha256(args.compare.read_bytes()).hexdigest() == ARCHIVE, 'archive revision')
    claims = json.loads((HERE / 'claims.json').read_text(encoding='ascii'))
    require([c['dimension'] for c in claims] == list(REFERENCE), 'ledger dimensions')
    for claim in claims:
        d = claim['dimension']
        if args.dimension and args.dimension != d:
            continue
        result = verify(d, args.export, args.compare)
        if not args.export:
            claim.pop('sha256')
        require(result == claim, f'ledger in {d}D')
        print(f"PASS  {d}D  {result['lower_bound']} points  +{result['gain']}  "
              f"{result['products']} products  {result['pairs']} pairs  "
              "minimum squared distance >= 32", flush=True)


if __name__ == '__main__':
    main()
