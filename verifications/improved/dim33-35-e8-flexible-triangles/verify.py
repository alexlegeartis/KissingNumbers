#!/usr/bin/env python3
"""Verify the 33–35D codes with movable equal-root pairs by integer distances."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / 'dim31-35-e8-exchanges' / 'verify.py'))
SPLIT, BLOCK, PACKETS = OLD['SPLIT'], OLD['BLOCK'], OLD['PACKETS']
require = BLOCK['require']
REFERENCE = {33: 442594, 34: 456590, 35: 482228}
ALL = 255


def read_words(d, here=HERE):
    blocks = (here / f'd{d}.txt').read_text(encoding='ascii').strip().split('\n\n')
    four = OLD['labels'](blocks[0], 4)
    triples = [OLD['labels'](s, 3) for s in blocks[1:]]
    require(len(triples) == len(PACKETS['LINES'][d]), 'wrong number of tail lines')
    return four, triples


def triangles(groups, requests):
    table = SPLIT['Orientations'](groups)
    rows, labels = [], {}
    moved = equal_loss = distinct_loss = reversed_pairs = 0

    def append(word, i, mask):
        """Use just the indicated antipodal pairs in the heavy position."""
        if not mask:
            return
        h = word[i]
        label = h
        if mask != ALL:
            if (h, mask) not in labels:
                v = table.rays[h][[p for p in range(8) if mask & (1 << p)]]
                labels[h, mask] = len(groups)
                groups.append(np.concatenate([v, -v]))
            label = labels[h, mask]
        rows.append(word[:i] + (label,) + word[i+1:])

    def allowed(word, i):
        """Return a mask of heavy pairs compatible with every listed word."""
        light = sum(table.light[z, requests[:, k]] for k, z in enumerate(word) if k != i)
        dots = table.dots[word[i]][requests[:, i]] + light[:, None]
        return sum(1 << p for p in range(8) if dots[:, p].max() <= 16)

    for options in SPLIT['forms']['choices']():
        if len(options) == 1:
            row = options[0][0]
            i = next(k for k, z in enumerate(row) if BLOCK['weight'](z) == 2)
            a = row[i ^ 1]
            unused = ALL
            for shift in (2, 1, 3):
                word = tuple(row[i] if k == i else 0 if k == (i ^ shift) else a
                             for k in range(4))
                take = unused & allowed(word, i)
                append(word, i, take)
                if shift != 2:
                    moved += take.bit_count()
                unused ^= take
                if not unused:
                    break
            equal_loss += unused.bit_count()
            continue

        # A distinct pair gives two directed triangles. Prefer a single
        # complete orientation on all eight heavy pairs whenever possible.
        i, _, bad = table.forbidden(options, requests)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        reverse = ALL if a and not b else a
        masks = [[ALL ^ reverse]*3, [reverse & ~b]*3]
        if a & b:
            available = [[allowed(w, i) for w in side] for side in options]
            for p in range(8):
                bit = 1 << p
                if not (a & b & bit):
                    continue
                choices = [[j for j, mask in enumerate(side) if mask & bit]
                           for side in available]
                side = int(len(choices[1]) > len(choices[0]))
                keep = choices[side]
                # Opposite orders on a single edge also give a valid pair.
                if choices[0] == choices[1] and len(keep) == 1:
                    for part in masks:
                        part[keep[0]] |= bit
                    reversed_pairs += 1
                    distinct_loss += 1
                else:
                    for j in keep:
                        masks[side][j] |= bit
                    distinct_loss += 3 - len(keep)
        for side, part in zip(options, masks):
            for word, mask in zip(side, part):
                append(word, i, mask)
    stats = dict(moved=moved, equal_loss=equal_loss, distinct_loss=distinct_loss,
                 reversed_pairs=reversed_pairs)
    return rows, stats


def verify(d, export=None, *, here=HERE, reference=REFERENCE):
    roots, triples = read_words(d, here)
    requests = np.array(roots + [w for line in triples for w in line], dtype=np.uint8)
    groups = BLOCK['alphabet']()
    partial, stats = triangles(groups, requests)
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
    counts = list(map(len, triples))
    expected = 377280 + 16*(len(roots) + sum(counts)) + 2*len(counts) + 384*(d == 35)
    lost = stats['equal_loss'] + stats['distinct_loss']
    require(n == expected - 8*lost and n > reference[d], 'population')
    result = dict(dimension=d, comparison=reference[d], lower_bound=n, gain=n-reference[d],
                  four=len(roots), lines=counts, **stats, products=len(rows), pairs=n*(n-1)//2)
    if export:
        BLOCK['export'](export, d, rows, groups)
        data = (export / f'd{d}.bin').read_bytes()
        require(len(data) == n*d, 'coordinate count')
        result['sha256'] = sha256(data).hexdigest()
    return result


def main(here=HERE, reference=REFERENCE, description=__doc__):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--dimension', type=int, choices=reference)
    parser.add_argument('--export', type=Path, help='new directory for signed-byte files')
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True)
    claims = json.loads((here / 'claims.json').read_text(encoding='ascii'))
    require([c['dimension'] for c in claims] == list(reference), 'ledger dimensions')
    for claim in claims:
        d = claim['dimension']
        if args.dimension and args.dimension != d:
            continue
        result = verify(d, args.export, here=here, reference=reference)
        if not args.export:
            claim.pop('sha256')
        require(result == claim, f'ledger in {d}D')
        print(f"PASS  {d}D  {result['lower_bound']} points  +{result['gain']}  "
              f"{result['products']} products  {result['pairs']} pairs  "
              "minimum squared distance >= 32", flush=True)


if __name__ == '__main__':
    main()
