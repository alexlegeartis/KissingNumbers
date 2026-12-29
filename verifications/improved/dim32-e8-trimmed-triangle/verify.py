#!/usr/bin/env python3
"""Check the 431,848-point code in dimension 32 using exact product distances."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
split = run_path(str(HERE.parent / 'dim32-e8-split-triangles' / 'verify.py'))
forms, block = split['forms'], split['block']
weight, require, AXIS = block['weight'], block['require'], block['AXIS']
ALL = 0xff


def allowed(table, roots, row, i, h):
    """Test one edge against every four-root word on each of the eight lines."""
    light = sum(table.light[row[k], roots[:, k]] for k in range(4) if k != i)
    largest = table.dots[h][roots[:, i]] + light[:, None]
    return sum(1 << j for j in range(8) if largest[:, j].max() <= 16)


def triangles(groups, roots):
    table = split['Orientations'](groups)
    labels = {}
    triples, cuts, blockers = [], [], []
    both = 0
    for options in forms['choices']():
        if len(options) == 1:
            triples.extend(options[0])
            continue
        i, h, bad = table.forbidden(options, roots)
        a, b = map(int, np.bitwise_or.reduce(bad, axis=1))
        both += int(bool(a and b))
        reverse = ALL if a and not b else a
        if a & b:
            # Record the words that rule out the two complete orientations.
            for side in bad:
                blockers.extend(bytes(row).hex() for row in roots[(side & (a & b)) != 0])
        for rows, mask in zip(options, (ALL ^ reverse, reverse)):
            if not mask:
                continue
            for row in rows:
                # A line blocked in both orientations can still support two edges.
                keep = mask if not (a & b) else mask & allowed(table, roots, row, i, h)
                if keep != mask:
                    cuts.append((row, mask, keep))
                if not keep:
                    continue
                label = h
                if keep != ALL:
                    if (h, keep) not in labels:
                        v = table.rays[h][[j for j in range(8) if keep & (1 << j)]]
                        labels[h, keep] = len(groups)
                        groups.append(np.concatenate([v, -v]))
                    label = labels[h, keep]
                triples.append(row[:i] + (label,) + row[i+1:])
    require(sorted(blockers) == ['2ebbfe8e', 'bcacfe2e'], 'orientation conflict')
    require(cuts == [((0, 0xde, 0xfe, 0x2e), 0x3d, 0x2d)], 'unexpected edge removal')
    removed = 8 * sum((mask ^ keep).bit_count() for _, mask, keep in cuts)
    print(f'{both:,} split comparisons, {len(cuts)} trimmed edge, {removed} points removed')
    return triples, both, removed


def compare(extra, data):
    """Compare with the earlier repository code and its conditional completion bound."""
    study = HERE.parents[2] / 'research' / 'dim32-integer-completion-20261229'
    previous = run_path(str(study / 'verify.py'))
    groups, rays, _, fixed, anchors = previous['certificate']()
    indices = previous['fixed_indices'](groups, rays, fixed, anchors)
    path = previous['BASE'] / 'd32.txt'
    old_words = previous['source']['labels'](path.read_text(encoding='ascii'), 4)
    require(len(set(old_words) & set(extra)) == 376, 'common extra words')
    basis, body, _ = previous['source']['build'](32, path)
    with TemporaryDirectory() as tmp:
        block['export'](Path(tmp), 32, body, basis)
        old = np.fromfile(Path(tmp) / 'd32.bin', dtype='V32')
    new = np.frombuffer(data, dtype='V32')
    lost = ~np.isin(old, new)
    missing = int(lost[indices].sum())
    gain = len(new) - len(old) + int(lost.sum())
    require((lost.sum(), gain, missing) == (26832, 26840, 5432), 'exchange counts')
    print(f'PASS  {lost.sum():,} points replaced by {gain:,}, {missing:,} of {len(indices):,} fixed points omitted')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write a new d32.bin in this directory')
    parser.add_argument('--compare', action='store_true', help='also reconstruct the previous code')
    args = parser.parse_args()
    words = (HERE / 'extra.txt').read_text(encoding='ascii').splitlines()
    extra = [tuple(bytes.fromhex(word)) for word in words]
    frame = forms['frame']()
    roots = frame + extra
    require(extra == sorted(set(extra)) and len(roots) == len(set(roots)) and
            all(len(row) == 4 and all(weight(z) == 1 for z in row) for row in roots),
            'four-root words')
    groups = block['alphabet']()
    triples, both, removed = triangles(groups, np.array(roots, dtype=np.uint8))
    rows = list(split['base_products']()) + triples + roots
    w = np.array([weight(i) if i <= AXIS else 2 for i in range(len(groups))])
    n = split['check'](groups, rows, w)
    require(n == 377280 + 16*len(roots) - removed == 431848, 'point count')
    claims = json.loads((HERE / 'claims.json').read_text(encoding='ascii'))
    digest = claims.pop('sha256')
    require(claims == dict(dimension=32, comparison=431840, frame=len(frame),
                           extras=len(extra), split=both, removed=removed, products=len(rows),
                           lower_bound=n, gain=n-431840, pairs=n*(n-1)//2), 'claims ledger')
    print(f'PASS  32D  {n:,} points  {len(rows):,} products  norm^2 32  min distance^2 >= 32')
    with TemporaryDirectory() as tmp:
        target = args.export or Path(tmp)
        target.mkdir(parents=True, exist_ok=True)
        block['export'](target, 32, rows, groups)
        data = (target / 'd32.bin').read_bytes()
    require(len(data) == n*32 and sha256(data).hexdigest() == digest, 'coordinate digest')
    print(f'PASS  d32.bin  SHA-256 {digest}')
    if args.compare:
        compare(extra, data)


if __name__ == '__main__':
    main()
