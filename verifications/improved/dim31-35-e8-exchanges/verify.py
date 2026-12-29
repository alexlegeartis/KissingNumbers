#!/usr/bin/env python3
"""Reconstruct the five codes and verify every Cartesian product over the integers."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
IMP = HERE.parent
SPLIT = run_path(str(IMP / 'dim32-e8-split-triangles' / 'verify.py'))
PACKETS = run_path(str(IMP / 'dim33-35-e8-packets' / 'verify.py'))
BLOCK = SPLIT['block']
require = BLOCK['require']
YU = {31: 277598, 32: 431840, 33: 442370, 34: 456454, 35: 481996}


def labels(text, light_count):
    rows = [tuple(bytes.fromhex(t)) for t in text.splitlines()]
    require(rows and rows == sorted(set(rows)), 'word order or repetition')
    for w in rows:
        require(len(w) == 4 and w.count(0) == 4-light_count and
                all(x == 0 or BLOCK['weight'](x) == 1 for x in w), 'root word')
    return rows


def section(path, export):
    # The earlier matching verifier imports its own construct.py and saturation.py.
    sys.path.insert(0, str(IMP / 'dim31-e7-hexagons'))
    matching = run_path(str(IMP / 'dim31-e7-line-matchings' / 'verify.py'))
    words, groups, losses, edges, four = matching['rebuild'](path)
    matching['check_products'](words, groups)
    points = matching['expand'](words, groups)
    require(edges == 29424-sum(k*v for k, v in losses.items()), 'edge count')
    require(points.shape == (16398 + 8*edges + 16*four, 31) and
            np.all((points.astype(np.int32)**2) @ np.array([1]*30+[2]) == 32), 'section')
    if export:
        points.tofile(export / 'd31.bin')
    return dict(four=four, edges=edges, products=len(words)), len(points)


def build(d, path):
    groups = BLOCK['alphabet']()
    extra = labels(path.read_text(encoding='ascii'), 4)
    roots = SPLIT['forms']['frame']() + extra
    require(len(roots) == len(set(roots)), 'frame overlap')
    lines = PACKETS['LINES'].get(d, [])
    triples = []
    if lines:
        text = (HERE / f'lines{d}.txt').read_text(encoding='ascii').strip()
        triples = [labels(part, 3) for part in text.split('\n\n')]
    require(len(lines) == len(triples), 'line count')
    # A missing root is zero. Its nonzero tail is orthogonal to the section.
    requests = np.array(roots + [w for line in triples for w in line], dtype=np.uint8)
    triangles, _, split = SPLIT['triangles'](groups, requests)
    base = list(SPLIT['base_products']()) + triangles + roots
    rows = [w + (0,)*(d-32) for w in base]
    for u, line in zip(lines, triples):
        for sign in (-1, 1):
            rows.append((0,)*4 + tuple(2*sign*t for t in u))
            rows.extend(w + tuple(sign*t for t in u) for w in line)
    if d == 35:
        for i in range(4):
            for j in range(3):
                for sign in (-1, 1):
                    w = [0]*7
                    w[i], w[4+j] = 16, sign*4
                    rows.append(tuple(w))
    summary = dict(extras=len(extra), split=split, lines=list(map(len, triples)),
                   products=len(rows))
    return groups, rows, summary


def products(d, groups, rows):
    # This table checks distinct lifts in the same factor as well.
    distance = BLOCK['distance_table'](groups)
    sizes = np.array(list(map(len, groups)), dtype=np.int64)
    norms = []
    for group in groups:
        q = (group.astype(np.int32)**2).sum(axis=1)
        require(np.all(q == q[0]), 'inconsistent lift norms')
        norms.append(int(q[0]))
    w = np.array(rows, dtype=np.int32)
    require(w.shape == (len(rows), d-28), 'product shape')
    body, tail = w[:, :4], w[:, 4:]
    gram = np.array(PACKETS['METRIC'].get(d, np.zeros((0, 0))), dtype=np.int32)
    dual = tail @ gram
    q = (dual*tail).sum(axis=1, dtype=np.int32)
    require(np.all(np.array(norms)[body].sum(axis=1) + q == 32), 'product norm')
    for lo in range(0, len(w), 128):
        hi = min(len(w), lo+128)
        ds = q[lo:hi, None] + q[None, :hi] - 2*(dual[lo:hi] @ tail[:hi].T)
        for col in body.T:
            ds += distance[col[lo:hi, None], col[None, :hi]]
        ds[np.arange(hi-lo), np.arange(lo, hi)] = 129
        require(ds.min() >= 32, f'distance failure in batch at {lo}')
    return int(sizes[body].prod(axis=1).sum())


def verify(d, export):
    path = HERE / f'd{d}.txt'
    if d == 31:
        labels(path.read_text(encoding='ascii'), 4)
        summary, n = section(path, export)
    else:
        groups, rows, summary = build(d, path)
        n = products(d, groups, rows)
        require(n == 423360 + 16*(summary['extras'] + sum(summary['lines'])) +
                2*len(summary['lines']) + 384*(d == 35), 'layer count')
        if export:
            BLOCK['export'](export, d, rows, groups)
    require(n > YU[d] or d == 32 and n == YU[d], 'comparison failed')
    result = dict(dimension=d, comparison=YU[d], lower_bound=n, gain=n-YU[d],
                  pairs=n*(n-1)//2, **summary)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='new directory for signed-byte files')
    parser.add_argument('--dimension', type=int, choices=YU)
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True)
    claims = json.loads((HERE / 'claims.json').read_text(encoding='ascii'))
    require([c['dimension'] for c in claims] == list(YU), 'ledger dimensions')
    for claim in claims:
        d = claim['dimension']
        if args.dimension and args.dimension != d:
            continue
        result = verify(d, args.export)
        digest = claim.pop('sha256')
        require(result == claim, f'population ledger in {d}D')
        if args.export:
            data = (args.export / f'd{d}.bin').read_bytes()
            require(len(data) == d*claim['lower_bound'] and sha256(data).hexdigest() == digest,
                    f'coordinate digest in {d}D')
        print(f"PASS  {d}D  {claim['lower_bound']} points  {claim['pairs']} pairs  "
              f"{claim['products']} products  minimum squared distance >= 32", flush=True)


if __name__ == '__main__':
    main()
