#!/usr/bin/env python3
"""Check the 34D and 35D E8 exchanges, including the longer tails in 34D."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / 'dim33-35-e8-flexible-triangles' / 'verify.py'))
BLOCK = BASE['BLOCK']
require = BASE['require']
REFERENCE = {34: 457070, 35: 486836}
HEAVY = (80, 144, 80, 144)


def axial_bound():
    """Vertices in the ordered chamber for a single real block, see README."""
    rays = [(1,)*k + (0,)*(8-k) for k in range(1, 7)]
    rays += [(1,)*7 + (s,) for s in (-1, 1)]
    vertices = set()
    for u in rays:
        scale = min(Fraction(4, sum(u[:2])), Fraction(8, sum(u)))
        vertices.add(tuple(scale*x for x in u))
    for u, v in combinations(rays, 2):
        a, b, c, d = sum(u[:2]), sum(v[:2]), sum(u), sum(v)
        det = a*d - b*c
        if det:
            s = Fraction(4*d - 8*b, det)
            t = Fraction(8*a - 4*c, det)
            if min(s, t) > 0:
                vertices.add(tuple(s*x + t*y for x, y in zip(u, v)))
    require(len(vertices) == 20 and max(sum(x*x for x in v) for v in vertices) == 16,
            'single-block axial bound')


def check_frame(groups, triples):
    """Certify the hypotheses for the real one-block bound and independent rotations."""
    axial_bound()
    for i, label in enumerate(HEAVY):
        frame = np.array([v for v in groups[label] if tuple(v) < tuple(-v)], dtype=np.int32)
        require(np.array_equal(frame @ frame.T, 16*np.eye(8, dtype=np.int32)), 'frame')
        for k, line in enumerate(triples):
            roots = np.vstack([groups[j] for j in sorted({w[i] for w in line} - {0})])
            dots = roots @ frame.T
            if k == 0:
                require(np.all(abs(dots) == 4) and len(set(map(tuple, dots))) >= 126 and
                        len(set(np.prod(dots//4, axis=1))) == 1, 'first-line sign patterns')
            else:
                require(abs(dots).max() <= 8, 'other two lines')


def products34(groups, rows):
    """Check all short products and the eight new products with tail (±4,0)."""
    # 'rows' has no third tail coefficient. Its four remaining poles are
    # already included. The short pairs use the ordinary A2 Gram matrix.
    n = BASE['OLD']['products'](34, groups, rows)
    full = [row + (0,) for row in rows]
    body = np.array(rows, dtype=np.int32)[:, :4]
    a, b = np.array(rows, dtype=np.int32)[:, 4:].T
    # Against a long tail, the short tail contributes ±4(2a+b) sqrt(2).
    # All signs occur. Compare the larger of the two products to 16.
    radical = 4*(2*a+b)
    for i, label in enumerate(HEAVY):
        lifts = groups[label].astype(np.int32)
        require(lifts.shape == (16, 8) and np.all((lifts*lifts).sum(1) == 16),
                'long layer norms')
        gram = lifts @ lifts.T
        np.fill_diagonal(gram, 0)
        require(gram.max() == 0, 'long layer not orthogonal or antipodal')
        maxima = np.array([(lifts @ block.T).max() for block in groups], dtype=np.int32)
        gap = 16 - maxima[body[:, i]]
        require(np.all((gap >= 0) & (gap*gap >= 2*radical*radical)),
                f'long layer conflict in block {i}')
        # Different blocks have zero body product. In one block the
        # opposite tail reduces the product by 32 even for equal lifts.
        for sign in (-1, 1):
            row = [0]*7
            row[i], row[-1] = label, sign
            full.append(tuple(row))
        n += 2*len(lifts)
    return n, full


def export_rows(destination, d, rows, groups):
    # Both files use 35 bytes per row. In dimension 34 the last three
    # numbers are coefficients in a plane, with c the long-tail coefficient.
    path = destination / f'd{d}.bin'
    with path.open('xb') as stream:
        for row in rows:
            vectors = product(*(groups[j] for j in row[:4]))
            body = np.array(list(vectors), dtype=np.int8).reshape(-1, 32)
            tail = np.tile(np.array(row[4:], dtype=np.int8), (len(body), 1))
            stream.write(np.column_stack([body, tail]).tobytes())
    return path


def verify(d, export=None):
    roots, triples = BASE['read_words'](d, HERE)
    requests = np.array(roots + [w for line in triples for w in line], dtype=np.uint8)
    groups = BLOCK['alphabet']()
    edges, stats = BASE['triangles'](groups, requests)
    section = list(BASE['SPLIT']['base_products']()) + edges + roots
    rows = [w + (0,)*(d-32) for w in section]
    for k, (u, line) in enumerate(zip(BASE['PACKETS']['LINES'][d], triples)):
        for sign in (-1, 1):
            if d == 35 or k != 0:
                rows.append((0,)*4 + tuple(2*sign*t for t in u))
            rows.extend(w + tuple(sign*t for t in u) for w in line)
    if d == 34:
        check_frame(groups, triples)
        n, rows = products34(groups, rows)
    else:
        for i, j, sign in product(range(4), range(3), (-1, 1)):
            w = [0]*7
            w[i], w[4+j] = 16, sign*4
            rows.append(tuple(w))
        n = BASE['OLD']['products'](d, groups, rows)

    counts = list(map(len, triples))
    lost = stats['equal_loss'] + stats['distinct_loss']
    poles, extra = (4, 128) if d == 34 else (12, 384)
    expected = 377280 + 16*(len(roots) + sum(counts)) - 8*lost + poles + extra
    require(n == expected and n > REFERENCE[d], 'population')
    result = dict(dimension=d, comparison=REFERENCE[d], lower_bound=n, gain=n-REFERENCE[d],
                  four=len(roots), lines=counts, **stats, poles=poles, long_layer=extra,
                  products=len(rows), pairs=n*(n-1)//2)
    if export:
        path = export_rows(export, d, rows, groups)
        data = path.read_bytes()
        require(len(data) == n*35, 'coordinate count')
        result['sha256'] = sha256(data).hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dimension', type=int, choices=REFERENCE)
    parser.add_argument('--export', type=Path, help='new directory for 35-byte records')
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True)
    claims = json.loads((HERE / 'claims.json').read_text(encoding='ascii'))
    require([c['dimension'] for c in claims] == list(REFERENCE), 'ledger dimensions')
    for claim in claims:
        d = claim['dimension']
        if args.dimension and args.dimension != d:
            continue
        result = verify(d, args.export)
        if not args.export:
            claim.pop('sha256')
        require(result == claim, f'ledger in {d}D')
        print(f"PASS  {d}D  {result['lower_bound']} points  +{result['gain']}  "
              f"{result['products']} products  {result['pairs']} pairs  "
              "minimum squared distance >= 32", flush=True)


if __name__ == '__main__':
    main()
