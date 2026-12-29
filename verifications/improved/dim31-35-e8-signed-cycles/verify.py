#!/usr/bin/env python3
"""Verify signed root selections and refill the cycles independently on each heavy line."""
import argparse
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
E7 = run_path(str(HERE.parent / 'dim31-e7-hexagons' / 'construct.py'))
TAIL = run_path(str(HERE.parent / 'dim34-35-e8-tail-exchange' / 'verify.py'))
BASE = TAIL['BASE']
BLOCK = TAIL['BLOCK']
require = BLOCK['require']
BEFORE = {31: 277606, 34: 457340, 35: 486980}
LINES = {31: [], 32: [], **BASE['PACKETS']['LINES']}
FULL = 255
SIGNS = list(product((1, -1), repeat=2))


def read(d):
    doc = (HERE / f'd{d}.txt').read_text(encoding='ascii').splitlines()
    require(doc and doc == sorted(set(doc)) and all(len(s) == 12 for s in doc), 'word list')
    a = np.array([list(bytes.fromhex(s)) for s in doc], dtype=np.int32)
    require(len(np.unique(a[:, :5], axis=0)) == len(a), 'repeated root selection')
    for row in a:
        require(row[4] <= len(LINES[d]) and row[5] > 0 and np.count_nonzero(row[:5]) == 4,
                'wrong support or tail')
        require(all(not z or BLOCK['weight'](int(z)) == 1 for z in row[:4]), 'root label')
    return a


def signs(row, code):
    """Use one representative per opposite pair in a four-factor product."""
    v = np.ones(5, dtype=np.int32)
    v[np.flatnonzero(row[:5])[1:]] = 1 - 2*((code >> np.arange(3)) & 1)
    return v


@lru_cache(None)
def assignments(n):
    # At a vertex each of the two signs is reserved for the next edge or the previous one.
    a = np.array(list(product(range(4), repeat=n)), dtype=np.int16)
    b = np.roll(a, -1, axis=1)
    return sum((1 << k)*(((a >> i) & 1) & (1 - ((b >> j) & 1)))
               for k, (i, j) in enumerate(product(range(2), repeat=2)))


BITS = np.array([i.bit_count() for i in range(16)], dtype=np.int16)


@lru_cache(None)
def best_cycle(allowed):
    possible = assignments(len(allowed)) & np.array(allowed, dtype=np.int16)
    return possible[BITS[possible].sum(1).argmax()].tolist()


def cycles(blocks, words):
    """Select the four sign pairs on each edge after fixing the heavy sign."""
    roots = np.array([[a[0] if len(a) else np.zeros(8) for a in factor] for factor in blocks],
                     dtype=np.int32)
    whole = words[words[:, 5] == FULL]
    partial = []
    for row in words[words[:, 5] != FULL]:
        for code in range(8):
            if row[5] >> code & 1:
                partial.append(roots[np.arange(4), row[:4]]*signs(row, code)[:4, None])
    part = np.array(partial, dtype=np.int32).reshape(-1, 4, 8)
    dots = [abs(roots[j] @ roots[j].T)[:, whole[:, j]] for j in range(4)]
    out = defaultdict(list)
    for ring in E7['cycles']():
        i = next(i for i, v in enumerate(ring[0]) if BLOCK['weight'](v) == 2)
        h = ring[0][i]
        rays = blocks[i][h][:len(blocks[i][h])//2]
        if not len(rays):
            continue
        ray_dots = abs(rays @ roots[i].T)[:, whole[:, i]]
        small = rays @ part[:, i].T
        available = np.zeros((len(rays), len(ring)), dtype=np.int16)
        positions = []
        for e, row in enumerate(ring):
            # Put the two roots in cyclic order, the shared vertex with
            # the preceding edge first and that with the next edge last.
            j = next(t for t in range(4) if t != i and row[t] and row[t] == ring[e-1][t])
            k = 6 - i - j - row.index(0)
            positions.append((j, k))
            a, b = row[j], row[k]
            if not len(blocks[j][a]) or not len(blocks[k][b]):
                continue
            light = dots[j][a] + dots[k][b]
            test = light > 8
            allowed = (ray_dots[:, test] + light[test] <= 16).all(1)
            if not len(part):
                available[:, e] = 15*allowed
                continue
            l, r = part[:, j] @ roots[j, a], part[:, k] @ roots[k, b]
            for u, (s, t) in enumerate(SIGNS):
                ok = (abs(small + s*l + t*r) <= 16).all(1)
                available[:, e] |= (allowed & ok).astype(np.int16) << u
        for line, options in enumerate(available.tolist()):
            for row, (j, k), mask in zip(ring, positions, best_cycle(tuple(options))):
                if mask:
                    out[tuple(row), i, j, k, mask].append(line)
    return out


class Alphabet:
    def __init__(self, blocks):
        self.groups = list(blocks[0])
        self.labels = {g.tobytes(): i for i, g in enumerate(self.groups)}

    def insert(self, g):
        g = np.asarray(g, dtype=np.int16).reshape(-1, 8)
        key = g.tobytes()
        if key not in self.labels:
            self.labels[key] = len(self.groups)
            self.groups.append(g)
        return self.labels[key]


def build(d, words=None):
    if words is None:
        words = read(d)
    full = BLOCK['alphabet']()
    last = [a[a @ E7['NORMAL'] == 0] for a in full] if d == 31 else full
    blocks = [full]*3 + [last]
    require(all(len(last[v]) for v in words[:, 3]), 'empty fourth factor')
    factors = Alphabet(blocks)
    zero = (0,)*max(0, d-32)
    rows = []
    for w in E7['fixed_words']():
        if len(last[w[3]]):
            rows.append(w[:3] + (factors.insert(last[w[3]]),) + zero)

    edge_points = partial_edges = 0
    for (row, i, j, k, mask), lines in cycles(blocks, words).items():
        lifts = blocks[i][row[i]][lines]
        edge_points += 2*mask.bit_count()*len(lifts)
        if mask == 15:
            r = list(row)
            r[i] = factors.insert(np.vstack((lifts, -lifts[::-1])))
            rows.append(tuple(r) + zero)
        else:
            partial_edges += len(lifts)
            for bit, (s, t) in enumerate(SIGNS):
                if mask >> bit & 1:
                    for side in (-1, 1):
                        r = [0]*4
                        r[i] = factors.insert(side*lifts)
                        r[j] = factors.insert(side*s*blocks[j][row[j]][0])
                        r[k] = factors.insert(side*t*blocks[k][row[k]][0])
                        rows.append(tuple(r) + zero)

    counts = [0]*(1+len(LINES[d]))
    for w in words.tolist():
        u = LINES[d][w[4]-1] if w[4] else zero
        counts[w[4]] += 2*w[5].bit_count()
        if w[5] == FULL:
            rows.append(tuple(w[:4]) + tuple(u))
            if w[4]:
                rows.append(tuple(w[:4]) + tuple(-x for x in u))
        else:
            for bit in range(8):
                if not w[5] >> bit & 1:
                    continue
                for side in (-1, 1):
                    sg = side*signs(w, bit)
                    r = tuple(factors.insert(sg[j]*blocks[j][w[j]][0]) for j in range(4))
                    rows.append(r + tuple(int(sg[4])*x for x in u))

    for k, u in enumerate(LINES[d]):
        if d == 34 and k == 0:
            continue
        for t in (-2, 2):
            rows.append((0,)*4 + tuple(t*x for x in u))
    if d == 35:
        for i, j, side in product(range(4), range(3), (-1, 1)):
            w = [0]*7
            w[i], w[4+j] = 16, side*4
            rows.append(tuple(w))

    groups = factors.groups
    if d == 34:
        n, rows = TAIL['products34'](groups, rows)
    else:
        n = BASE['OLD']['products'](max(d, 32), groups, rows)
    fixed = 16398 if d == 31 else 24000
    extras = {31: 0, 32: 0, 33: 2, 34: 132, 35: 396}[d]
    require(n == fixed + edge_points + sum(counts) + extras, 'layer counts')
    stats = dict(dimension=d, comparison=BEFORE[d], lower_bound=n, gain=n-BEFORE[d],
                 fixed=fixed, edges=edge_points, root_layers=counts, poles_and_long=extras,
                 partial_words=int((words[:, 5] != FULL).sum()), partial_edges=partial_edges,
                 products=len(rows), pairs=n*(n-1)//2)
    return stats, groups, rows


def verify(d, export=None):
    info, groups, rows = build(d)
    require(info['lower_bound'] > BEFORE[d], 'no improvement')
    if export:
        if d == 31:
            last = E7['section'](groups)
            points = E7['expand'](rows, [groups]*3 + [last])
            path = export / 'd31.bin'
            with path.open('xb') as stream:
                stream.write(points.tobytes())
        else:
            path = TAIL['export_rows'](export, d, rows, groups)
        data = path.read_bytes()
        width = 35 if d == 34 else d
        require(len(data) == info['lower_bound']*width, 'wrong export size')
        info['sha256'] = sha256(data).hexdigest()
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dimension', type=int, choices=BEFORE)
    parser.add_argument('--export', type=Path, help='fresh directory for signed-byte files')
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True)
    claims = json.loads((HERE / 'claims.json').read_text(encoding='ascii'))
    require([c['dimension'] for c in claims] == list(BEFORE), 'ledger dimensions')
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
