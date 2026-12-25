"""Offline integer proof of the signed-support bounds. Python 3.10+ and NumPy 2."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def require(condition, label):
    if not condition:
        raise ValueError(label)


def mask(row):
    return sum(1 << i for i, t in enumerate(row) if t)


def basis(words):
    pivots = {}
    for value in words:
        while value:
            k = value.bit_length()
            if k not in pivots:
                pivots[k] = value
                break
            value ^= pivots[k]
    return list(pivots.values())


def span(rows):
    a = np.zeros(1 << len(rows), dtype=np.int64)
    size = 1
    for row in rows:
        a[size:2*size] = a[:size] ^ row
        size *= 2
    return a


def dense_banks(data, d):
    """Collapse the isometric split in 33D before computing dense products."""
    arrays, banks = [], []
    total = 0
    for pos, (row, gen) in enumerate(data):
        require(len(row) == d and all(type(t) is int and abs(t) <= 3 for t in row), 'dense row')
        split = d == 33 and pos == 0
        if split:
            require(row[0] == -row[32] and abs(row[0]) == 3, 'split amplitudes')
            require(all((g & 1) == (g >> 32 & 1) for g in gen), 'split generator')
            row = [row[0] // 3] + row[1:32] + [0]
            gen = [g & ~(1 << 32) for g in gen]
        elif d == 33:
            require(row[0] == row[32] and abs(row[0]) == 2, 'orthogonal tail')
        require(all(abs(t) <= 2 for t in row) and sum(t*t for t in row) == 32, 'dense norm')
        # For the sparse interface we may round each split amplitude up to one.
        upper = list(map(abs, row))
        if split:
            upper[32] = 1
        arrays.append(upper)
        variable = mask([abs(t) == 1 for t in row])
        negative = mask([t == -1 for t in row])
        require(all(g > 0 and not (g & ~variable) for g in gen), 'generator support')
        require(len(basis(gen)) == len(gen) <= 17, 'generator rank')
        require(np.all(np.bitwise_count(span(gen)[1:]) >= 8), 'intra-bank distance')
        # The split direction is orthogonal to the common tail direction.
        if split:
            variable &= ~1
            row[0] = 0
        for other, offset, rows, prev in banks:
            require(all(abs(a*b) != 2 for a, b in zip(row, prev)), "mixed weights")
            common = variable & other
            fixed = sum(a*b for a, b in zip(row, prev) if abs(a) == abs(b) == 2)
            differences = basis([g & common for g in gen + rows])
            distances = np.bitwise_count(span(differences) ^ ((negative ^ offset) & common))
            require(fixed + common.bit_count() - 2*int(distances.min()) <= 16,
                    'inter-bank product')
        banks.append((variable, negative, gen, row))
        total += 1 << len(gen)
    return total, np.array(arrays, dtype=np.int64)


def binary(masks, d):
    return (np.asarray(masks, dtype=np.int64)[:, None] >> np.arange(d)) & 1


def octads(data, d, dense):
    full = data['full']
    partial = data['partial']
    require(all(0 <= h < 1 << d and h.bit_count() == 8
                for h in full + [h for h, _ in partial]), 'support weight')
    require(all(s >= 0 and not (s & ~h) for h, s in partial), 'negative mask')
    # A full support owns all its five-subsets exclusively.
    occupied = set()
    for h in full:
        for t in combinations([i for i in range(d) if h >> i & 1], 5):
            require(t not in occupied, 'full vs full')
            occupied.add(t)
    for h in {u for u, _ in partial}:
        for t in combinations([i for i in range(d) if h >> i & 1], 5):
            require(t not in occupied, 'full vs partial')
    # Within one full support, even sign parity forces at least two differences.
    u, s = np.asarray(partial, dtype=np.int64).reshape(-1, 2).T
    for start in range(0, len(u), 256):
        block = slice(start, start+256)
        overlap = u[block, None] & u
        changes = overlap & (s[block, None] ^ s)
        gram = np.bitwise_count(overlap).astype(np.int16) - 2*np.bitwise_count(changes).astype(np.int16)
        require(np.count_nonzero(gram > 4) == len(u[block]), 'partial vs partial')
    A, B = binary(full, d), binary(u, d)
    require(np.all(A @ dense.T <= 8), 'full vs dense')
    products = B @ dense.T
    if d == 33:
        # The two fixed tail coordinates have equal signs. Opposite signs on
        # the two corresponding octad entries cancel exactly.
        cancellation = ((s ^ (s >> 32)) & 1) * B[:, 0] * B[:, 32]
        products[:, 1:] -= 4*cancellation[:, None]
    require(np.all(products <= 8), 'partial vs dense')
    return np.vstack([A, B])


def stars_and_roots(data, d, dense, supports):
    # Work in units of two. Each star contributes both centre signs
    # and the eight even signings on its four leaves.
    stars = np.zeros((len(data), d), dtype=np.int64)
    missing = set()
    for i, row in enumerate(data):
        require(len(row) == len(set(row)) == 5 and min(row) >= 0 and max(row) < d, 'star')
        centre, *leaves = row
        stars[i, centre] = 2
        stars[i, leaves] = 1
        for j in leaves:
            missing.add(tuple(sorted((centre, j))))
    require(np.all(stars @ dense.T <= 8), 'star vs dense')
    require(np.all(stars @ supports.T <= 4), 'star vs octad')
    require(np.all(np.triu(stars @ stars.T, 1) <= 4), 'star vs star')
    # A root has two entries of absolute value 4. Against dense rows and
    # octads both corresponding magnitudes are at most 2. Against a star
    # the only bad case is its centre together with a leaf, removed above.
    return d*(d-1)//2 - len(missing)


def verify(d, data):
    count, dense = dense_banks(data['dense'], d)
    supports = octads(data, d, dense)
    edges = stars_and_roots(data['stars'], d, dense, supports)
    a, b, t = len(data['full']), len(data['partial']), len(data['stars'])
    return dict(dimension=d, dense=count, full_supports=a, partial_points=b, star_banks=t,
                root_edges=edges, lower_bound=count + 128*a + b + 16*t + 4*edges)


def main():
    comparisons = {33: 375736, 34: 404216, 38: 685512}
    claims = json.loads((HERE / 'claims.json').read_text())
    require([r['dimension'] for r in claims] == list(comparisons), 'dimension list')
    for record in claims:
        d = record['dimension']
        result = verify(d, json.loads((HERE / f'd{d}.json').read_text()))
        result['comparison'] = comparisons[d]
        result['gain'] = result['lower_bound'] - comparisons[d]
        require(result == record and result['gain'] > 0, 'ledger')
        print(f"PASS {d}D  {result['lower_bound']:,}  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
