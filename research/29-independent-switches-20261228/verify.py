"""Verify 347 independent exchanges and a family of 2**321 inequivalent 29D codes."""
import argparse
from hashlib import sha256
import os
from pathlib import Path

for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
                 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np

HERE = Path(__file__).resolve().parent
OCTAD = [0, 2, 4, 5, 6, 10, 11, 23]
ANCHORS = [6, 103, 173, 106, 127, 49, 7, 107, 44, 1, 22, 89]
SOURCE = '23a291463350635b786b3a2c088d36177b25b248fa79db6694918958148e30a3'
DEFAULT = 'bcd4217a3475c0db654e911c74de6ceb249e8da1531faf95acb1c0e7f6356921'


def require(ok, label):
    if not ok:
        raise ValueError(label)


def expand(data):
    group = np.ones(29, dtype=int)
    group[OCTAD] = 0
    group[24:] = 2
    i, j = np.nonzero(data['masks'][:, None] & (1 << np.arange(8)))
    return (data['base'][i] * (1 - 2*((j[:, None] >> group) & 1))).astype(np.int8)


def check_geometry(common, x, y):
    all_rows = np.vstack((common, x, y))
    require(len(common) == 230488 and x.shape == y.shape == (2444, 29) and
            all_rows.dtype == np.int8 and len(set(map(bytes, all_rows))) == len(all_rows),
            'Distinct coordinate rows')
    require(np.all((all_rows.astype(np.int32)**2).sum(axis=1) == 128), 'Squared norms')
    base = np.unique(np.vstack((common, x)), axis=0)
    require(sha256(base.tobytes()).hexdigest() == SOURCE, 'Original coordinate digest')
    require(np.array_equal(base, -base[::-1]), 'Original antipodes')
    # Dot products are exact in binary32. Every partial sum has magnitude at most 128.
    a = base[:len(base)//2].astype(np.float32)
    for i in range(0, len(a), 512):
        g = a[i:i+512] @ a[i:].T
        np.fill_diagonal(g, 0)
        require(np.abs(g).max() <= 64, 'Original separation')
    b = y.astype(np.float32)
    g = b @ b.T
    np.fill_diagonal(g, 0)
    require(g.max() <= 64, 'New separation')
    for i in range(0, len(common), 8192):
        require((b @ common[i:i+8192].astype(np.float32).T).max() <= 64, 'Common rows')


def connected(graph):
    seen = {0}
    stack = [0]
    while stack:
        for i in np.flatnonzero(graph[stack.pop()]):
            if i not in seen:
                seen.add(i)
                stack.append(i)
    return len(seen) == len(graph)


def rank_mod_101(a):
    rows = a.astype(np.int64).copy() % 101
    rank = 0
    for col in range(rows.shape[1]):
        pivots = np.flatnonzero(rows[rank:, col])
        if not len(pivots):
            continue
        pivot = rank + pivots[0]
        rows[[rank, pivot]] = rows[[pivot, rank]]
        rows[rank] = rows[rank] * pow(int(rows[rank, col]), -1, 101) % 101
        rows[rank+1:] = (rows[rank+1:] - rows[rank+1:, col, None]*rows[rank]) % 101
        rank += 1
    return rank


def check_anchors(a):
    g = a @ a.T
    colors = np.zeros(len(a), dtype=np.int64)
    for _ in range(len(a)):
        # Encode each (neighbor color, inner product) without collisions.
        keys = np.column_stack((colors, np.sort(512*colors + g, axis=1)))
        labels, inverse = np.unique(keys, axis=0, return_inverse=True)
        if len(labels) == len(a):
            break
        require(len(labels) > colors.max()+1, 'Color refinement stopped')
        colors = inverse.ravel()
    require(len(labels) == len(a) == 292 and rank_mod_101(a) == 29, 'Rigid anchors')


def exchanges(x, y, sizes, index):
    require(sizes.shape == (347,) and min(sizes) > 0 and sum(map(int, sizes)) == len(x),
            'Component sizes')
    labels = np.repeat(np.arange(len(sizes)), sizes)
    i, j = np.nonzero(x.astype(np.int16) @ y.astype(np.int16).T > 64)
    require(np.all(labels[i] == labels[j]), 'Cross-component conflict')
    cuts = np.cumsum(sizes)[:-1]
    left, right = np.split(x, cuts), np.split(y, cuts)
    table = {bytes(v): k for k, v in zip(labels, x)}
    opposite = [table[bytes(-part[0])] for part in left]
    for k, h in enumerate(opposite):
        require(opposite[h] == k and set(map(bytes, -left[k])) == set(map(bytes, left[h]))
                and set(map(bytes, -right[k])) == set(map(bytes, right[h])), 'Opposite blocks')

    anchors = []
    chosen = np.zeros(len(sizes), dtype=bool)
    seen = set()
    bit = 0
    for k, h in enumerate(opposite):
        if k > h:
            continue
        # A mixed pair produces exactly this component of the unpaired rows,
        # or its negative. An equal choice in both blocks gives no unpaired rows.
        part = np.vstack((left[k], right[h])).astype(np.int16)
        gram = part @ part.T
        require(connected(gram < -64), 'Disconnected exchange')
        special = len(part) in (24, 32, 64) or (len(part) == 4 and gram.min() == -112)
        if k in ANCHORS or h in ANCHORS:
            require(k != h and special, 'Anchor type')
            anchor, other = (k, h) if k in ANCHORS else (h, k)
            seen.add(anchor)
            chosen[other] = True
            anchors.extend((left[anchor], right[other]))
        elif k == h or special:
            chosen[k] = chosen[h] = (index >> bit) & 1
            bit += 1
        else:
            chosen[k], chosen[h] = (index >> bit) & 1, (index >> (bit+1)) & 1
            bit += 2
    require(seen == set(ANCHORS) and bit == 321, 'Degrees of freedom')
    check_anchors(np.vstack(anchors).astype(np.int16))
    return np.where(chosen[labels, None], y, x)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--index', type=int, default=0, help='Integer in [0, 2**321)')
    parser.add_argument('--export', type=Path, help='Write 29 signed bytes per point')
    args = parser.parse_args()
    require(0 <= args.index < 2**321, 'Index range')
    with np.load(HERE/'design29.npz', allow_pickle=False) as data:
        common, x, y, sizes = expand(data), data['old'], data['new'], data['sizes']
    check_geometry(common, x, y)
    selected = exchanges(x, y, sizes, args.index)
    points = np.unique(np.vstack((common, selected)), axis=0)
    require(len(points) == 232932, 'Point count')
    digest = sha256(points.tobytes()).hexdigest()
    require(args.index or digest == DEFAULT, 'Default example')
    print('PASS 29D  232932 points  347 independent exchanges  2**321 inequivalent choices')
    print(f'SHA256 {digest}')
    if args.export:
        points.tofile(args.export)


if __name__ == '__main__':
    main()
