"""Reconstruct the exchange, pair the last 28 points and check all inner products."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path

for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
                 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np

HERE = Path(__file__).resolve().parent
OCTAD = [0, 2, 4, 5, 6, 10, 11, 23]
ORDER = OCTAD + [j for j in range(30) if j not in OCTAD]
SIGNS = np.repeat(1 - 2*((np.arange(8)[:, None] >> np.arange(3)) & 1), [8, 16, 6], axis=1)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def expand(groups, masks):
    require(masks.dtype == np.uint8 and masks.shape == (len(groups),), 'Mask shape')
    i, j = np.nonzero(masks[:, None] & (1 << np.arange(8)))
    a = (groups[i] * SIGNS[j])[:, np.argsort(ORDER)]
    require(np.all((a*a).sum(axis=1) == 128), 'Squared norm')
    points = np.unique(a.astype(np.int8), axis=0)
    require(len(points) == len(i), 'Repeated point')
    return points


def check_switch(traded, final):
    # A missing opposite can conflict only with another unpaired point.
    rows = set(map(bytes, traded))
    free = traded[[bytes(v) not in rows for v in -traded]].astype(np.int16)
    require(len(free) == 28, 'Unpaired count before switching')
    graph = free @ free.T < -64
    require(np.all(graph.sum(axis=1) == 2), 'Degrees')
    left = set(range(len(free)))
    while left:
        i = left.pop()
        j, k = np.flatnonzero(graph[i])
        rest = np.flatnonzero(graph[j] & graph[k])
        require(len(rest) == 2 and i in rest, 'Four-cycle')
        fourth = next(x for x in rest if x != i)
        left.difference_update([j, k, fourth])
    kept = np.array([bytes(v) in final for v in free.astype(np.int8)])
    require(kept.sum() == 14 and not graph[kept][:, kept].any(), 'Bipartition')
    require(rows - final == set(map(bytes, free[~kept].astype(np.int8))) and
            final - rows == set(map(bytes, -free[kept].astype(np.int8))), 'Switch')


def check_changes(points, final):
    # All pairs of retained rows are covered by the final check. Only pairs
    # incident to a discarded row need a separate check in either earlier set.
    extra = np.array([bytes(v) not in final for v in points])
    rows = points[extra].astype(np.float32)
    gram = rows @ rows.T
    np.fill_diagonal(gram, 0)
    require(gram.max() <= 64, 'Discarded rows')
    common = points[~extra].astype(np.float32)
    for start in range(0, len(common), 8192):
        require((rows @ common[start:start+8192].T).max() <= 64, 'Prior separation')


def check_pairs(points):
    # Use one representative per opposite pair. Each cross product occurs
    # twice with each sign in the full code. Within a pair the product is -128.
    half = len(points)//2
    require(np.array_equal(points, -points[::-1]), 'Missing antipode')
    # Binary32 is exact here. The sum of absolute products is at most 128
    # by Cauchy-Schwarz, so all partial sums are exactly representable integers.
    a = points[:half].astype(np.float32)
    largest = contacts = 0
    for start in range(0, half, 512):
        gram = a[start:start+512] @ a[start:].T
        size = len(gram)
        gram[:, :size] = np.triu(gram[:, :size], k=1)
        np.abs(gram, out=gram)
        largest = max(largest, int(gram.max()))
        contacts += 2 * int(np.count_nonzero(gram == 64))
    require(largest == 64, 'Angular separation')
    return contacts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='Write 30 signed bytes per row')
    parser.add_argument('--source', type=Path, help='Optional pinned Takhanov v6 NPZ file')
    args = parser.parse_args()
    claims = json.loads((HERE/'claims.json').read_text(encoding='ascii'))
    with np.load(HERE/'design.npz', allow_pickle=False) as data:
        groups = data['representatives']
        require(groups.dtype == np.int8 and groups.shape == (51947, 30), 'Group shape')
        before, traded, points = (expand(groups, data[key])
                                  for key in ('previous', 'traded', 'current'))
    if args.source:
        require(sha256(args.source.read_bytes()).hexdigest() == claims['source_sha256'],
                'Source digest')
        with np.load(args.source, allow_pickle=False) as data:
            x = data['points']
            require(x.shape == before.shape and np.array_equal(np.unique(x, axis=0), before),
                    'Source rows')
    old, mid, new = (set(map(bytes, a)) for a in (before, traded, points))
    require((len(old-mid), len(mid-old)) == (1098, 1102), 'First exchange')
    check_switch(traded, new)
    check_changes(before, new)
    check_changes(traded, new)
    contacts = check_pairs(points)
    count = len(points)
    digest = sha256(points.tobytes()).hexdigest()
    result = dict(dimension=30, comparison=len(old), lower_bound=count, gain=count-len(old),
                  removed=len(old-new), added=len(new-old), pairs=count*(count-1)//2,
                  contacts=contacts, antipodal_pairs=count//2,
                  source_sha256=claims['source_sha256'],
                  previous_sha256=sha256(before.tobytes()).hexdigest(), sha256=digest)
    require(result == claims and count == 249860, 'Ledger')
    print(f'PASS 30D  {count} points  {count*(count-1)//2} pairs  maximum dot 64  '
          f'{contacts} contacts  {count//2} antipodal pairs')
    print(f'SHA256 {digest}')
    if args.export:
        points.tofile(args.export)


if __name__ == '__main__':
    main()
