"""Reconstruct the 29-dimensional section and verify both complete codes."""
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
TAIL = list(range(24, 29))
LOCAL = OCTAD + TAIL
COMPLEMENT = sorted(set(range(24)) - set(OCTAD))
FLIPS = np.array([[1, 1, 1, 1, 1], [-1, 1, -1, 1, -1],
                  [1, -1, -1, -1, 1], [-1, -1, 1, -1, -1]], dtype=np.int16)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def norm(x):
    return np.sum(x.astype(np.int32)**2, axis=-1)


def keys(x):
    require(x.ndim == 2 and x.shape[1] == 29 and x.dtype == np.int8, 'Point format')
    return np.ascontiguousarray(x).view('V29').ravel()


def sort_rows(x):
    return x[np.lexsort(x.T[::-1])]


def validate(x):
    require(np.all(norm(x) == 128), 'Wrong squared norm')
    require(len(np.unique(keys(x))) == len(x), 'Duplicate point')


def cross(x, y, absolute=False):
    # All products and partial sums are integers of magnitude at most 128.
    y = y.astype(np.float32)
    for i in range(0, len(x), 256):
        a = x[i:i+256].astype(np.float32)
        for j in range(0, len(y), 8192):
            g = a @ y[j:j+8192].T
            require(g.max() <= 64 and (not absolute or g.min() >= -64), 'Cross product')


def check_antipodal(points, claims):
    n = len(points)
    require(np.array_equal(points, -points[::-1]), 'Missing antipode')
    a = points[:n//2].astype(np.float32)
    count = 0
    for i in range(0, len(a), 384):
        # Exclude just the diagonal. The whole square at the start occurs twice.
        b = a[i:i+384]
        g = b @ a[i:].T
        np.fill_diagonal(g, 0)
        np.abs(g, out=g)
        require(g.max() <= 64, 'Separation')
        count += 2*np.count_nonzero(g == 64) - np.count_nonzero(g[:, :len(b)] == 64)
    require(count == claims['contacts'] == 395142688 and
            len(a) == claims['antipodal_pairs'] == 116468, 'Pair statistics')


def expand(data):
    group = np.ones(29, dtype=int)
    group[OCTAD], group[TAIL] = 0, 2
    i, j = np.nonzero(data['masks'][:, None] & (1 << np.arange(8)))
    exterior = data['exterior'][i] * (1 - 2*((j[:, None] >> group) & 1))
    require(len(exterior) == 232128 and np.all(
        (norm(exterior[:, COMPLEMENT]) > 0) | (norm(exterior[:, TAIL]) == 128)),
        'Exterior count or support')
    seeds, tips, old = data['seeds'], data['tips'], data['old']
    require(seeds.shape == (48, 13) and tips.shape == (212, 13) and
            old.shape == (804, 13), 'Section sizes')
    assert_counts(old, 60)
    t = np.abs(seeds[:, 8:])
    require(np.all((t == 0) | (t == 4)) and
            np.all(np.count_nonzero(t, axis=1) == 4) and
            np.array_equal(np.bincount(t.argmin(axis=1)), [16, 16, 0, 0, 16]),
            'Seed supports')
    z = np.repeat(seeds.astype(np.int16), 4, axis=0)
    z[:, 8:] *= np.tile(FLIPS, (len(seeds), 1))
    new = np.vstack((z, -z, tips, -tips))
    assert_counts(new, 64)

    def complete(local):
        a = np.zeros((len(local), 29), dtype=np.int16)
        a[:, LOCAL] = local
        points = np.vstack((exterior, a))
        require(np.all(norm(points) == 128), 'Coordinate range')
        points = sort_rows(points.astype(np.int8))
        validate(points)
        return points
    return complete(old), complete(new)


def assert_counts(local, middle):
    t = local[:, 8:]
    classes = np.column_stack((norm(t), np.abs(t).max(axis=1)))
    labels, counts = np.unique(classes, axis=0, return_counts=True)
    require(labels.tolist() == [[0, 0], [32, 4], [64, 4], [64, 8]] and
            counts.tolist() == [208, middle, 384, 152], 'Section populations')


def verify(source=None):
    claims = json.loads((HERE/'claims.json').read_text(encoding='utf-8'))
    with np.load(HERE/'section.npz', allow_pickle=False) as data:
        old, points = expand(data)
    if source is not None:
        require(sha256(source.read_bytes()).hexdigest() == claims['source_file_sha256'],
                'Source file digest')
        with np.load(source, allow_pickle=False) as data:
            require(np.array_equal(sort_rows(data['points']), old), 'Source mismatch')
    require(sha256(old.tobytes()).hexdigest() == claims['source_sha256'] ==
            '23a291463350635b786b3a2c088d36177b25b248fa79db6694918958148e30a3',
            'Original coordinate digest')
    digest = sha256(points.tobytes()).hexdigest()
    require(digest == claims['points_sha256'], 'Coordinate digest')
    removed = old[~np.isin(keys(old), keys(points))]
    added = points[~np.isin(keys(points), keys(old))]
    n = len(points)
    require(claims['dimension'] == 29 and n == claims['lower_bound'] == 232936 and
            len(old) == claims['comparison'] == 232932 and
            len(removed) == claims['removed'] == 436 and len(added) == claims['added'] == 440
            and n - len(old) == claims['gain'] == 4 and claims['pairs'] == n*(n-1)//2,
            'Exchange ledger')
    check_antipodal(points, claims)
    # Pairs of unchanged points were checked above. Complete the source check.
    retained = old[~np.isin(keys(old), keys(removed))]
    cross(removed, retained)
    g = removed.astype(np.int16) @ removed.astype(np.int16).T
    np.fill_diagonal(g, 0)
    require(g.max() <= 64, 'Original section separation')
    print(f"PASS 29D  {n} points  -436 +440  {claims['pairs']} pairs  maximum dot 64")
    print(f"SHA256 {digest}")
    return points, claims


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='Write 29 signed bytes per point')
    parser.add_argument('--source', type=Path, help='Compare the optional original v7 NPZ')
    parser.add_argument('--family', action='store_true', help='Verify every indexed variant')
    parser.add_argument('--index', type=int, help='Select a member of the inequivalent family')
    args = parser.parse_args()
    points, claims = verify(args.source)
    if args.family or args.index is not None:
        from family import verify_family
        member = verify_family(points, claims, args.index if args.index is not None else 0)
        if args.index is not None:
            points = member
            print(f'Family index {args.index} SHA256 {sha256(points.tobytes()).hexdigest()}')
    if args.export:
        points.tofile(args.export)


if __name__ == '__main__':
    main()
