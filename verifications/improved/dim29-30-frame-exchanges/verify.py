"""Check the signed integer exchanges and independently verify every final point pair."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
sys.path.insert(0, str(HERE.parent / 'dim27-31-joint-refills'))
from verify_geometry import canonical_hash, read_points, verify


def check(ok, message):
    if not ok:
        raise ValueError(message)


def keys(rows):
    return np.ascontiguousarray(rows, dtype='<i2').view(f'V{2*rows.shape[1]}').ravel()


def check_rows(rows, n, d):
    check(rows.shape == (n, d) and rows.dtype == np.dtype('<i2'), 'Integer row format')
    check(np.all(np.sum(rows.astype(np.int64)**2, axis=1) == 128), 'Squared norm')
    check(len(np.unique(keys(rows))) == n, 'Repeated row')


def inserted_pairs(after, k):
    """The last k rows were inserted. Recheck them against the entire matrix in int64."""
    z = np.ascontiguousarray(after, dtype=np.int64)
    for begin in range(len(z) - k, len(z), 64):
        block = z[begin:begin+64]
        g = block @ z.T
        i = np.arange(len(block))
        check(np.all(g[i, begin+i] == 128), 'Inserted norm')
        g[i, begin+i] = 0
        check(np.max(g) <= 64, 'Inserted angle')
    return k * (len(z) - k) + k * (k - 1) // 2


def undo(after, data, i, step):
    d = after.shape[1]
    add = data[f'added{i}']
    removed = data[f'removed{i}']
    positions = data[f'positions{i}']
    k = step['inserted']
    check(len(after) == step['count'] and 0 < k <= len(after), 'Step size')
    check_rows(add, k, d)
    check_rows(removed, step['removed'], d)
    check(np.array_equal(add, after[-k:]), 'Inserted rows differ')
    check(not np.isin(keys(removed), keys(after)).any(), 'Deleted rows still present')
    n = len(after) - k + len(removed)
    check(positions.dtype == np.dtype('<i4') and positions.shape == (len(removed),),
          'Removal positions')
    check(np.all((positions >= 0) & (positions < n)) and np.all(np.diff(positions) > 0),
          'Removal order or bounds')
    before = np.empty((n, d), dtype='<i2')
    kept = np.ones(n, dtype=bool)
    kept[positions] = False
    before[positions] = removed
    before[kept] = after[:-k]
    return before


def replay(record, path, inputs):
    d, n = record['dimension'], record['parent_count']
    delta = DATA / f'exchange{d}.npz'
    check(sha256(path.read_bytes()).hexdigest() == record['coordinates_sha256'],
          'Coordinate digest')
    check(sha256(delta.read_bytes()).hexdigest() == record['exchange_sha256'],
          'Exchange digest')
    final = read_points(path).astype('<i2', copy=False)
    check_rows(final, record['count'], d)
    current = final
    counts = []
    with np.load(delta, allow_pickle=False) as data:
        for i, step in reversed(list(enumerate(record['steps']))):
            before = undo(current, data, i, step)
            counts.append(inserted_pairs(current, step['inserted']))
            current = before
    check(current.shape == (n, d), 'Parent shape')
    check(canonical_hash(current) == record['parent_matrix_sha256'], 'Parent digest')
    if inputs:
        source = inputs / f'coordinates{d}_{n}.npz'
        check(sha256(source.read_bytes()).hexdigest() == record['parent_archive_sha256'],
              'External archive digest')
        with np.load(source, allow_pickle=False) as parent:
            check(np.array_equal(current, parent['points']), 'External parent differs')
    shared = int(np.isin(keys(final), keys(current)).sum())
    check(n - shared == record['removed'] and len(final) - shared == record['inserted'],
          'Net exchange')
    check(len(final) - n == record['gain'] > 0, 'Gain')
    return counts[::-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, help='also compare the pinned parent NPZ files')
    parser.add_argument('--precision', choices=(32, 64), type=int, default=32)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    records = json.loads((HERE / 'manifest.json').read_text())
    check([(r['dimension'], r['parent_count']) for r in records] == [(29, 232392), (30, 249300)],
          'Expected both Takhanov inputs')
    results = []
    for record in records:
        d = record['dimension']
        path = DATA / f'coordinates{d}.npz'
        counts = replay(record, path, args.inputs)
        result = verify(path, args.precision)
        check(result['points'] == record['count'] and result['dimension'] == d, 'Final shape')
        result.update(parent_count=record['parent_count'], gain=record['gain'],
                      inserted=record['inserted'], removed=record['removed'],
                      direct_integer_pairs_by_step=counts)
        results.append(result)
    output = json.dumps(results, indent=2) + '\n'
    print(output, end='')
    if args.report:
        args.report.write_text(output)


if __name__ == '__main__':
    main()
