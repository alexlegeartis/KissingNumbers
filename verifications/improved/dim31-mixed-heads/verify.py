"""Verify the mixed-head exchange and independently cover all final point pairs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim29-31-antipodal-recombination/data/coordinates31_251536.npz'
PARENT_HASH = '0f44334f4d848170e36bfc041c1a6161e8b8433bb59ea05b0950b605b3c5e005'
sys.path.insert(0, str(HERE.parent / 'dim27-31-joint-refills'))
from verify_geometry import read_points, verify


def check(ok, message):
    if not ok:
        raise ValueError(message)


def keys(a):
    return np.ascontiguousarray(a, dtype='<i2').view('V62').ravel()


def exchange(record, path):
    delta = HERE / 'data/exchange.npz'
    for name, file, digest in [('parent', PARENT, PARENT_HASH),
                               ('exchange', delta, record['exchange_sha256']),
                               ('coordinates', path, record['coordinates_sha256'])]:
        check(sha256(file.read_bytes()).hexdigest() == digest, f'Invalid {name} hash')
    source = read_points(PARENT)
    final = read_points(path)
    with np.load(delta, allow_pickle=False) as z:
        add, drop = z['added'], z['removed']
    check(record['dimension'] == 31 and record['parent_count'] == 251536, 'Manifest')
    check(source.shape == (251536, 31), 'Parent shape')
    check(final.shape == (record['count'], 31), 'Final shape')
    for rows, name in [(add, 'inserted'), (drop, 'removed')]:
        check(rows.shape == (record[name], 31) and rows.dtype == np.dtype('<i2'), name)
        check(np.all(np.abs(rows.astype(np.int64)) <= 11), 'Invalid coefficient')
        check(len(np.unique(keys(rows))) == len(rows), 'Repeated exchange row')
    check(len(add) - len(drop) == len(final) - len(source) == record['gain'] > 0,
          'Exchange cardinality')
    removed = np.isin(keys(source), keys(drop))
    check(removed.sum() == len(drop) and not np.isin(keys(add), keys(source)).any(),
          'Incorrect membership in parent')
    rebuilt = np.vstack((source[~removed], add))
    check(np.array_equal(np.sort(keys(rebuilt)), np.sort(keys(final))), 'Exchange mismatch')

    # A separate integer computation checks each changed row against every final row.
    matrix = np.ascontiguousarray(rebuilt, dtype=np.int64)
    for begin in range(0, len(add), 64):
        block = add[begin:begin+64].astype(np.int64)
        products = block @ matrix.T
        diagonal = np.arange(len(block))
        columns = diagonal + len(final) - len(add) + begin
        check(np.all(products[diagonal, columns] == 128), 'Inserted norm')
        products[diagonal, columns] = 0
        check(np.max(products) <= 64, 'Inserted angle')
    return len(add)*(len(final)-len(add)) + len(add)*(len(add)-1)//2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--precision', choices=(32, 64), type=int, default=32)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    record = json.loads((HERE / 'manifest.json').read_text())
    path = HERE / 'data/coordinates.npz'
    changed = exchange(record, path)
    result = verify(path, args.precision)
    check(result['points'] == record['count'] and result['dimension'] == 31, 'Record')
    result.update(parent_count=251536, inserted=record['inserted'], removed=record['removed'],
                  gain=record['gain'], direct_integer_pairs=changed)
    output = json.dumps(result, indent=2) + '\n'
    print(output, end='')
    if args.report:
        args.report.write_text(output)


if __name__ == '__main__':
    main()
