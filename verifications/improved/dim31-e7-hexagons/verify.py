"""Rebuild each lift set and check all products and the population ledger."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

import saturation
from construct import HERE, construct, expand, populations, products, require


def verify(words, tables):
    largest = 0
    for start in range(0, len(words), 256):
        gram = products(words[start:start+256], words[start:], tables)
        np.fill_diagonal(gram, 0)
        largest = max(largest, int(gram.max()))
    require(largest == 16, 'Pair bound')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='Write 31 signed bytes per point')
    args = parser.parse_args()
    claims = json.loads((HERE/'claims.json').read_text(encoding='ascii'))
    words, sizes, groups, tables = construct()
    cardinalities = populations(words, sizes)
    types = Counter(zip(map(int, (words != 0).sum(axis=1)), map(int, cardinalities)))
    count = int(cardinalities.sum())
    require(types == {(1, 240): 3, (1, 126): 1, (2, 256): 45, (2, 192): 21,
                      (3, 64): 3194, (3, 48): 644, (4, 16): claims['four']},
            'Unexpected distribution')
    require(claims['dimension'] == 31 and claims['comparison'] == 256516 and
            claims['lower_bound'] == count == claims['comparison'] + claims['gain'] and
            claims['pairs'] == count*(count-1)//2, 'Point count')
    verify(words, tables)
    saturation.check(words, sizes)
    points = expand(words, groups)
    squared = points.astype(np.int32)**2
    require(points.shape == (count, 31) and
            np.all(squared.sum(axis=1) + squared[:, -1] == 32), 'Norm check')
    digest = sha256(points.tobytes()).hexdigest()
    require(digest == claims['sha256'], 'Coordinate digest')
    print(f'PASS 31D  {count} points in {len(words)} products  '
          f'{count*(count-1)//2} pairs  maximum dot 16')
    print(f'SHA256 {digest}')
    if args.export:
        points.tofile(args.export)


if __name__ == '__main__':
    main()
