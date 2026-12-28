"""Rebuild the order-seven seed, then the unrestricted 31D code and its shell test."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'dim31-e7-line-matchings'))
from verify import check_products, expand, rebuild, require, verify
from construct import bit


def action():
    """On a label x+16y, apply M to x and the inverse transpose to y over F2."""
    def span(basis):
        values = [0]
        for b in basis:
            values += [x ^ b for x in values]
        return values

    linear = dict(zip(span([2, 4, 9, 10]), span([4, 9, 6, 10])))
    dual = [next(z for z in range(16)
                 if all(bit(linear[x], z) == bit(x, y) for x in range(16)))
            for y in range(16)]
    perm = bytes(linear[t % 16] + 16*dual[t // 16] for t in range(256))
    identity = bytes(range(256))
    power = identity
    for _ in range(7):
        power = power.translate(perm)
    require(perm[154] == 154 and power == identity and perm != identity, 'Order seven')
    return perm


def orbit_counts(path, perm):
    words = [bytes.fromhex(t) for t in path.read_text(encoding='ascii').splitlines()]
    require(words == sorted(set(words)) and all(len(w) == 4 for w in words), 'Word order')
    left = set(words)
    counts = Counter()
    while left:
        word = left.pop()
        orbit = {word}
        for _ in range(6):
            word = word.translate(perm)
            orbit.add(word)
        require(len(orbit) == 7, 'Fixed word')
        counts[1 + len(orbit & left)] += 1
        left.difference_update(orbit)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='Write 31 signed bytes per point')
    args = parser.parse_args()
    perm = action()
    seed = HERE / 'seed.txt'
    require(orbit_counts(seed, perm) == {7: 245}, 'Seed orbits')
    words, groups, losses, edges, four = rebuild(seed)
    check_products(words, groups)
    require((edges, four, len(expand(words, groups))) == (29165, 1715, 277158),
            'Seed count')
    print('PASS 31D seed  245 full orbits  277158 points')

    path = HERE / 'four.txt'
    require(orbit_counts(path, perm) == {1: 64, 2: 30, 3: 22, 4: 20, 5: 17, 6: 24, 7: 169},
            'Final orbits')
    words, groups, losses, edges, four = rebuild(path)
    points = verify(words, groups, expected_remaining=8768)
    count = len(points)
    require(points.shape == (277590, 31) and points.dtype == np.int8 and
            np.all((points.astype(np.int32)**2) @ np.array([1]*30 + [2]) == 32),
            'Coordinate shape or squared norm')
    digest = sha256(points.tobytes()).hexdigest()
    results = dict(dimension=31, comparison=277078, lower_bound=count, gain=count-277078,
                   four=four, edges=edges, losses={str(k): v for k, v in losses.items()},
                   products=len(words), pairs=count*(count-1)//2, sha256=digest)
    require(edges == 29424 - sum(k*v for k, v in losses.items()) and
            count == 16398 + 8*edges + 16*four, 'Count')
    require(results == json.loads((HERE/'claims.json').read_text(encoding='ascii')), 'Ledger')
    print(f'PASS 31D  {count} points in {len(words)} products  '
          f'{count*(count-1)//2} pairs  maximum dot 16')
    print(f'SHA256 {digest}')
    if args.export:
        points.tofile(args.export)


if __name__ == '__main__':
    main()
