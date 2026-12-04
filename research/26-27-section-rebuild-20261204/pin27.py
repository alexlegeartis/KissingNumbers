"""Prove collective local isolation of the 476-point section in full R^27."""

import gzip
import itertools
import json
from math import lcm
from pathlib import Path

import numpy as np

from sections import authenticate, BASE27, OCTAD, ROOT


def rank_mod(matrix, prime=65521):
    a = np.array(matrix, dtype=np.int64) % prime
    r = 0
    for col in range(a.shape[1]):
        rows = np.flatnonzero(a[r:, col])
        if not len(rows):
            continue
        j = int(rows[0])+r
        a[[j, r]] = a[[r, j]]
        a[r] = (a[r]*pow(int(a[r, col]), -1, prime)) % prime
        a[r+1:] = (a[r+1:] - a[r+1:, col, None]*a[r]) % prime
        r += 1
    return r


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    source = ROOT/'research/dim27_discrete_20261121/data/d27_coordinates.npz'
    with np.load(authenticate(source, BASE27), allow_pickle=False) as z:
        stock = z['points'].astype(np.int64)
    assert stock.shape == (210108, 27) and np.all((stock*stock).sum(1) == 128)
    complement = np.setdiff1d(np.arange(24), OCTAD)
    fixed = np.any(stock[:, complement] != 0, axis=1)
    assert fixed.sum() == 209632
    stages = json.loads(gzip.decompress(Path(__file__).with_name('pin27.json.gz').read_bytes()))
    assert list(map(len, stages)) == [92, 64, 212, 96]
    for stage in stages:
        current = set()
        for i, basis, added in stage:
            assert not fixed[i] and i not in current
            current.add(i)
            ids = [row for row, _, _ in added]
            assert len(basis) == 27 and np.all(fixed[basis]) and np.all(fixed[ids])
            assert rank_mod(stock[basis]) == 27
            assert np.all(stock[basis] @ stock[i] == 64)
            assert np.all(stock[ids] @ stock[i] == 64)
            assert all(num >= 0 and den > 0 for _, num, den in added)
            denominator = lcm(*(den for _, _, den in added))
            want = 1000*stock[i] - stock[basis].sum(0)
            assert all(sum(int(stock[row, j])*num*(denominator//den)
                           for row, num, den in added) == denominator*int(y)
                       for j, y in enumerate(want))
        fixed[list(current)] = True

    poles = stock[~fixed]
    assert not np.any(poles[:, :24])
    expected = {p for p in itertools.product((-8, 0, 8), repeat=3) if p.count(0) == 1}
    tail = poles[:, 24:]
    assert len(poles) == 12 and set(map(tuple, tail)) == expected
    # Each signed axial tail has a full orthoplex of 24D bodies. These are
    # all in the fixed set by this stage and anchor the poles' active limbs.
    for a in range(3):
        for sign in (-1, 1):
            q = np.zeros(3, dtype=np.int64)
            q[a] = sign*8
            good = np.all(stock[:, 24:] == q, axis=1)
            assert good.sum() == 48 and np.all(fixed[good])
            b = stock[good, :24]
            assert set(map(tuple, b)) == set(map(tuple, -b))
            vals = b @ b.T
            assert np.count_nonzero(vals, axis=1).tolist() == [2]*48
            assert np.all((vals == 0) | (abs(vals) == 64))
    # The only surviving tangents to a pole have support on its missing
    # tail coordinate. The active pole-pole inequalities have zero summed
    # left hand side. Each must therefore be an equality.
    missing = np.argmin(abs(tail), axis=1)
    constraints = []
    for i, j in itertools.combinations(range(12), 2):
        if int(tail[i] @ tail[j]) == 64:
            row = np.zeros(12, dtype=np.int64)
            row[i], row[j] = tail[j, missing[i]], tail[i, missing[j]]
            constraints.append(row)
    a = np.array(constraints)
    assert a.shape == (24, 12) and not a.sum(0).any() and rank_mod(a) == 12
    print(json.dumps({'collectively_locally_isolated': 476, 'ambient_dimension': 27,
                      'fixed_exterior': 209632, 'single_row_pin_stages': list(map(len, stages)),
                      'remaining_poles_pinned_jointly': 12}, sort_keys=True))


if __name__ == '__main__':
    main()
