"""Replay the head-capacity and nonaxial charging certificate."""

import argparse
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load


def max_clique_value(allowed, weights, unit=None):
    n = len(weights)
    e = [sum(1 << int(i) for i in np.flatnonzero(row)) for row in allowed]
    best = 0

    def go(p, value):
        nonlocal best
        best = max(best, value)
        if unit is not None and best > unit:
            return
        order, bound, running = [], [], 0
        left = p
        # A greedy proper coloring of the allowed graph bounds the clique
        # by the sum of maximum weights of the color classes.
        while left:
            cand = left
            greatest = 0
            while cand:
                x = cand & -cand
                v = x.bit_length()-1
                order.append(v)
                greatest = max(greatest, weights[v])
                bound.append(running+greatest)
                left ^= x
                cand &= ~(x | e[v])
            running += greatest
        for v, ub in zip(reversed(order), reversed(bound)):
            if value+ub <= (best if unit is None else unit) or (unit is not None and best > unit):
                return
            go(p & e[v], value+weights[v])
            p &= ~(1 << v)

    go((1 << n)-1, 0)
    return best


def axial(rows):
    tails = rows[:, 24:].astype(np.int64)
    return ((tails*tails).sum(1) == 64) & (np.count_nonzero(tails, axis=1) == 1)


def certify(d, cert):
    _, pin, f, den = load(d, cert)
    pin = pin.astype(np.int64)
    heads = np.flatnonzero(axial(pin))
    phases, freq = np.unique(pin[heads, 24:], axis=0, return_counts=True)
    assert len(phases) == 2*(d-24) and np.all(freq == 48)
    for t in phases:
        x = pin[(pin[:, 24:] == t).all(1), :24]
        assert len(x) == 48 and np.array_equal(x.T@x, 128*np.eye(24, dtype=np.int64))
        assert set(map(tuple, x)) == set(map(tuple, -x))
    with np.load(HERE/'data'/f'bank{d}.npz', allow_pickle=False) as a:
        p = a['points'].astype(np.int64)
        blockers = a['blockers']
        owner, weights, unit = a['owner'], a['charge'], int(a['unit'])
        ids, recorded = a['owner_indices'], a['caps']
    assert len(np.unique(p, axis=0)) == len(p)
    assert np.all((p*p).sum(1) == 128)
    assert np.all((weights >= 0) & (weights <= unit))
    assert np.all(weights[owner < 0] == 0)
    assert np.all(weights.sum(1, dtype=np.int64) == unit)
    h = axial(p)
    assert set(map(tuple, p[h, 24:])) == set(map(tuple, phases))
    q = p[~h]
    qb = blockers[~h]
    assert len(q) == len(owner) == len(weights)
    assert len(p) == {26: 35280, 27: 33648}[d]
    assert len(q) == {26: 4944, 27: 16912}[d]
    # Blocker completeness is unnecessary. Every retained charging edge must
    # be a genuine violation, and unused witnesses can only strengthen it.
    inverse = defaultdict(list)
    head = set(map(int, heads))
    for i, (row, claims) in enumerate(zip(q, owner)):
        use = [int(j) for j in claims if j >= 0]
        assert len(set(use)) == len(use)
        assert set(use) == (set(map(int, qb[i]))-{-1}-head)
        for y, z in zip(claims, weights[i]):
            if y < 0:
                continue
            j = int(y)
            assert j < len(pin)+len(f) and j not in head
            if j < len(pin):
                assert int(row@pin[j]) > 64
            else:
                k = j-len(pin)
                assert int(row@f[k]) > 64*int(den[k])
            inverse[j].append((i, int(z)))
    assert list(sorted(inverse)) == list(ids)
    cap = []
    for j in ids:
        rr, vv = zip(*inverse[j])
        b = q[list(rr)]
        cap.append(max_clique_value(b@b.T <= 64, vv))
    assert cap == list(recorded)
    assert max(cap) <= unit
    print(f'{d}D: {len(p):,} total donors, {len(q):,} charged separately, '
          f'{len(inverse):,} charged owners, max charge {max(cap)}/{unit}, no positive trade')


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('--certificate26', type=Path)
    a.add_argument('--dimension', type=int, choices=(26, 27))
    opt = a.parse_args()
    if opt.dimension != 27 and not opt.certificate26:
        a.error('the 26D replay requires the pinned --certificate26')
    for d in ((opt.dimension,) if opt.dimension else (26, 27)):
        certify(d, opt.certificate26)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
