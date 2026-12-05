"""Certify arbitrary simultaneous trades from two enumerated donor banks."""

import argparse
from collections import Counter, defaultdict
from math import lcm
from pathlib import Path

import numpy as np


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


def read_donors(a, x, f, den):
    d = x.shape[1]
    found = {}
    same, stats = 0, []
    for path, width in ((a.low, a.low_width), (a.octad, 41)):
        raw = np.fromfile(path, dtype=np.int32).reshape(-1, width)
        q = 2*raw[:, :d]
        assert np.all((q*q).sum(1) == 128)
        seen = set()
        for p, r in enumerate(q):
            key = tuple(r)
            if key in seen:
                continue
            seen.add(key)
            rr = raw[p]
            assert rr[27] <= width-29
            costs = tuple(sorted(set(map(int, rr[29:29+rr[27]]))))
            assert len(costs) == rr[27] and all(0 <= j < len(x) for j in costs)
            assert all(int(x[j] @ r.astype(np.int64)) > 64 for j in costs)
            if any(np.array_equal(r, x[j]) for j in costs):
                same += 1
                continue
            rat = np.flatnonzero(f @ r.astype(np.int64) > 64*den)
            needs = costs + tuple(len(x)+int(j) for j in rat)
            assert needs and (key not in found or found[key] == needs)
            found[key] = needs
        stats.append(len(seen))
    rows = np.array(list(found), dtype=np.int64)
    return rows, list(found.values()), same, stats


def peel_incompatible_owner_cliques(rows, need, inverse):
    # If all live neighbors of an owner are mutually incompatible, charge
    # that owner at most once and pass only the other donors to the next step.
    inverse = {j: set(v) for j, v in inverse.items()}
    todo = list(sorted(inverse, key=lambda a: len(inverse[a]), reverse=True))
    used = {}
    while todo:
        j = todo.pop()
        g = inverse[j]
        if not g:
            continue
        q = rows[sorted(g)]
        if len(g) > 1 and np.any((q @ q.T)[np.triu_indices(len(q), 1)] <= 64):
            continue
        used[j] = tuple(sorted(g))
        pending = set()
        for k in tuple(g):
            for i in need[k]:
                inverse[i].remove(k)
                if inverse[i]:
                    pending.add(i)
        todo.extend(sorted(pending, key=lambda a: len(inverse[a]), reverse=True))
    core = {j: sorted(v) for j, v in inverse.items() if v}
    return used, core


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock', type=Path)
    p.add_argument('low', type=Path)
    p.add_argument('octad', type=Path)
    p.add_argument('--low-width', type=int, default=41, choices=(37, 41))
    p.add_argument('--full-prices', action='store_true')
    p.add_argument('--peel', action='store_true', help='first assign disjoint pools to simple one-use owner charges')
    p.add_argument('--threshold-only', action='store_true', help='only decide whether any local maximum is above one')
    a = p.parse_args()
    with np.load(a.stock, allow_pickle=False) as z:
        x, f, den = z['points'], z['frac'], z['den']
    rows, need, old, scan = read_donors(a, x, f, den)
    hist = Counter(map(len, need))
    print(x.shape[1], 'screen survivors', scan, 'copies', old, 'novel', len(rows),
          'price histogram', dict(sorted(hist.items())), flush=True)
    if a.full_prices:
        # The integer absolute sums are much smaller than 2^24, so all
        # products and partial sums in this floating-point matrix are exact.
        e = x.astype(np.float32).T
        for i in range(0, len(rows), 128):
            q = rows[i:i+128].astype(np.float32) @ e
            for j, r in enumerate(q):
                assert tuple(np.flatnonzero(r > 64)) == tuple(k for k in need[i+j] if k < len(x))
    unit = lcm(*hist)
    inverse = defaultdict(list)
    for i, ids in enumerate(need):
        for j in ids:
            inverse[j].append(i)
    if a.peel:
        used, inverse = peel_incompatible_owner_cliques(rows, need, inverse)
        print('peeled', sum(map(len, used.values())), 'donors by', len(used), 'owners', flush=True)
    if not inverse:
        print('Certified no improvement for arbitrary joint trades from this bank.')
        return
    print('owner counts', len(inverse), 'maximum donor neighborhood', max(map(len, inverse.values())), flush=True)
    maxima = []
    for group in inverse.values():
        q = rows[group]
        allowed = q @ q.T <= 64
        maxima.append(max_clique_value(allowed, [unit//len(need[i]) for i in group],
                                      unit if a.threshold_only else None))
    print('owners', len(inverse), 'denominator', unit,
          'local attained weights' if a.threshold_only else 'local maxima', dict(sorted(Counter(maxima).items())), flush=True)
    offenders = sum(m > unit for m in maxima)
    if offenders:
        print('Uniform toll NOT certified. Overloaded owners', offenders, 'max', max(maxima))
    else:
        print('Certified no improvement for arbitrary joint trades from this bank.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
