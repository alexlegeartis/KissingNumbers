"""Check small simultaneous blocker releases for the low-tail donor screen."""

import argparse
import collections
from pathlib import Path

import numpy as np


def clique(edges, candidates, size):
    if not size:
        return []
    while candidates.bit_count() >= size:
        bit = candidates & -candidates
        candidates ^= bit
        row = bit.bit_length()-1
        tail = clique(edges, candidates & edges[row], size-1)
        if tail is not None:
            return [row, *tail]
    return None


def search(a):
    with np.load(a.stock, allow_pickle=False) as z:
        x, f, den = z['points'], z['frac'], z['den']
    d = x.shape[1]
    raw = np.fromfile(a.donors, dtype=np.int32).reshape(-1, a.width)
    q = 2*raw[:, :d]
    assert np.all((q*q).sum(1) == 128)
    costs = [tuple(sorted(map(int, row[29:29+row[27]]))) for row in raw]
    if a.full_prices:
        # Integer sums at <= 128 are exact in binary32.  Apply this check to
        # all submitted survivors, not to rows rejected by the cutoff.
        z = x.astype(np.float32).T
        for i in range(0, len(q), 128):
            v = q[i:i+128].astype(np.float32) @ z
            for j, r in enumerate(v):
                assert tuple(np.flatnonzero(r > 64)) == costs[i+j]
    buckets = collections.defaultdict(list)
    same = 0
    for p, k in enumerate(costs):
        if any(np.array_equal(q[p], x[j]) for j in k):
            same += 1
            continue
        tail = np.flatnonzero(f @ q[p].astype(np.int64) > 64*den)
        buckets[(*k, *(len(x)+int(j) for j in tail))].append(p)
    print(d, 'rows', len(q), 'same', same, 'novel', len(q)-same,
          'price histogram', dict(collections.Counter({k: sum(len(v) for e,v in buckets.items() if len(e)==k)
                                                       for k in sorted(set(map(len, buckets)))})), flush=True)
    if () in buckets:
        print('Unpaid donor', q[buckets[()][0]])
        return
    inverse = collections.defaultdict(set)
    for key in buckets:
        for p in key:
            inverse[p].add(key)
    windows = set(buckets)
    for key in buckets:
        for p in key:
            for k in inverse[p]:
                s = set(key) | set(k)
                if len(s) <= 8:
                    windows.add(tuple(sorted(s)))
    tested = 0
    for w in sorted(windows, key=lambda x: (len(x), x)):
        s = set(w)
        ids = sorted({v for p in w for e in inverse[p] if set(e) <= s for v in buckets[e]})
        if len(ids) <= len(w):
            continue
        tested += 1
        graph = q[ids] @ q[ids].T <= 64
        edges = [sum(1 << int(j) for j in np.flatnonzero(r)) for r in graph]
        chosen = clique(edges, (1 << len(ids))-1, len(w)+1)
        if chosen is not None:
            print('Positive trade', w, [ids[z] for z in chosen])
            np.savez_compressed(a.output, removed=w, added=q[np.asarray(ids)[chosen]])
            return
    print('windows', len(windows), 'clique tests', tested, 'gain', 0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock', type=Path)
    p.add_argument('donors', type=Path)
    p.add_argument('--output', type=Path, default=Path('positive_trade.npz'))
    p.add_argument('--full-prices', action='store_true')
    p.add_argument('--width', type=int, choices=(37, 41), default=41)
    search(p.parse_args())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
