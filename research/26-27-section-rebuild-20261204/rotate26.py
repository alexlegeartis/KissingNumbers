"""Exact one- and two-donor audit over independent chamber reorientations."""

import argparse
from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from sections import embed, load_chart


def packed(a):
    return np.packbits(a, axis=1, bitorder='little').copy().view('<u8')


def scan(a):
    _, _, stock, ext, data, _ = load_chart(26, a.blocks, a.certificate)
    t = np.array(data['template_numerators_and_denominators'], dtype=np.int64)[:, :5]
    norm_t = (t*t).sum(1)
    menu = np.array([t[:, order]*sign for order in permutations(range(5))
                     for sign in product((-1, 1), repeat=5)])
    chart = np.load(a.run/'chart.npz', allow_pickle=False)
    assert np.array_equal(chart['blockers'], stock[20:244])
    shards = sorted(a.run.glob('rays_*.txt'))
    header = (a.run/'grid.input').read_text().splitlines()[0].split()
    assert int(header[2]) == 1 and len(shards) == (int(header[1])+1)**2
    rays, sk = [], []
    for f in shards:
        with f.open() as inp:
            for row in inp:
                x = tuple(map(int, row.split()))
                assert x[10] <= 1 and len(x) == 11+x[10]
                rays.append(x[:10])
                sk.append(x[11]+20 if x[10] else -1)
    v = np.array(rays, dtype=np.int64)
    skel = np.array(sk, dtype=np.int64)
    n = (v*v).sum(1)
    supports = data['five_coordinate_supports']
    mincosts = []
    for support in supports:
        # Minimizing over all orientations depends only on the multiset of
        # projected magnitudes and the norm before projection.
        keys, inv = np.unique(np.c_[np.sort(abs(v[:, support]), axis=1), n],
                              axis=0, return_inverse=True)
        mins = []
        for b in keys:
            dp = menu @ b[:5]
            mins.append(((dp > 0) & (4*dp*dp > b[5]*norm_t)).sum(1).min())
        mincosts.append(np.array(mins)[inv])
    mincost = sum(mincosts) + (skel >= 0)
    histogram = Counter(map(int, mincost))
    if np.any(mincost == 0):
        # No such candidate in the reported run. Preserve any one-point hit
        # for independent exact reconstruction before announcing a bound.
        idx = np.flatnonzero(mincost == 0)[0]
        print(json.dumps({'possible_single_insertion': v[idx].tolist()}))
        return
    v, n, skel = v[mincost <= 1], n[mincost <= 1], skel[mincost <= 1]
    choices, free, at_most_one, some_free = [], [], [], []
    tf = menu.reshape(-1, 5).astype(np.float32)
    for support in supports:
        m = np.empty((len(v), len(menu)), dtype=np.uint32)
        for start in range(0, len(v), 128):
            end = min(start+128, len(v))
            x = v[start:end, support]
            # Integer multiply-adds are exact in this binary32 range.
            assert 5*int(abs(x).max())*int(abs(menu).max()) < 2**24
            dp = (x.astype(np.float32) @ tf.T).astype(np.int32).reshape(-1, len(menu), 26)
            dp = dp.astype(np.int64)
            w = (dp > 0) & (4*dp*dp > n[start:end, None, None]*norm_t)
            m[start:end] = w.astype(np.uint32) @ (2**np.arange(26, dtype=np.uint32))
        choices.append(m)
        free.append(packed(m == 0))
        at_most_one.append(packed((m & (m-1)) == 0))
        some_free.append((m == 0).any(1))
    surviving = [0]*5
    for payer in range(-1, 4):
        others = [j for j in range(4) if j != payer]
        pool = np.flatnonzero(np.all(np.array([some_free[j] for j in others]), axis=0)
                              & ((skel < 0) if payer >= 0 else True))
        for i in pool:
            js = pool[pool > i]
            z = v[js] @ v[i]
            js = js[(z <= 0) | (4*z*z <= n[i]*n[js])]
            if payer < 0 and skel[i] >= 0:
                js = js[(skel[js] < 0) | (skel[js] == skel[i])]
            for j in others:
                js = js[np.any(free[j][i] & free[j][js], axis=1)]
            if payer >= 0:
                js = js[np.any(at_most_one[payer][i] & at_most_one[payer][js], axis=1)]
            surviving[payer+1] += len(js)
            for h in js:
                fits = []
                for j, b in enumerate(choices):
                    m = b[i] | b[h]
                    opts = np.flatnonzero((m & (m-1)) == 0 if j == payer else m == 0)
                    if len(opts) == 0:
                        break
                    fits.append((opts[0], int(m[opts[0]])))
                if len(fits) == 4:
                    drop = sorted({int(k) for k in (skel[i], skel[h]) if k >= 0})
                    count = len(drop) + sum(bool(m) for _, m in fits)
                    assert count <= 1
                    ray = np.r_[np.delete(stock[:244], drop, axis=0),
                                *(embed(menu[o, [not (m>>j)&1 for j in range(26)]], s, 10)
                                  for (o, m), s in zip(fits, supports)), v[[i, h]]]
                    np.save(a.run/'improved_section.npy', ray)
                    print(json.dumps({'candidate_total': ext+len(ray)}))
                    return
    result = {'rays_with_at_most_one_tetrad_blocker': len(rays),
              'minimum_toll_histogram': dict(sorted(histogram.items())),
              'pairs_passing_prechecks_by_payer': surviving, 'gain': 0}
    print(json.dumps(result, sort_keys=True))
    (a.run/'rotate.json').write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('certificate', type=Path)
    ap.add_argument('blocks', type=Path)
    ap.add_argument('run', type=Path)
    scan(ap.parse_args())
