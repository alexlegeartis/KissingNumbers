"""Prepare marked-orbit, dodecad, or pinned-stock search inputs in a scratch directory."""

import argparse
import collections
import itertools
from pathlib import Path
import sys

import numpy as np

from verify import build, golay

HERE = Path(__file__).resolve().parent
SCOPES = {'seven': tuple(range(7)), 'eight': (0, 2, 4, 5, 6, 10, 11, 23),
          'nine': tuple(range(9)), 'ten': tuple(range(10)),
          'dodecad': tuple(i for i in range(24) if 9174145>>i&1)}


def marked(directory):
    g = golay()
    for key, marks in SCOPES.items():
        with (directory / f'{key}.input').open('w') as f:
            print(len(marks), *marks, len(g), *g, file=f)


def catalogue(dim, dc, directory):
    g = golay()
    assert dc in g and dc.bit_count() == 12
    shell = build().astype(np.int16)
    i = [j for j in range(24) if (dc >> j) & 1]
    j = [j for j in range(24) if not ((dc >> j) & 1)]
    t = np.array(list(itertools.product(range(-4, 5), repeat=dim-24)), dtype=np.int16)
    tn = (t*t).sum(1)
    profiles = []
    for base in (0, 1, -1):
        for n in range(4):
            v = np.array(list(itertools.product([a for a in range(-4, 5) if a != base],
                                               repeat=n)), dtype=np.int16).reshape(-1, n) if n else np.empty((1, 0), dtype=np.int16)
            rem = 20-(12-n)*base*base-(v*v).sum(1)
            v = v[np.isin(rem, np.unique(tn))]
            for k in itertools.combinations(range(12), n):
                b = np.full((len(v), 12), base, dtype=np.int16)
                b[:, k] = v
                profiles.append(b)
    profiles = np.unique(np.concatenate(profiles), axis=0)
    hn = (profiles*profiles).sum(1)
    y = shell[:, i].astype(np.float32)
    q = shell[:, j].sum(1)
    own = (shell[:, j] == 1).all(1)
    assert own.sum() == 24
    old = np.pad(shell[own][:, i], ((0, 0), (0, dim-24)))
    ext = np.flatnonzero(~own)
    ext = ext[np.argsort(-q[ext]-np.abs(y[ext]).sum(1)*.25)]
    good, price, outside = [], [], []
    # Each binary32 operation here has an exact integer result at these sizes.
    for a in range(0, len(profiles), 1024):
        b = profiles[a:a+1024].astype(np.float32)
        idx = np.arange(len(b))
        cost = np.zeros(len(b), dtype=np.int32)
        for k in range(0, len(ext), 384):
            z = ext[k:k+384]
            cost += (b[idx] @ y[z].T + q[z] > 16).sum(1)
            keep = cost <= 2
            idx, cost = idx[keep], cost[keep]
            if not len(idx):
                break
        if len(idx):
            good.extend(a+idx)
            outside.extend(cost)
            price.extend((b[idx] @ y[own].T + 12 > 16).sum(1))
    print(dim, dc, len(profiles), collections.Counter(zip(price, outside)), flush=True)
    good = np.asarray(good)
    zero = [u for u, m, n in zip(good, price, outside) if m == n == 0]
    h = g[((g >> i[0]) & 1) == 0]
    name = f'{dim}_{dc}'
    with (directory / f'free_{name}.in').open('wb') as f:
        np.array([dim, len(zero), len(h)], dtype=np.int32).tofile(f)
        np.array(i+j, dtype=np.int32).tofile(f)
        h.astype(np.int32).tofile(f)
        for ix in zero:
            p = np.ones(24, dtype=np.int16)
            p[i] = profiles[ix]
            p.tofile(f)
            ta = t[tn == 20-hn[ix]]
            np.array([len(ta)], dtype=np.int32).tofile(f)
            np.pad(ta, ((0, 0), (0, 27-dim))).tofile(f)
    pool = []
    seen = set(map(tuple, old))
    for ix, toll in zip(good, outside):
        if toll:
            continue
        for tail in t[tn == 20-hn[ix]]:
            r = tuple(np.r_[profiles[ix], tail])
            if r not in seen:
                pool.append(r)
    with (directory / f'tile_{name}.bin').open('wb') as f:
        np.array([dim-12, len(old)+len(pool), len(old)], dtype=np.int32).tofile(f)
        np.pad(np.r_[old, pool], ((0, 0), (0, 28-dim))).astype(np.int16).tofile(f)


def octad_erased(dim, directory):
    g = golay()
    octads = [int(o) for o in g if int(o).bit_count() == 8]
    assert len(octads) == 759
    k = dim-24
    t = np.pad(4*np.r_[np.eye(k, dtype=np.int16), -np.eye(k, dtype=np.int16)],
               ((0, 0), (0, 3-k)))
    with (directory / f'free_{dim}_octad.in').open('wb') as f:
        np.array([dim, len(octads), len(g)], dtype=np.int32).tofile(f)
        np.arange(24, dtype=np.int32).tofile(f)
        g.astype(np.int32).tofile(f)
        for o in octads:
            ((o >> np.arange(24) & 1) == 0).astype(np.int16).tofile(f)
            np.array([len(t)], dtype=np.int32).tofile(f)
            t.tofile(f)


def pinned(dim, cert, directory):
    sys.path.insert(0, str(HERE.parent / '26-27-coupled-rebuild-20261204'))
    from native import load
    shell, pin, frac, den = load(dim, cert)
    lut = {tuple(row): idx for idx, row in enumerate(shell)}
    source = np.full(len(shell), -1, dtype=np.int32)
    added = []
    for idx, row in enumerate(pin):
        parent = lut.get(tuple(row[:24])) if not np.any(row[24:]) else None
        if parent is None:
            added.append(idx)
        else:
            source[parent] = idx
    assert np.count_nonzero(source >= 0)+len(added) == len(pin)
    g = golay()
    sg = (1-2*((g[:, None] >> np.arange(24)) & 1)).astype(np.int16)
    odd = np.array([[source[lut[tuple(p)]] for p in 2*sg*(1-4*v)]
                    for v in np.eye(24, dtype=np.int16)], dtype=np.int32).T.copy()
    with (directory / f'source_{dim}.bin').open('wb') as f:
        np.array([dim, len(added), len(g)], dtype=np.int32).tofile(f)
        np.array(added, dtype=np.int32).tofile(f)
        pin[added].astype(np.int16).tofile(f)
        odd.tofile(f)
        sg.tofile(f)
    np.savez_compressed(directory / f'source_{dim}_audit.npz', points=pin, frac=frac, den=den)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination', type=Path)
    p.add_argument('--catalogue', type=int, choices=(26, 27))
    p.add_argument('--dodecad', type=int, default=9174145, choices=(9174145, 5529194))
    p.add_argument('--pinned', type=int, choices=(26, 27))
    p.add_argument('--certificate26', type=Path)
    p.add_argument('--partial', type=int, choices=(26, 27))
    p.add_argument('--octad-erased', type=int, choices=(26, 27))
    a = p.parse_args()
    a.destination.mkdir(parents=True, exist_ok=True)
    if a.catalogue:
        catalogue(a.catalogue, a.dodecad, a.destination)
    if a.pinned:
        if a.pinned == 26 and not a.certificate26:
            p.error('--pinned 26 needs --certificate26')
        pinned(a.pinned, a.certificate26, a.destination)
    if a.partial:
        import json
        items = json.loads((HERE/'witnesses.json').read_text())
        item, = [v for v in items if v['dimension'] == a.partial and v['dodecad'] == a.dodecad]
        dim, dc = a.partial, a.dodecad
        i = [j for j in range(24) if dc>>j&1]
        j = [j for j in range(24) if not (dc>>j&1)]
        g = golay()
        h = g[((g >> i[0]) & 1) == 0]
        z = np.asarray(item['donors'], dtype=np.int16)
        with (a.destination / f'tile_{dim}_{dc}_partial.bin').open('wb') as f:
            np.array([len(z), 24+len(z), dim-24], dtype=np.int32).tofile(f)
            np.array(i+j, dtype=np.int32).tofile(f)
            h.astype(np.int32).tofile(f)
            np.pad(z, ((0, 0), (0, 28-dim))).tofile(f)
            np.zeros(len(z), dtype=np.int32).tofile(f)
    if a.octad_erased:
        octad_erased(a.octad_erased, a.destination)
    if not any((a.catalogue, a.pinned, a.partial, a.octad_erased)):
        marked(a.destination)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
