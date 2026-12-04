"""Reconstruct pinned 26D/27D kernel charts and export exact grid constraints."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'common'))
from leech import build

OCTAD = (0, 2, 4, 5, 6, 10, 11, 23)
BASE26 = '35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec'
BLOCK26 = '5018425664146ee2ace418021537b8b13863fc57c7dc64376ab6f9e811aa5162'
BASE27 = 'ad94d28223a03a19907c5c2f15cea02ae2f499d48e7c4f180c7196ba6ceca708'


def authenticate(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'wrong input hash: {path}')
    return path


def embed(rows, support, d):
    a = np.zeros((len(rows), d), dtype=np.int64)
    a[:, support] = rows
    return a


def primitive(a):
    return a // np.gcd.reduce(abs(a), axis=1)[:, None]


def shell():
    x = 2 * build().astype(np.int64)
    assert x.shape == (196560, 24) and np.all((x*x).sum(1) == 128)
    return x[np.lexsort(x.T[::-1])]


def load_chart(dim, blocks, cert26=None, tail_plane='01'):
    data = json.loads(authenticate(blocks, BLOCK26).read_text())
    f26 = np.array(data['frame_rows'], dtype=np.int64)
    assert np.array_equal(f26 @ f26.T, 128*np.eye(10, dtype=np.int64))
    assert tuple(data['kernel_coordinate_indices']) == (*OCTAD, 24, 25)
    if dim == 26:
        k, f, exterior_size = (*OCTAD, 24, 25), f26, 200864
        with np.load(authenticate(cert26, BASE26), allow_pickle=False) as z:
            x = np.concatenate((np.pad(np.delete(shell(), z['deleted_leech_indices'], axis=0),
                                       ((0, 0), (0, 2))), z['added_integer']))
            frac, den = z['fraction_numerators'], z['fraction_denominators']
        axes = np.r_[np.eye(10, dtype=np.int64), -np.eye(10, dtype=np.int64)]
        tetrads = [embed(list(itertools.product((-1, 1), repeat=4)), s, 10)
                   for s in data['four_coordinate_supports']]
        template = np.array(data['template_numerators_and_denominators'], dtype=np.int64)
        assert np.all((template[:, :5]**2).sum(1) == template[:, 5]**2)
        new = [embed(template[:, :5], s, 10) for s in data['five_coordinate_supports']]
        stock = primitive(np.concatenate([axes, *tetrads, *new]))
    else:
        k, exterior_size = (*OCTAD, 24, 25, 26), 209632
        f = np.zeros((11, 11), dtype=np.int64)
        f[:8, :8] = f26[:8, :8]
        i, j = (8+int(c) for c in tail_plane)
        h = 27-i-j
        f[i, i] = f[i, j] = f[j, i] = f[h, h] = 8
        f[j, j] = -8
        squared_frame = np.full(11, 128, dtype=np.int64)
        squared_frame[h] = 64
        assert np.array_equal(f @ f.T, np.diag(squared_frame))
        with np.load(authenticate(ROOT/'research/dim27_discrete_20261121/data/d27_coordinates.npz',
                                  BASE27), allow_pickle=False) as z:
            x = z['points'].astype(np.int64)
    outside = np.any(x[:, np.setdiff1d(np.arange(dim), k)] != 0, axis=1)
    assert np.count_nonzero(outside) == exterior_size
    assert np.all((x*x).sum(1) == 128)
    projected = x[outside][:, k] @ f.T
    assert np.all(projected % 32 == 0)
    p, multiplicity = np.unique(projected // 32, axis=0, return_counts=True)
    weights = np.ones(len(k), dtype=np.int64)
    if dim == 27:
        weights[h] = 2
        stock = primitive(x[~outside][:, k] @ f.T)
        axis = np.count_nonzero(stock, axis=1) == 1
        stock = np.r_[stock[axis], stock[~axis]]
        assert len(stock) == 476 and axis.sum() == 20 and p.shape == (2895, 11)
    else:
        assert not np.any(frac[:, np.setdiff1d(np.arange(dim), k)])
        assert np.all((frac[:, k]*frac[:, k]).sum(1) == 128*den*den)
        exact_stock = primitive(np.r_[x[~outside][:, k], frac[:, k]] @ f.T)
        assert set(map(tuple, exact_stock)) == set(map(tuple, stock)) and len(stock) == 348
        assert p.shape == (2601, 10)
    assert np.all((p*p*weights).sum(1) <= 16)
    n = (stock*stock*weights).sum(1)
    check = (stock*weights) @ p.T
    assert np.all((check <= 0) | (check*check <= 4*n[:, None]))
    check = (stock*weights) @ stock.T
    a, b = np.triu_indices(len(stock), 1)
    assert np.all((check[a, b] <= 0) | (4*check[a, b]**2 <= n[a]*n[b]))
    return p, multiplicity, stock, exterior_size, data, weights


def export_chart(a):
    if a.skeleton_only and (a.dim != 26 or a.paid):
        raise ValueError('skeleton-only mode uses the fixed 26D exterior')
    p, multiplicity, stock, outside, _, weights = load_chart(
        a.dim, a.blocks, a.certificate, a.tail_plane)
    cheap = (multiplicity == 2) if a.paid else np.zeros(len(p), dtype=bool)
    fixed = p[~cheap]
    mag, index, freqs = np.unique(abs(fixed), axis=0, return_inverse=True, return_counts=True)
    complete = freqs == 1 << np.count_nonzero(mag, axis=1)
    # Drop an unsigned check only when another complete signed orbit dominates it.
    mag_full = mag[complete]
    maximal = [not np.any(np.all(mag_full >= r, axis=1) & np.any(mag_full != r, axis=1))
               for r in mag_full]
    always, conditional = mag_full[maximal], fixed[~complete[index]]
    copies = np.repeat(p[cheap], multiplicity[cheap], axis=0)
    axes = 0 if a.paid else sum(1 << int(i) for i in np.unique(np.argmax(abs(stock[:20]), axis=1)))
    doubled = -1 if a.dim == 26 else int(np.argmax(weights))
    selected = stock if a.paid else stock[20:244] if a.skeleton_only else stock[20:]
    blockers = np.r_[selected, copies]
    scale = np.r_[(selected*selected*weights).sum(1), np.full(len(copies), 16)]
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out/'grid.input').open('w') as f:
        print(len(weights), a.height, a.cap, axes, doubled, file=f)
        for x in (always, conditional, np.c_[blockers, scale]):
            print(len(x), file=f)
            np.savetxt(f, x, fmt='%d')
    np.savez(a.out/'chart.npz', normals=p, multiplicity=multiplicity, stock=stock,
             immovable=stock[:20] if not a.paid else stock[:0], blockers=blockers,
             scale=scale, outside=outside, paid=a.paid, fixed=fixed, weights=weights)
    print(f'{outside} exterior, {len(stock)} kernel, {len(always)} unconditional, '
          f'{len(conditional)} signed conditions, {len(copies)} paid exterior rows')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('certificate', type=Path)
    ap.add_argument('blocks', type=Path)
    ap.add_argument('out', type=Path)
    ap.add_argument('--dim', type=int, choices=(26, 27), default=26)
    ap.add_argument('--tail-plane', choices=('01', '02', '12'), default='01')
    ap.add_argument('--height', type=int, default=5)
    ap.add_argument('--cap', type=int, default=7)
    ap.add_argument('--paid', action='store_true')
    ap.add_argument('--skeleton-only', action='store_true')
    export_chart(ap.parse_args())
