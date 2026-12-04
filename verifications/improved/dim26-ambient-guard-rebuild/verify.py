"""Reconstruct and exactly check the 201,214-point 26D kissing code."""
import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'common'))
from leech import build

SOURCE_SHA256 = '35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec'
KERNEL = (0, 2, 4, 5, 6, 10, 11, 23, 24, 25)


def read_source():
    path = HERE / 'data/takhanov26.npz'
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError('Wrong pinned Takhanov certificate')
    shell = 2 * build().astype('i8')
    shell = shell[np.lexsort(shell.T[::-1])]
    assert shell.shape == (196560, 24) and ((shell*shell).sum(1) == 128).all()
    with np.load(path, allow_pickle=False) as z:
        drop = z['deleted_leech_indices']
        assert drop.shape == (4480,) and len(np.unique(drop)) == 4480
        assert np.all((0 <= drop) & (drop < len(shell)))
        leech = np.pad(np.delete(shell, drop, axis=0), ((0, 0), (0, 2)))
        x = np.r_[leech, z['added_integer']].astype('i8')
        rational = z['fraction_numerators'].astype('i8')
        den = z['fraction_denominators'].astype('i8')
    assert x.shape == (201108, 26) and rational.shape == (104, 26)
    assert np.all((x*x).sum(1) == 128) and np.all(den > 0)
    assert np.all((rational*rational).sum(1) == 128*den**2)
    return x, rational, den


def check(full=False, export=None, data='exchange.npz', expected=201214):
    x, rational, den = read_source()
    with np.load(HERE / 'data' / data, allow_pickle=False) as z:
        old_idx, y0 = z['remove'], z['integer_rays']
    assert old_idx.ndim == 1 and old_idx.dtype.kind in 'iu'
    assert len(np.unique(old_idx)) == len(old_idx) and np.all((0 <= old_idx) & (old_idx < 201212))
    shell_indices = old_idx[old_idx < len(x)]
    assert np.all(shell_indices < 192080)
    outside = np.setdiff1d(np.arange(26), KERNEL)
    assert np.all(np.any(x[shell_indices][:, outside] != 0, axis=1))
    fixed = np.delete(x, shell_indices, axis=0)
    rm = old_idx[old_idx >= len(x)] - len(x)
    rational = np.delete(rational, rm, axis=0)
    den = np.delete(den, rm)
    assert (len(fixed), len(rational), len(y0)) == {
        'exchange.npz': (201074, 27, 113),
        'exchange_201213_a.npz': (201069, 0, 144),
        'exchange_201213_b.npz': (201050, 0, 163),
    }[data]
    assert y0.ndim == 2 and y0.shape[1] == 26 and y0.dtype.kind == 'i'
    # The changed-fixed dot products are exact int64 with explicit
    # intermediate absolute sum bound. Ray norms and ray-ray comparisons
    # use unbounded integers.
    y = y0.astype('i8')
    ya = y.astype(object)
    ymax = max(abs(v) for v in ya.flat)
    assert 26 * ymax * max(int(abs(fixed).max()), int(abs(rational).max(initial=0))) < 2**63
    norms = [int(u @ u) for u in ya]
    assert min(norms) > 0
    limits = np.array([isqrt(32 * n) for n in norms], dtype='i8')
    for lo in range(0, len(fixed), 2048):
        if not np.all(y @ fixed[lo:lo+2048].T <= limits[:, None]):
            raise ValueError('A changed ray conflicts with a retained row')
    if len(rational):
        lim_rat = np.array([[isqrt(32*n*int(q)**2) for q in den] for n in norms], dtype='i8')
        if not np.all(y @ rational.T <= lim_rat):
            raise ValueError('A changed ray conflicts with a retained rational row')
    for i, u in enumerate(ya):
        for j in range(i):
            p = int(u @ ya[j])
            if p > 0 and 4*p*p > norms[i]*norms[j]:
                raise ValueError(f'Conflicting changed rays {(i,j)}')
    fixed_pairs = 0
    keep = len(fixed) + len(rational)
    if full:
        # The retained coordinates are integers with squared norm 128,
        # so products and partial sums fit exactly in IEEE binary32 by
        # Cauchy-Schwarz, irrespective of the accumulation order.
        f = fixed.astype(np.float32)
        for start in range(0, len(f), 384):
            end = min(start + 384, len(f))
            g = f[start:end] @ f[:end].T
            g[np.arange(end-start), np.arange(start,end)] = 0
            if g.max() > 64:
                raise ValueError('A retained-retained pair violates the bound')
        exact = rational @ rational.T
        np.fill_diagonal(exact, 0)
        if not np.all(exact <= 64*den[:,None]*den):
            raise ValueError('Conflicting retained rational rows')
        for lo in range(0, len(fixed), 2048):
            if not np.all(rational @ fixed[lo:lo+2048].T <= 64*den[:,None]):
                raise ValueError('A retained rational row conflicts with a retained integer row')
        fixed_pairs = keep*(keep-1)//2
    if export is not None:
        np.savez_compressed(export, fixed_integer=fixed, integer_rays=y,
                            fixed_numerators=rational, fixed_denominators=den)
    total = keep+len(y)
    assert total == expected
    return dict(dimension=26, total=total, fixed=keep, removed=len(old_idx),
                added=len(y), fixed_pairs=fixed_pairs,
                changed_pairs=keep*len(y)+len(y)*(len(y)-1)//2,
                proof='full exact pair replay' if full else 'exact exchange against pinned source')


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full', action='store_true', help='also audit every pair of retained rows')
    p.add_argument('--export', type=Path, help='optional self-contained exact coordinate archive')
    p.add_argument('--earlier', choices=('a', 'b'), help='replay one of the two precursor witnesses')
    a = p.parse_args()
    args = (f'exchange_201213_{a.earlier}.npz', 201213) if a.earlier else ('exchange.npz', 201214)
    print(json.dumps(check(a.full, a.export, *args), sort_keys=True))


if __name__ == '__main__':
    main()
