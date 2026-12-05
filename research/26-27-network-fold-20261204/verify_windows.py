"""Verify bank geometry and the matching reduction, then build window input."""

import argparse
from pathlib import Path
import sys

import numpy as np

from verify import HERE, positive
sys.path.insert(0, str(HERE.parent / '26-27-coupled-rebuild-20261204'))
from native import load


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension', type=int, choices=(26, 27))
    p.add_argument('output', type=Path)
    p.add_argument('--certificate26', type=Path)
    args = p.parse_args()
    d = args.dimension
    if d == 26 and not args.certificate26:
        p.error('26D requires --certificate26')
    _, x, f, den = load(d, args.certificate26)
    source = np.r_[x, f].astype('i8')
    source_den = np.r_[np.ones(len(x), dtype='i8'), den]
    with np.load(HERE / 'data' / f'exchanges{d}.npz', allow_pickle=False) as z:
        a, b, q, cuts, c, match, owners = (
            z[key].astype('i8') for key in ('nums', 'radicals', 'dens', 'blockers', 'core', 'matched', 'owners'))
    assert np.all(q > 0) and np.all(q <= 101)
    assert np.all((a*a+2*b*b).sum(1) == 128*q*q) and np.all((a*b).sum(1) == 0)
    assert len(np.unique(np.c_[a,b,q], axis=0)) == len(a)
    is_cut = cuts >= 0
    rows, ci = np.where(is_cut)
    old = cuts[rows, ci]
    assert np.all(old < len(source)) and np.all(is_cut.any(1))
    dot_a = (a[rows]*source[old]).sum(1) - 64*q[rows]*source_den[old]
    dot_b = (b[rows]*source[old]).sum(1)
    assert np.all(positive(dot_a, dot_b, 2))
    # No listed donor can duplicate a source row. Such a duplicate would have
    # its own identical row in the price list when pricing is complete. Check
    # against the entire source independently of that assumption.
    rational = (b == 0).all(1)
    g = np.gcd.reduce(np.abs(np.c_[source, source_den]), axis=1)
    stock = {tuple(r) for r in np.c_[source, source_den]//g[:,None]}
    ar = np.c_[a[rational], q[rational]]
    ar //= np.gcd.reduce(np.abs(ar), axis=1)[:,None]
    assert not any(tuple(r) in stock for r in ar)
    assert np.array_equal(c, np.unique(c)) and np.all((c >= 0) & (c < len(a)))
    assert np.array_equal(owners, np.unique(cuts[c][cuts[c] >= 0]))
    outside = np.ones(len(a), dtype=bool)
    outside[c] = False
    matches = match[outside]
    assert len(np.unique(matches)) == len(matches) and not np.isin(matches, owners).any()
    assert np.all((cuts[outside] == matches[:,None]).any(1)) and np.all(matches >= 0)
    # Each selected exterior donor has a distinct mandatory deletion not
    # used by any core donor. It cannot contribute net gain.
    as_row = np.zeros((len(c), 60), dtype='<i4')
    as_row[:, :d], as_row[:, 27:27+d], as_row[:,54], as_row[:,55] = a[c],b[c],q[c],c
    window_cuts = cuts[c].copy()
    good = window_cuts >= 0
    window_cuts[good] = np.searchsorted(owners, window_cuts[good])
    with args.output.open('wb') as f:
        np.array([d, len(owners), len(c), cuts.shape[1]],dtype='<i4').tofile(f)
        owners.astype('<i4').tofile(f)
        as_row.tofile(f)
        window_cuts.astype('<i4').tofile(f)
    print(f'{d}D verified {len(a)} donors, {len(c)} in the core, {len(owners)} price rows, {len(old)} conflicts')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
