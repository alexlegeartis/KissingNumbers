"""Exact 26D obstruction to one new antipodal pair and common component spins."""

import argparse
from collections import Counter
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix

from verify_atlas import atlas
from verify import HERE
sys.path.insert(0, str(HERE.parent / '26-27-coupled-rebuild-20261204'))
from native import load


def group_max(x, part):
    order = np.argsort(part)
    labels, starts = np.unique(part[order], return_index=True)
    assert np.array_equal(labels, np.arange(len(labels)))
    return np.maximum.reduceat(x[order], starts, axis=0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('certificate26', type=Path)
    args = p.parse_args()
    s, old, rational, den = load(26, args.certificate26)
    tail2 = (old[:,24:]**2).sum(1)
    mids = old[tail2 == 32]
    plus = mids[mids[:,24] > 0].astype('i8')
    class1 = (plus[:,25] < 0).astype('i4')
    b = plus[:, :24]
    assert len(plus) == 4416 and len(np.unique(b, axis=0)) == len(b)
    opposite = plus.copy()
    opposite[:,24:] *= -1
    assert len(mids) == 2*len(plus) and {tuple(r) for r in np.r_[opposite, plus]} == {tuple(r) for r in mids}
    assert np.all(np.abs(mids[:,24:]) == 4)
    bf = b.astype('f')
    # The body dots are exact integers in binary32 at this scale.
    n, labels = connected_components(csr_matrix(bf @ bf.T > 32), directed=False)
    part = 2*labels + class1
    h = old[(tail2 != 0) & (tail2 != 32)].astype('i8')
    hdot = group_max(b @ h[:, :24].T, part).reshape(n, 2, -1)
    tail = h[:, 24:]
    axis = [((tail**2).sum(1) == 64) & (np.abs(tail[:,i]) == 8) for i in range(2)]
    bounds = np.array([(64 - hdot[:,:,ax]).min(2) for ax in axis])
    # Within each component the two tail lines remain perpendicular. The
    # bound on x of one line and y of the other is a bound on the same
    # absolute coordinate. Both absolute coordinates must be at most four.
    assert np.all(np.minimum(bounds[0,:,0], bounds[1,:,1]) <= 32)
    assert np.all(np.minimum(bounds[1,:,0], bounds[0,:,1]) <= 32)
    count = Counter()
    frozen = {tuple(r[:24]) for r in old[tail2 == 0]}
    present = np.array([tuple(r) in frozen for r in s])
    a, e = atlas()
    eligible = present[e].sum(1) <= 1
    a = a[eligible].astype('i8')
    aux = np.r_[h, rational].astype('i8')
    den = np.r_[np.ones(len(h), dtype='i8'), den]
    for i in range(0, len(a), 128):
        w = a[i:i+128]
        dots = (bf @ w.astype('f').T).astype('i8')
        over = (dots > 64).any(0)
        count['body above'] += np.count_nonzero(over)
        guard = (w @ aux[:,:24].T > 64*den).any(1) & ~over
        count['auxiliary body above'] += np.count_nonzero(guard)
        cap = 64 - group_max(dots[:, ~(over | guard)], part).reshape(n, 2, -1)
        # The two diagonal projections have fixed squared sum 32^2 for
        # every new tail of squared norm 32. Swapping the lines does not
        # change the sum of squares of their upper bounds.
        miss = ((cap*cap).sum(1) < 1024).any(0)
        count['radius insufficient'] += np.count_nonzero(miss)
        count['unclassified'] += len(miss) - np.count_nonzero(miss)
    assert sum(count.values()) == len(a) and count['unclassified'] == 0
    print('components', sorted(Counter(np.bincount(labels)).items()))
    print(f'{len(a)} eligible bodies, exact exclusions {dict(count)}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
