"""Enumerate a six-dimensional rational polytope by successive cuts."""

from itertools import product
import numpy as np


def require(ok, label):
    if not ok:
        raise ValueError(label)


def vertices(cuts, extent=4):
    """Integer homogeneous coordinates, last entry positive."""
    corners = np.array(list(product((-extent, extent), repeat=6)), dtype=np.int64)
    x = np.column_stack((corners, np.ones(64, dtype=np.int64)))
    e = np.eye(6, dtype=np.int64)
    box = np.column_stack((np.vstack([e, -e]), np.full(12, -extent)))
    tight = (box @ x.T == 0)
    for cut in cuts:
        require(int(np.abs(x).max()) < 2**23 and int(np.abs(cut).max()) < 2**10, 'range')
        vals = x @ cut
        if vals.max() <= 0:
            continue
        zero = (vals == 0)
        saved = (vals <= 0)
        require(saved.any(), 'empty intersection')
        plus, minus = np.flatnonzero(vals > 0), np.flatnonzero(vals < 0)
        if len(plus) > len(minus):
            plus, minus = minus, plus
        lo, hi = [], []
        for i in plus:
            inc = tight[tight[:, i]]
            candidates = minus[inc.sum(axis=0)[minus] >= 5]
            for j in candidates:
                shared = inc[inc[:, j]]
                if np.count_nonzero(shared.all(axis=0)) == 2:
                    lo.append(i)
                    hi.append(j)
        cross = x[lo]*vals[hi,None] - x[hi]*vals[lo,None]
        if len(lo):
            cross //= (np.gcd.reduce(cross, axis=1)*np.sign(cross[:, -1]))[:,None]
        x = np.vstack([x[saved], cross])
        tight = np.vstack([np.column_stack([tight[:, saved], tight[:, lo] & tight[:, hi]]),
                           np.r_[zero[saved], np.ones(len(lo), dtype=bool)]])
    require((x[:, -1] > 0).all() and (np.abs(x[:, :-1]) < extent*x[:, -1:]).all(),
            'artificial box active')
    return x
