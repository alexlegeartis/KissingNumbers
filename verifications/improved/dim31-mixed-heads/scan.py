"""Enumerate the (32,32,64) layer against a fixed configuration, using NumPy."""
import argparse
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'common'))
from leech import build

I = np.array([0, 2, 4, 5, 6, 10, 11, 23])
J = np.setdiff1d(np.arange(24), I)
LOCAL = {28: 'dim28-takhanov-root-exchange/data/coordinates28_223528.npz',
         31: 'dim29-31-antipodal-recombination/data/coordinates31_251536.npz'}


def stock(d, folder):
    if d in LOCAL:
        with np.load(HERE.parent / LOCAL[d], allow_pickle=False) as data:
            return data['points'].astype(np.int16), []
    sys.path.insert(0, str(ROOT / 'research' / '26-30-switch-families-20261212'))
    from families import load
    return load(d, folder)


def tails(k):
    for size, coefficient in [(1, 8), (4, 4)]:
        for idx in combinations(range(k), size):
            for signs in product((-coefficient, coefficient), repeat=size):
                t = np.zeros(k, dtype=np.int16)
                t[list(idx)] = signs
                yield t


def heads():
    shell = 2 * build().astype(np.int16)
    a = shell[:, I]
    u = np.unique(a[(a*a).sum(1) == 32], axis=0)
    v = shell[~a.any(1)][:, J] // 2
    if len(u) != 240 or len(np.unique(v, axis=0)) != 4320:
        raise ValueError('Wrong shell or octad')
    if not all(((x*x).sum(1) == 32).all() for x in (u, v)):
        raise ValueError('Wrong squared norm')
    return u, v


def screen(x, u, v):
    """For each group (a,t) keep max b·v over its actual complementary heads."""
    d = x.shape[1]
    y = x[x[:, 24:].any(1)]
    groups, ix = np.unique(y[:, np.r_[I, 24:d]], axis=0, return_inverse=True)
    order = ix.ravel().argsort()
    starts = np.r_[0, np.cumsum(np.bincount(ix.ravel()))]
    b = y[order][:, J].astype(np.float32)
    limits = np.empty((len(groups), len(v)), dtype=np.int16)
    # All products and partial sums have absolute value <= 128 by Cauchy.
    vt = v.T.astype(np.float32)
    for begin in range(0, len(groups), 128):
        end = min(begin + 128, len(groups))
        block = b[starts[begin]:starts[end]] @ vt
        bounds = np.maximum.reduceat(block, starts[begin:end] - starts[begin], axis=0)
        limits[begin:end] = 64 - bounds
    base = u @ groups[:, :8].T
    tight = limits.min(1)
    limits -= tight[:, None]
    for t in tails(d-24):
        # A group can reject a candidate only if its bound is exceeded
        # for at least one of the 4320 possible v.
        slack = tight - groups[:, 8:] @ t
        for a, fixed in zip(u, base):
            active = np.flatnonzero(fixed > slack)
            allowed = np.ones(len(v), dtype=bool)
            for k in active:
                allowed &= limits[k] >= fixed[k] - slack[k]
                if not allowed.any():
                    break
            for b0 in v[allowed]:
                point = np.empty(d, dtype=np.int16)
                point[I], point[J], point[24:] = a, b0, t
                yield point


def scan(d, folder, u, v):
    x, rays = stock(d, folder)
    found = []
    for p in screen(x, u, v):
        # Final independent checks include the entire equator and all 26D rays.
        if (x @ p > 64).any():
            continue
        for r in rays:
            a = sum(int(s)*int(t) for s, t in zip(r, p))
            if a > 0 and a*a > 32*sum(int(s)**2 for s in r):
                break
        else:
            found.append(p)
    tested = len(u)*len(v)*len(list(tails(d-24)))
    print(f'{d}D  {tested:,} candidates  {len(found)} admissible individually', flush=True)
    return np.asarray(found, dtype=np.int16).reshape(-1, d)


def direct_extensions(free):
    """Each distinct (octad,tail) allows exactly one opposite pair at most."""
    _, labels = np.unique(free[:, np.r_[I, 24:31]], axis=0, return_inverse=True)
    labels = labels.ravel()
    same = labels[:, None] == labels[None, :]
    gram = free @ free.T
    if gram[~same].max() > 64:
        raise ValueError('Different groups conflict')
    # The common part has squared norm 96. Two rows in one group
    # require product <= -32 in J, forcing opposite J projections.
    ways = []
    for group in np.unique(labels):
        sub = gram[labels == group][:, labels == group]
        ways.append(int((sub <= 64).sum()) // 2)
    if sorted(ways) != [10, 10, 16, 16]:
        raise ValueError('Unexpected groups of complementary pairs')
    print(f'31D  at most {2*len(ways)} simultaneous additions, '
          f'with {np.prod(ways):,} choices attaining that size')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dimensions', nargs='*', type=int, default=[31])
    parser.add_argument('--inputs', type=Path, default=Path.cwd())
    args = parser.parse_args()
    u, v = heads()
    for d in args.dimensions:
        if not 26 <= d <= 31:
            parser.error('Choose dimensions from 26 through 31.')
        free = scan(d, args.inputs, u, v)
        if len(free) != (108 if d == 31 else 0):
            raise ValueError('Unexpected number of individually admissible rows')
        if d == 31:
            direct_extensions(free)


if __name__ == '__main__':
    main()
