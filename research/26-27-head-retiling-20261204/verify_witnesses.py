"""Check every changed point of the two equal-cardinality axial retilings."""

import argparse
from math import gcd
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load


def count_unpaired(x):
    p = set(map(tuple, x))
    return sum(tuple(-u for u in row) not in p for row in p)


def certify(d, cert, dest):
    _, pin, f, den = load(d, cert)
    with np.load(HERE/'data'/f'retiling{d}.npz', allow_pickle=False) as a:
        idx, new = a['delete'], a['added'].astype(np.int64)
        n, changed, expected = int(a['total']), int(a['changed']), int(a['unpaired'])
    assert np.array_equal(idx, np.flatnonzero((pin[:, 24:]**2).sum(1) == 64))
    assert np.array_equal(np.unique(new[:, 24:], axis=0, return_counts=True)[1],
                          np.full(2*(d-24), 48))
    fixed = np.delete(pin, idx, axis=0)
    assert len(np.unique(new, axis=0)) == len(new)
    assert np.all((new*new).sum(1) == 128)
    assert np.max(np.triu(new @ new.T, 1)) <= 64
    for i in range(0, len(new), 32):
        x = new[i:i+32].astype(np.float32)
        # Every product and partial sum is a small representable integer.
        assert np.max(x@fixed.astype(np.float32).T) <= 64
    assert np.all(new@f.T <= 64*den)
    joined = np.r_[fixed, new]
    assert len(joined)+len(f) == n == {26: 201212, 27: 210108}[d]
    oldset, newset = set(map(tuple, pin)), set(map(tuple, joined))
    assert len(newset) == len(pin) == len(oldset)
    assert len(newset-oldset) == len(oldset-newset) == changed == 128
    rat = set()
    for r, k in zip(f, den):
        assert np.any(r % k)
        g = gcd(int(k), *map(int, r))
        rat.add((*map(int, r//g), int(k)//g))
    unpaired_rat = sum((*(-v for v in q[:-1]), q[-1]) not in rat for q in rat)
    before, after = count_unpaired(pin), count_unpaired(joined)
    assert before == 180 and after == expected == 292
    print(f'{d}D: {n:,} points, {changed} replaced; unpaired '
          f'{before+unpaired_rat} -> {after+unpaired_rat}.')
    if dest:
        np.savez_compressed(dest/f'retiling{d}_{n}.npz', integer=joined.astype(np.int16),
                            fraction_numerators=f, fraction_denominators=den)


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('--certificate26', type=Path)
    a.add_argument('--dimension', type=int, choices=(26, 27))
    a.add_argument('--output', type=Path)
    opts = a.parse_args()
    if opts.dimension != 27 and not opts.certificate26:
        a.error('26D requires its pinned --certificate26')
    if opts.output:
        opts.output.mkdir(parents=True, exist_ok=True)
    for d in ((opts.dimension,) if opts.dimension else (26, 27)):
        certify(d, opts.certificate26, opts.output)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
