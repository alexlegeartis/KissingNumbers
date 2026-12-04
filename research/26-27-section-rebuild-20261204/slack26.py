"""Verify a 201,212-point code with all 104 replacement points strictly free."""

import argparse
import json
from math import isqrt
from pathlib import Path

import numpy as np

from sections import authenticate, BASE26, BLOCK26, load_chart, shell
from pin27 import rank_mod


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('certificate', type=Path)
    ap.add_argument('blocks', type=Path)
    a = ap.parse_args()
    p, _, stock, ext, _, _ = load_chart(26, a.blocks, a.certificate)
    data = json.loads(Path(__file__).with_name('slack26.json').read_text())
    i, j = data['drop_kernel_range']
    assert (i, j) == (244, 348)
    v = np.array(data['ray_numerators'], dtype=np.int64)
    assert v.shape == (104, 10) and np.max(abs(v)) <= 10**7
    # Dot products fit in int64 at this scale. Squared comparisons can exceed
    # int64, so convert each operand to Python's arbitrary-precision integers.
    squared = list(map(int, (v*v).sum(1)))
    assert min(squared) > 0
    top, bot = 49801, 100000

    def compare(product, left_norm, right_norm):
        x = int(product)
        return x <= 0 or (bot*x)**2 <= top**2 * left_norm * right_norm

    other = stock[:i]
    exterior = v @ p.T
    dots = v @ other.T
    pairs = v @ v.T
    other_norms = list(map(int, (other*other).sum(1)))
    for r, n in enumerate(squared):
        # Every exterior row with projection p has the same dot with the
        # supported ray, and its projection is p/4 in unit normalization.
        assert all(compare(x, n, 16) for x in exterior[r])
        assert all(compare(x, n, m) for x, m in zip(dots[r], other_norms))
        assert all(compare(x, n, m) for x, m in zip(pairs[r, :r], squared[:r]))
    with np.load(authenticate(a.certificate, BASE26), allow_pickle=False) as z:
        body = np.delete(shell(), z['deleted_leech_indices'], axis=0)
    assert rank_mod(body[::512]) == 24
    f = np.array(json.loads(authenticate(a.blocks, BLOCK26).read_text())['frame_rows'],
                 dtype=np.int64)
    assert not np.any(f[8:, :8]) and rank_mod(f[8:, 8:]) == 2
    assert any(isqrt(n)**2 != n for n in squared)  # Irrational Gram with a fixed axis.
    assert ext+len(other)+len(v) == 201212
    assert 2*90 < 50000-top
    print(json.dumps({'verified_total': 201212, 'independently_movable_points': len(v),
                      'max_dot_involving_new_points': '49801/100000',
                      'independent_unit_sphere_chord_radius': '9/10000',
                      'dimension_of_open_family': len(v)*25}, sort_keys=True))


if __name__ == '__main__':
    main()
