"""Exact 26D equal-size construction with 8,192 midpoint and 104 chamber replacements."""

import argparse
import importlib.util
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from paths import ROOT
from native import load
from sections import authenticate, BASE26, BLOCK26


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('certificate', type=Path)
    p.add_argument('blocks', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--full', action='store_true', help='check every integer pair independently')
    a = p.parse_args()
    m = json.loads(authenticate(a.blocks, BLOCK26).read_text())
    frame = np.array(m['frame_rows'], dtype=np.int64)
    assert np.array_equal(frame @ frame.T, 128*np.eye(10, dtype=np.int64))
    k = m['kernel_coordinate_indices']
    _, upper, frac, den = load(26, a.certificate)
    with np.load(authenticate(a.certificate, BASE26), allow_pickle=False) as archive:
        mid = archive['added_integer'][archive['midpoint_rows']]
    assert mid.shape == (8832, 26)
    representatives = mid[mid[:, 24] > 0]
    assert len(representatives) == 4416
    b = representatives[:, :24].astype(np.float32)
    # The additions and products are small integers, so binary32 is exact.
    ij = np.where(b @ b.T > 32)
    edges = csr_matrix((np.ones(len(ij[0]), dtype=np.int8), ij), shape=(len(b), len(b)))
    num, mark = connected_components(edges, directed=False)
    sizes = np.bincount(mark)
    assert num == 18 and sorted(sizes.tolist()) == [4]*16+[256, 4096]
    half = representatives[mark == sizes.argmax()]
    other = half.copy()
    other[:, 24:] *= -1
    remove = set(map(tuple, np.r_[half, other]))
    assert len(remove) == 8192
    old = upper[[tuple(q) not in remove for q in upper]]
    added = np.r_[half, other]
    added[:, 25] *= -1
    assert not (set(map(tuple, old)) & set(map(tuple, added)))
    assert ((added.astype(np.int64)**2).sum(1) == 128).all()
    fixed, new = old.astype(np.float32), added.astype(np.float32)
    checked = 0
    for pos in range(0, len(new), 128):
        rows = new[pos:pos+128]
        assert (rows @ fixed.T <= 64).all()
        g = rows @ new[pos:].T
        assert (np.triu(g, k=1) <= 64).all()
        checked += len(rows)*(len(old)+len(new)-pos) - len(rows)*(len(rows)+1)//2
    assert checked == len(old)*8192 + 8192*8191//2
    integers = np.r_[old, added]
    data = ROOT/'research/26-27-section-rebuild-20261204/slack26.json'
    q = np.array(json.loads(data.read_text())['ray_numerators'], dtype=np.int64)
    assert q.shape == (104, 10) and np.max(np.abs(q)) <= 10**7
    # Reflect the entire movable chamber witness on the same tail coordinate.
    raw = q @ frame
    raw[:, -1] *= -1
    q = raw @ frame.T
    assert not (q % 128).any()
    q //= 128
    int_projections = integers[:, k].astype(np.int64) @ frame.T
    assert not (int_projections % 32).any()
    P = np.unique(int_projections//32, axis=0)
    dot = q @ P.T
    gram = q @ q.T
    norms = list(map(int, np.diag(gram)))
    assert min(norms) > 0 and np.max(abs(q)) <= 10**7
    denmax, nummax = 100000, 49801

    def compare(u, n, m):
        u = int(u)
        return u <= 0 or (denmax*u)**2 <= nummax**2*n*m

    for i, n in enumerate(norms):
        assert all(compare(u, n, 16) for u in dot[i])
        assert all(compare(u, n, m) for u, m in zip(gram[i, :i], norms[:i]))
    # There is at least one irrational dot with a retained frame axis. The
    # original certificate's full normalized Gram matrix is rational.
    axis = np.zeros(26, dtype=np.int16)
    axis[k] = frame[0]
    m = next(i for i, n in enumerate(norms) if isqrt(n)**2 != n)
    j = int(np.flatnonzero(q[m])[0])
    axis[k] = frame[j]
    assert np.any(np.all(integers == axis, axis=1))
    original = frac[:, k]
    original = original // np.gcd.reduce(abs(original), axis=1)[:, None]
    new_dirs = q @ frame
    new_dirs = new_dirs // np.gcd.reduce(abs(new_dirs), axis=1)[:, None]
    assert not (set(map(tuple, original)) & set(map(tuple, new_dirs)))
    assert len(frac) == 104 and len(integers)+len(q) == 201212
    if a.output:
        np.savez_compressed(a.output, integer_rows=integers, normalized_rays=q,
                            kernel_coordinates=k, orthogonal_frame=frame)
    if a.full:
        external = ROOT/'verifications/improved/dim28-takhanov-root-exchange/verify.py'
        spec = importlib.util.spec_from_file_location('integer_geometry_replay', external)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        receipt = mod.integer_geometry(integers)
        assert receipt['maximum_inner_product'] == 64
        print(json.dumps(receipt, sort_keys=True))
    print(json.dumps({'total': 201212, 'new_integer_midpoints': len(added),
                      'new_movable_chamber_points': len(q), 'new_integer_unordered_pairs': checked,
                      'unit_dot_bound_involving_movable_chambers': '49801/100000',
                      'noncongruent_to_pinned_source': True}, sort_keys=True))


if __name__ == '__main__':
    main()
