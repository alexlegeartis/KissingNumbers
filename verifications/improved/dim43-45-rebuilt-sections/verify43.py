"""Recount the 438 affine families and exclude every forbidden difference."""
import argparse
import importlib.util
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'dim41-43-affine-sections'
spec = importlib.util.spec_from_file_location('affine', PREVIOUS / 'verify.py')
affine = importlib.util.module_from_spec(spec)
spec.loader.exec_module(affine)


def verify(workers, compiler):
    with np.load(HERE/'heads43.npz', allow_pickle=False) as data:
        assert all(data[k].dtype == np.dtype('int64') for k in data)
        g, residues, r, h, w = [data[k] for k in ('gram', 'residues', 'radii', 'heads', 'populations')]
        d = int(data['denominator'])
    with np.load(PREVIOUS/'configuration_43.npz', allow_pickle=False) as parent:
        assert np.array_equal(g, parent['gram'])
    assert g.shape == (40, 40) and np.array_equal(g, g.T)
    assert np.abs(g).max() < 2**20 and not (g.diagonal() % 2).any()
    assert affine.load_module(affine.AFFINE/'verify.py').positive_definite(g) == 6561
    assert residues.shape == (438, 40) and np.all((0 <= residues) & (residues < 3))
    assert not (residues @ g % 3).any()
    assert d == 300000000 and h.shape == (438, 3) and affine.head_rank(h) == 3
    assert r.shape == w.shape == (438,) and np.all((0 < w) & (w < 2000000))
    assert set(r) == {10, 12, 14, 16, 18}
    table = {k: (int((r == k).sum()), int(w[r == k].sum())) for k in range(10, 19, 2)}
    assert table == {10: (277, 4638), 12: (103, 50985), 14: (45, 413100),
                     16: (12, 1389900), 18: (1, 1084590)}
    # All bodies in each residue and length class are used. There are no
    # individual additions. The earlier verifier uses exact integer enclosures.
    jobs, _ = affine.enumerate_shells(
        43, workers, compiler, g, residues, r, h, w,
        np.empty((0, 40), np.int64), np.empty((0, 3), np.int64), d, d)
    total = int(w.sum())
    assert total == 2943213
    print(f'43D verified {total:,} points with {len(jobs)} distinct enumeration jobs', flush=True)
    return total


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--cxx', default='g++')
    args = parser.parse_args()
    assert args.workers > 0
    verify(args.workers, args.cxx)
