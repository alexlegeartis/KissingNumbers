"""Enumerate all contact midpoints between the pinned deleted Leech roots."""
import argparse
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'dim27_discrete_20261121'))
from source import checked_archive


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    with checked_archive('d27_certificate.npz') as z:
        drop = z['deleted_leech_indices']
        incumbent = np.unique(np.sort(z['midpoint_endpoints'], axis=1), axis=0)
    z = np.load(a.phases)
    shell, old = z['shell'], z['body']
    roots = shell[drop]
    R = np.ascontiguousarray(roots.astype('f').T)
    edges = []
    for k in range(0, len(roots), 256):
        i, j = np.where(R[:, k:k+256].T @ R == 64)
        use = i+k < j
        edges.append(np.stack((i[use]+k, j[use]), axis=1).astype('i2'))
    ij = np.concatenate(edges)
    assert len(ij) == 2966566
    b = ((roots[ij[:, 0]] + roots[ij[:, 1]]) // 2).astype('i1')
    assert np.all((b.astype('i2')**2).sum(1) == 96)
    code = np.ascontiguousarray(b).view('V24').ravel()
    assert len(np.unique(code)) == len(b)
    b0 = np.ascontiguousarray(old.astype('i1')).view('V24').ravel()
    at = np.argsort(code)
    old_pos = at[np.searchsorted(code[at], b0)]
    assert np.array_equal(b[old_pos], old)
    actual=np.sort(drop[ij[old_pos]],axis=1)
    assert np.array_equal(actual[np.lexsort(actual.T[::-1])],incumbent)
    np.savez_compressed(a.output, body=b, edges=ij, units=drop, old_pos=old_pos)
    print(len(b), 'all deleted-root chords, including', len(old_pos), 'incumbent', flush=True)


if __name__ == '__main__':
    main()
