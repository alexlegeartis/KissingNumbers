"""Screen intact midpoint squares for paired-tail realizations in three dimensions.

From the repository root, run with NumPy, SciPy and Numba. No optimizer or
external input is needed. A surviving square or choice is only a necessary
condition for a packing. Positive coordinates are not constructed here.
"""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from numba import njit
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '26-27-network-fold-20261204'))
from verify_atlas import ARCHIVES, atlas
sys.path.insert(0, str(HERE / 'dim27_discrete_20261121'))
from source import checked_archive

SQUARE_GRAM = np.array([[96, 64, 32, 64], [64, 96, 64, 32],
                        [32, 64, 96, 64], [64, 32, 64, 96]])


def squares(edges, bodies):
    """Extract cyclically ordered edges of isolated simple four-cycles."""
    adjacency = defaultdict(dict)
    for i, (a, b) in enumerate(edges.tolist()):
        assert a != b and b not in adjacency[a]
        adjacency[a][b] = adjacency[b][a] = i
    seen = set()
    indices = []
    for first in adjacency:
        if first in seen:
            continue
        component = [first]
        seen.add(first)
        for a in component:
            for b in adjacency[a]:
                if b not in seen:
                    seen.add(b)
                    component.append(b)
        if len(component) != 4 or any(len(adjacency[a]) != 2 for a in component):
            continue
        previous, current = -1, first
        order = []
        for _ in range(4):
            following = min(b for b in adjacency[current] if b != previous)
            order.append(adjacency[current][following])
            previous, current = current, following
        assert current == first and len(set(order)) == 4
        indices.append(order)
    q = bodies[indices].astype(np.int32)
    assert np.all(q @ q.transpose(0, 2, 1) == SQUARE_GRAM)
    return q, edges[indices]


@njit
def squared_cap(body_product):
    # For antipodal tails of norm sqrt(32), |unit_tail_i . unit_tail_j|
    # is bounded by (64 - body_product) / 32. Return the squared numerator.
    gap = min(32, 64 - int(body_product))
    return max(0, gap) ** 2


@njit
def excluded_pairs(dots, start, count):
    left, right = [], []
    for i in range(dots.shape[0] // 4):
        for j in range(start + i + 1, count):
            maximum = -128
            for a in range(4):
                for b in range(4):
                    maximum = max(maximum, int(dots[4*i+a, 4*j+b]))
            if maximum <= 32:
                continue
            bad = maximum > 64
            for a in range(4):
                for b in range(4):
                    # Two orthogonal lines on each side span two planes in
                    # R^3. Their four squared cross-products sum to >= 1.
                    s = 0
                    for u in (a, (a+1) % 4):
                        for v in (b, (b+1) % 4):
                            s += squared_cap(dots[4*i+u, 4*j+v])
                    if s < 32**2:
                        bad = True
            if bad:
                left.append(start + i)
                right.append(j)
    return left, right


def incompatibility_classes(q):
    flat = q.reshape(-1, 24).astype(np.float32)
    left, right = [], []
    for start in range(0, len(q), 64):
        # Cauchy-Schwarz bounds the sum of absolute products by 96,
        # so these binary32 integer products and partial sums are exact.
        d = (flat[4*start:4*(start+64)] @ flat.T).astype(np.int16)
        l, r = excluded_pairs(d, start, len(q))
        left.extend(l)
        right.extend(r)
    graph = coo_matrix((np.ones(len(left), dtype=np.int8), (left, right)),
                       shape=(len(q), len(q))).tocsr()
    _, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels)
    assert sum(int(n)*(int(n)-1)//2 for n in sizes) == len(left)
    return labels, dict(sorted(Counter(sizes.tolist()).items()))


@njit
def passes_incumbent(dots, indptr, neighbors):
    if dots.max() > 64:
        return False
    for i in range(4):
        u, v = dots[i], dots[(i+1) % 4]
        bounds = np.empty(len(u), dtype=np.int32)
        for j in range(len(u)):
            bounds[j] = squared_cap(u[j]) + squared_cap(v[j])
        for j in range(len(u)):
            if bounds[j] >= 32**2:
                continue
            for k in range(indptr[j], indptr[j+1]):
                if bounds[j] + bounds[neighbors[k]] < 32**2:
                    return False
    return True


def incumbent():
    with checked_archive('d27_certificate.npz') as z:
        lifted = z['added_integer'][z['midpoint_rows']]
        body, idx, copies = np.unique(lifted[:, :24], axis=0, return_index=True,
                                       return_counts=True)
        assert np.all(copies == 2)
        assert {tuple(row) for row in lifted.tolist()} == {
            tuple(row) for row in np.c_[lifted[:, :24], -lifted[:, 24:]].tolist()}
        omissions = z['deleted_leech_indices']
        sq, _ = squares(z['midpoint_endpoints'][idx], body)
        assert len(body) == 13248 and len(sq) == 3248
    b = body.astype(np.float32)
    left, right = [], []
    for start in range(0, len(b), 192):
        u, v = np.where(b[start:start+192] @ b.T == 64)
        left.extend(u + start)
        right.extend(v)
    graph = coo_matrix((np.ones(len(left), dtype=np.int8), (left, right)),
                       shape=(len(b), len(b))).tocsr()
    assert graph.nnz == 2 * 14144
    return b, omissions, graph


def main():
    old, omitted, orthogonal = incumbent()
    body, edges = atlas()
    lookup = {row.tobytes(): i for i, row in enumerate(body)}
    for dimension, (path, digest, population) in enumerate(ARCHIVES, 28):
        src = HERE.parent / 'verifications/improved' / path
        assert sha256(src.read_bytes()).hexdigest() == digest
        with np.load(src, allow_pickle=False) as z:
            p = z['points'].astype(np.int16)
        m = np.unique(p[(p[:, 24:]**2).sum(axis=1) == 32, :24], axis=0)
        assert len(m) == population
        order = [lookup[row.tobytes()] for row in m]
        q, owner = squares(edges[order], m)
        classes, multiplicities = incompatibility_classes(q)
        disjoint = np.flatnonzero(~np.isin(owner, omitted).any(axis=(1, 2)))
        admitted = []
        for start in range(0, len(disjoint), 32):
            idx = disjoint[start:start+32]
            dots = (q[idx].reshape(-1, 24).astype(np.float32) @ old.T
                    ).astype(np.int16).reshape(len(idx), 4, len(old))
            for j, d in zip(idx, dots):
                if passes_incumbent(d, orthogonal.indptr, orthogonal.indices):
                    admitted.append(j)
        print(f'{dimension}D: {len(q)} squares, clique sizes {multiplicities}, '
              f'at most {len(np.unique(classes))} squares. Against all old paired '
              f'bodies, {len(admitted)} disjoint-owner candidates pass the '
              f'two-frame test in {len(np.unique(classes[admitted]))} classes.',
              flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
