"""Exact bounds on the squared-norm-12 shell of scaled E8 + K12 + K12."""
from fractions import Fraction
from math import lcm, prod
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
E8 = HERE.parents[1] / "verifications" / "improved" / "dim32-34-four-e8-blocks"
CT = HERE.parent / "dim36-40-block-rebuild-20261227"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def axis_bound(dim, roots):
    # Coefficients in the normalized Gegenbauer basis, t = inner product / 12.
    coeff = [Fraction(1)]
    for root in roots:
        new = [Fraction(0)] * (len(coeff) + 1)
        for k, c in enumerate(coeff):
            new[k] -= root*c
            new[k+1] += 12*c*(k+dim-2)/(2*k+dim-2)
            if k:
                new[k-1] += 12*c*k/(2*k+dim-2)
        coeff = new
    require(coeff[0] > 0 and min(coeff) >= 0, "Gegenbauer signs")
    require(all(prod(x-r for r in roots) <= 0 for x in range(-12, 7)), "axis signs")
    return sum(coeff) // coeff[0]


def has_clique(adj, need):
    def visit(pool, k):
        if pool.bit_count() < k:
            return False
        if k == 1:
            return True
        # Any k-clique meets the vertices left after removing k-1 independent sets.
        remaining = pool
        for _ in range(k-1):
            free = remaining
            while free:
                bit = free & -free
                remaining ^= bit
                free = (free ^ bit) & ~adj[bit.bit_length()-1]
            if not remaining:
                return False
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            pool ^= bit
            if visit(pool & adj[bit.bit_length()-1], k-1):
                return True
        return False

    return visit((1 << len(adj))-1, need)


def orthogonality(v, g):
    rays = v[[tuple(x) < tuple(-x) for x in v]]
    require(len(rays) == 2016 and {tuple(-x) for x in v} == set(map(tuple, v)), "rays")
    graph = (rays @ g @ rays.T == 0)
    require(not graph.diagonal().any() and np.all(graph.sum(1) == 375), "orthogonality graph")
    adj = [int.from_bytes(row, "little") for row in np.packbits(graph, axis=1, bitorder="little")]
    require(has_clique(adj, 8) and not has_clique(adj, 9), "orthogonality number")
    return 8


def kernels(rel, rows):
    # A real symmetric M satisfying M^2 = a M, a > 0, is positive semidefinite.
    rows = np.array(rows, dtype=np.int64)
    require(np.array_equal(rel, rel.T) and np.all(rel.diagonal() == rows.shape[1]-1),
            "relation matrix")
    require(set(np.unique(rel)) == set(range(rows.shape[1])), "relation indices")
    require(np.all(rows[0] == 1) and np.all(rows[:, -1] > 0), "normalization")
    for row in rows[1:]:
        m = row[rel]
        square = m @ m
        factor, rem = divmod(int(square[0, 0]), int(m[0, 0]))
        require(not rem and factor > 0 and np.array_equal(square, factor*m), "PSD identity")
    return rows


def fiber_bound(e, k, g, labels, neg):
    # The two extra relations at +/-2 distinguish triangles and their opposites.
    dot_e = e @ e.T // 2
    require(np.all(e @ e.T == 2*dot_e) and not (dot_e % 2).any(), "E8 inner products")
    dot_k = k @ g @ k.T
    z = dot_k.copy()
    z[(dot_k == -2) & (labels[:, None] == labels)] = -3
    z[(dot_k == 2) & (labels[:, None] == neg[labels])] = 3
    require(not (np.abs(dot_k) == 3).any(), "K12 inner products")
    u = kernels(dot_e//2 + 2, [
        [1, 1, 1, 1, 1],
        [7, 1, -1, 1, 7],
        [-28, 1, 0, -1, 28],
        [-2, -1, 0, 1, 2],
    ])
    v = kernels(z + 4, [
        [1, 1, 1, 1, 1, 1, 1, 1, 1],
        [10, 10, 1, 1, -2, 1, 1, 10, 10],
        [40, -20, -2, 1, 0, 1, -2, -20, 40],
        [-4, -2, -2, -1, 0, 1, 2, 2, 4],
    ])
    weights = np.array([[1, 5, 2, 10], [7, 35, 14, 70], [17, 1, 0, 36], [6, 24, 16, 44]])
    require(weights[0, 0] == 1 and np.all(weights >= 0), "kernel coefficients")
    scale = lcm(*map(int, np.outer(u[:, -1], v[:, -1]).flat))
    denominators = np.outer(u[:, -1], v[:, -1])
    table = u.T @ (weights * (scale // denominators)) @ v
    dots = np.add.outer(2*np.arange(-2, 3), v[-1])
    require(np.all(table[dots <= 2] <= 0) and table[-1, -1] == 288*scale, "fiber bound")
    return 288


def ternary(e, k, g, dist):
    p = np.kron(np.eye(2, dtype=int), [
        [0, -1, -1, -1], [1, 0, -1, 1], [1, 1, 0, -1], [1, -1, 1, 0],
    ])
    require(np.array_equal(p.T, -p) and np.array_equal(p @ p, -3*np.eye(8, dtype=int)),
            "E8 similarity")
    require(np.all(p.sum(0) % 2 == 1) and np.all(p.sum(1) % 4 == 1), "E8 inclusion")
    a, n = np.unique(e @ p % 3, axis=0, return_counts=True)
    require(len(a) == 80 and np.all(n == 3) and np.all(a.any(axis=1)), "E8 quotient")
    v = k.reshape(252, 3, 12)
    inner = (v[:, None] @ g) @ v.transpose(0, 2, 1)[None, :]
    i = np.arange(252)
    require(np.all(inner[i, i] == 6*np.eye(3, dtype=int)-2), "triangles")
    require(np.all(inner[dist == 8] == 0), "orthogonal triangles")
    return len(e) + 2*len(k) + 2*252*81*3 + 224*18**2 + 252*(12//2)*3**3


def main():
    require(__debug__, "run without -O for the imported enumeration checks")
    blocks = run_path(str(E8 / "verify.py"))["alphabet"]()
    e = np.vstack([v for v in blocks if len(v) == 2]).astype(np.int64)
    e8 = sum(len(v) for v in blocks if len(v) == 16)
    require(len(e) == 240 and e8 == 2160, "E8 shells")
    ct = run_path(str(CT / "verify_ct.py"))
    g, groups, sizes, _, weight, dist = ct["alphabet"]()
    require(not (g.diagonal() % 2).any(), "even lattice")
    light = np.flatnonzero(weight == 4)
    k = np.vstack([groups[i] for i in light]).astype(np.int64)
    six = np.vstack([groups[i] for i in np.flatnonzero(weight == 6)]).astype(np.int64)
    k8 = int(sizes[weight == 8].sum())
    require(len(k) == 756 and len(six) == 4032 and k8 == 20412, "K12 shells")
    direct = ternary(e, k, g, dist[np.ix_(light, light)])
    require(direct == 237624, "quotient code")
    print(f"PASS  direct ternary quotient bound {direct:,}")

    axial = axis_bound(8, [-12, -6, -6, 0, 0, 6]) + 2*axis_bound(12, [-12, -9, -8, -4, -3, 1, 2, 6])
    heavy = 3*(e8 + 2*k8)
    neg = ct["encode"](-ct["X"])
    triple = len(k)*fiber_bound(e, k, g, np.repeat(light, 3), neg)
    print(f"PASS  axes {axial:,}, 8+4 layer {heavy:,}, 4+4+4 layer {triple:,}")
    pair = len(six)*(12 + orthogonality(six, g))
    print(f"PASS  largest orthogonal family has size 8, 6+6 layer {pair:,}")
    total = axial + heavy + triple + pair
    require(total == 430562, "shell bound")
    print(f"PASS  whole shell bound {total:,}")


if __name__ == "__main__":
    main()
