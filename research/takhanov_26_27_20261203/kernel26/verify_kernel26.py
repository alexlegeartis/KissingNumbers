"""Verify the fixed-skeleton 26D cap bound and all exchanges of up to three template rows.

Run with Python 3.10+ and NumPy:
  python verify_kernel26.py /path/to/77f0860/version2/certificates
"""
import hashlib
import itertools
import json
import math
import sys
from collections import Counter
from functools import reduce
from pathlib import Path

import numpy as np


# Magnitudes satisfy a.x <= 2 on every listed wall, in addition to x_i <= 1/2.
WALLS = [tuple(map(int, row)) for row in """
0000111120 0002002022 0002200002 0002200020 0020000222 0020020002 0020020020
0022002200 0022220000 0110101002 0200000202 0200000220 0200020022 0202022000
0202200200 0220020200 1001010102 1111000020 2000002002 2000002020 2000200022
2002202000 2020022000 2020200200 2200002200 2200220000
""".split()]
FILES = {
    "d26_certificate.npz": "35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec",
    "d26_blocks.json": "5018425664146ee2ace418021537b8b13863fc57c7dc64376ab6f9e811aa5162",
}


def source(directory):
    for name, digest in FILES.items():
        assert hashlib.sha256((directory / "data" / name).read_bytes()).hexdigest() == digest
    sys.path.insert(0, str(directory))
    from common import I, J, leech_shell

    spec = json.loads((directory / "data/d26_blocks.json").read_text())
    with np.load(directory / "data/d26_certificate.npz") as data:
        shell = np.delete(leech_shell(), data["deleted_leech_indices"], axis=0)
        points = np.vstack((np.pad(shell, ((0, 0), (0, 2))), data["added_integer"]))
    exterior = points[np.any(points[:, J], axis=1)].astype(np.int64)
    frame = np.array(spec["frame_rows"], dtype=np.int64)
    assert np.array_equal(frame @ frame.T, 128 * np.eye(10, dtype=int))
    projections = np.unique(exterior[:, I + [24, 25]] @ frame.T, axis=0)
    assert len(exterior) == 200864 and len(projections) == 2601 and not (projections % 32).any()
    return spec, set(map(tuple, projections // 32))


def clip(vertices, coefficients, bound, wall_index):
    """Intersect a bounded polytope with one closed half-space using integer arithmetic.

    A vertex record consists of homogeneous coordinates (z_0,...,z_9,q)
    and the bit mask of its incident supporting hyperplanes.
    """
    slack = [bound * v[-1] - sum(a*x for a, x in zip(coefficients, v)) for v, _ in vertices]
    inside = [i for i, t in enumerate(slack) if t > 0]
    outside = [i for i, t in enumerate(slack) if t < 0]
    wall = 1 << wall_index
    result = [(v, mask | (wall if slack[i] == 0 else 0))
              for i, (v, mask) in enumerate(vertices) if slack[i] >= 0]
    if not inside or not outside:
        return result

    incident = [0] * wall_index
    for i, (_, mask) in enumerate(vertices):
        while mask:
            bit = mask & -mask
            mask -= bit
            incident[bit.bit_length()-1] |= 1 << i

    for i in outside:
        p, mask_p = vertices[i]
        for j in inside:
            q, mask_q = vertices[j]
            shared = mask_p & mask_q
            if shared.bit_count() < 9:
                continue
            # Their segment is an edge iff no third vertex lies in the minimal
            # face containing both endpoints. Intersect the incidence lists.
            others = ~((1 << i) | (1 << j))
            mask = shared
            while mask and others:
                bit = mask & -mask
                mask -= bit
                others &= incident[bit.bit_length()-1]
            if others:
                continue
            new = tuple(slack[j]*a - slack[i]*b for a, b in zip(p, q))
            factor = reduce(math.gcd, new)
            result.append((tuple(a//factor for a in new), shared | wall))
    return result


def base_polytope(spec, projections):
    quads = set(map(tuple, spec["four_coordinate_supports"]))
    quints = list(map(set, spec["five_coordinate_supports"]))
    for a in WALLS:
        support = tuple(i for i, x in enumerate(a) if x)
        if support in quads and set(a) == {0, 2}:
            continue
        for sign in itertools.product((-1, 1), repeat=len(support)):
            p = list(a)
            for i, v in zip(support, sign):
                p[i] *= v
            assert tuple(p) in projections
    vertices = [(s + (2,), sum(1 << (2*i+v) for i, v in enumerate(s)))
                for s in itertools.product((0, 1), repeat=10)]
    for j, a in enumerate(WALLS, 20):
        vertices = clip(vertices, a, 2, j)
    counts = Counter()
    for v, _ in vertices:
        if sum(x*x for x in v[:-1]) >= v[-1]**2:
            assert v[-1] == 2 and set(v[:-1]) <= {0, 1}
            support = {i for i, x in enumerate(v[:-1]) if x}
            assert any(support <= s for s in quints)
            counts[len(support)] += 1
    assert len(vertices) == 1880 and counts == {4: 20, 5: 4}
    return vertices


def cap_vertices(vertices, template, support, label, deleted):
    # Sum of the five signed main magnitudes must reach 2.
    j = 20 + len(WALLS)
    vertices = clip(vertices, [-int(i in support) for i in range(10)], -2, j)
    for i, row in enumerate(template):
        if i in deleted:
            continue
        a = [0] * 10
        for k, coordinate in enumerate(support):
            a[coordinate] = 2 * label[k] * row[k]
        j += 1
        vertices = clip(vertices, a, row[-1], j)
    return [v for v, _ in vertices if sum(x*x for x in v[:-1]) >= v[-1]**2]


def radius_upper(n, d):
    """Round 10^6 * sqrt(n)/d upwards using integers."""
    k = math.isqrt(n * 10**12 // (d*d))
    return k + int((k*d)**2 < n*10**12)


def witnesses_too_close(a, b, flip):
    qa, qb = a[-1], b[-1]
    ra = radius_upper(sum(x*x for x in a[:-1]) - qa*qa, qa)
    rb = radius_upper(sum(x*x for x in b[:-1]) - qb*qb, qb)
    # Opposite signs on every borrowed axis give maximum separation.
    d2 = sum((qb*a[i] - qa*b[i]*flip.get(i, -1))**2 for i in range(10))
    return ra + rb + radius_upper(d2, qa*qb) < 10**6


def can_fill(vertices, template, support, vacant, deleted, labels):
    # Put the most frequent pair obstruction first. Lazily construct the
    # cover of each region, then search for a compatible transversal.
    order = [11] if 11 in deleted else []
    order += [i for i in deleted if i not in order]
    signs = [vacant, *(labels[i] for i in order)]
    regions = []
    edges = {}
    for j, label in enumerate(signs):
        region = cap_vertices(vertices, template, support, label, deleted)
        if not region:
            return False
        for i, previous in enumerate(regions):
            flip = {k: signs[i][t]*label[t] for t, k in enumerate(support)}
            adj = [sum(1 << b for b, w in enumerate(region) if not witnesses_too_close(v, w, flip))
                   for v in previous]
            if not any(adj):
                return False
            edges[i, j] = adj
        regions.append(region)

    def visit(i, available):
        if i == len(regions):
            return True
        mask = available[i]
        while mask:
            bit = mask & -mask
            mask -= bit
            node = bit.bit_length() - 1
            rest = available.copy()
            for j in range(i+1, len(regions)):
                rest[j] &= edges[i, j][node]
            if all(rest[i+1:]) and visit(i+1, rest):
                return True
        return False

    return visit(0, [(1 << len(region))-1 for region in regions])


def main(directory):
    spec, projections = source(directory)
    vertices = base_polytope(spec, projections)
    template = spec["template_numerators_and_denominators"]
    labels = [tuple(1 if v > 0 else -1 for v in row[:-1]) for row in template]
    assert len(set(labels)) == 26 and all(2*max(map(abs, row[:-1])) <= row[-1] for row in template)
    # Every old row belongs to its own cap since sum(abs(x_i)) >= 2 sum(x_i^2) = 2.
    assert all(sum(abs(x) for x in row[:-1]) >= 2*row[-1] for row in template)
    blockers = {}
    for sign in itertools.product((-1, 1), repeat=5):
        if sign in labels:
            continue
        forced = []
        for i, row in enumerate(template):
            aligned = [a*b for a, b in zip(sign, row)]
            if sum(aligned) - max(aligned) > row[-1]:
                forced.append(i)
        blockers[sign] = forced
    assert list(blockers.values()) == [[3,11], [0,1,9], [2,4,5,8,20], [12,19,21], [6,18,22,24], [7,15,23,25]]
    print("Fixed exterior 200864; fixed skeleton 244; caps 128; total at most 201236.", flush=True)
    tested = Counter()
    for support in spec["five_coordinate_supports"]:
        for vacant, forced in blockers.items():
            for n in range(len(forced), 4):
                others = set(range(26)) - set(forced)
                for extra in itertools.combinations(sorted(others), n-len(forced)):
                    deleted = tuple(sorted((*forced, *extra)))
                    assert not can_fill(vertices, template, support, vacant, deleted, labels), (support, vacant, deleted)
                    tested[n] += 1
    assert tested == {2: 4, 3: 104}
    print("Excluded all exchanges deleting up to three of the 104 published template rows.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    main(Path(sys.argv[1]))
