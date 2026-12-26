"""Price real poles against complete auxiliary fibres by an exact vertex enumeration."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import gcd
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "verifications/improved/dim25-31-leech-recombinations"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def clip(vertices, support, new_bit, dimension):
    """Cut an edge at the new hyperplane. Each vertex stores its tight inequalities."""
    keep = {}
    outside, inside = [], []
    for point, mask in vertices.items():
        slack = 4*point[-1] - sum(point[i] for i in support)
        if slack < 0:
            outside.append((point, mask, slack))
        else:
            keep[point] = mask if slack else mask | new_bit
            if slack:
                inside.append((point, mask, slack))
    if not outside:
        return keep

    # A common face is an edge iff its only vertices are the two endpoints.
    incidence = [0]*new_bit.bit_length()
    for i, mask in enumerate(vertices.values()):
        while mask:
            bit = mask & -mask
            incidence[bit.bit_length()-1] |= 1 << i
            mask -= bit
    for p, a, r in outside:
        for q, b, s in inside:
            common = a & b
            if common.bit_count() < dimension-1:
                continue
            on_face = (1 << len(vertices))-1
            rest = common
            while rest:
                bit = rest & -rest
                on_face &= incidence[bit.bit_length()-1]
                rest -= bit
            if on_face.bit_count() != 2:
                continue
            h = tuple(s*x-r*y for x, y in zip(p, q))
            g = gcd(*h)
            point = tuple(x//g for x in h)
            require(point[-1] > 0 and point not in keep, "edge intersection")
            keep[point] = common | new_bit
    return keep


def polytope(k, supports):
    v = {}
    for corner in product((0, 2), repeat=k):
        mask = sum(1 << (2*i+x//2) for i, x in enumerate(corner))
        v[corner + (1,)] = mask
    for j, support in enumerate(supports):
        v = clip(v, support, 1 << (2*k+j), k)
    return v


@lru_cache(maxsize=None)
def farthest(k, supports):
    v = polytope(k, supports)
    result = []
    for point in v:
        a, b = point[:-1], point[-1]
        sq = dot(a, a)
        require(sq <= 8*b*b, "outer polytope larger than the sphere")
        if sq == 8*b*b:
            require(b == 1, "boundary denominator")
            result.append(a)
    return result


def boundary(k, large):
    for i in range(k):
        for s in (-2, 2):
            require(tuple(s if j == i else 0 for j in range(k)) in large, "axial bounds")
    out = set()
    for signs in product((-1, 1), repeat=k):
        supports = tuple(sorted(tuple(i for i, x in enumerate(t) if x)
                                for t in large if max(map(abs, t)) == 1
                                and all(x*y >= 0 for x, y in zip(t, signs))))
        for p in farthest(k, supports):
            out.add(tuple(x*y for x, y in zip(p, signs)))
    return {p for p in out if all(dot(p, t) <= 4 for t in large)}


def three_axes(large, poles):
    # The 30D recombination leaves a three-coordinate region on the sphere.
    # Split the orthant polytope at the sum of those coordinates equal to 4.
    special = (0, 2, 3)
    supports = sorted({tuple(i for i, x in enumerate(t) if x) for t in large})
    for support in supports:
        require(len(support) in (1, 4), "tail weight")
        magnitude = 2 if len(support) == 1 else 1
        for signs in product((-magnitude, magnitude), repeat=len(support)):
            y = [0]*6
            for i, x in zip(support, signs):
                y[i] = x
            require(tuple(y) in large, "full sign set")
    require(sum(len(h) == 1 for h in supports) == 6, "axes")
    four = [h for h in supports if len(h) == 4]
    whole = polytope(6, four)
    low = clip(whole, special, 1 << (12+len(four)), 6)

    def above(p):
        return sum(p[i] for i in special) - 4*p[-1]

    for p in low:
        a, b = p[:-1], p[-1]
        sq = dot(a, a)
        require(sq < 8*b*b or (sq == 8*b*b and b == 1 and a in poles),
                "ordinary region")
    high = [p for p in set(low) | set(whole) if above(p) >= 0]
    for p in high:
        for q in high:
            product_lower = sum((1 if i in special else -1)*p[i]*q[i] for i in range(6))
            diff = 2*product_lower*p[-1] - dot(p[:-1],p[:-1])*q[-1]
            require(diff > 0 or (diff == 0 and not above(p)), "octant separation")
    print(f"30D  {len(poles)} poles  {len(large)} large fibres  "
          f"{len(low)} and {len(high)} vertices after splitting", flush=True)


def run(d, points):
    k = d-24
    tail = points[:, 24:].astype(np.int64)
    sq = np.sum(tail*tail, axis=1)
    require(not (tail[sq >= 64] % 4).any(), "integer tail scale")
    table = Counter(map(tuple, (tail[sq == 64]//4).tolist()))
    poles = set(map(tuple, (tail[sq == 128]//4).tolist()))
    expected = {p for p in product((-2, 0, 2), repeat=k) if dot(p, p) == 8}
    require(poles == expected and len(poles) == int((sq == 128).sum()), "pole set")
    large = {t for t, n in table.items() if n >= k}
    small = table.keys()-large
    require(all(dot(p, t) <= 4 for p in poles for t in table), "old pole compatibility")
    if k == 3:
        # The classical three-dimensional kissing number is 12.
        print(f"{d}D  {len(poles)} poles  (classical 3D result)")
        return
    if k == 6 and len(large) == 140:
        require(not small, "30D fibre sizes")
        three_axes(large, poles)
        return
    possible = boundary(k, large)
    require(poles <= possible, "old poles missing")
    for t in small:
        require(sum(dot(p, t) > 4 for p in possible) <= table[t], "small fibre capacity")
    free = sorted(p for p in possible-poles if all(dot(p,t) <= 4 for t in small))
    used = set()
    for p in free:
        partner = next((q for q in sorted(poles-used) if dot(p, q) > 4), None)
        require(partner is not None, "free pole matching")
        used.add(partner)
    print(f"{d}D  {len(poles)} poles  {len(large)} large fibres  {len(small)} small"
          f"  {len(possible)} boundary vectors  {len(free)} matched extras", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimension", type=int, choices=range(26,32))
    parser.add_argument("--originals", type=Path,
                        help="also read d26.npz through d31.npz with the pinned source hashes")
    args = parser.parse_args()
    for row in json.loads((SOURCE / "claims.json").read_text()):
        d = row["dimension"]
        if d < 26 or args.dimension and args.dimension != d:
            continue
        path = SOURCE / "data" / f"d{d}.npz"
        require(sha256(path.read_bytes()).hexdigest() == row["sha256"], "data digest")
        with np.load(path) as data:
            run(d, data["lift"])
        if args.originals:
            path = args.originals / f"d{d}.npz"
            require(sha256(path.read_bytes()).hexdigest() == row["source_sha256"], "source digest")
            print("  original", end="  ")
            with np.load(path, allow_pickle=False) as data:
                run(d, data["fixed_integer" if d == 26 else "points"])


if __name__ == "__main__":
    main()
