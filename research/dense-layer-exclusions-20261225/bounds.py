"""Exact bounds after the covering-radius tests in radii.cpp."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd


MARGIN = F(201, 200)


def check(test):
    if not test:
        raise ArithmeticError("bound not established")


def radius32(s):
    return 6 if s == 32 else 5 if s >= 29 else 4 if s >= 24 else 3


def radius24(s):
    return 4 if s == 24 else 3 if s >= 20 else 2 if s >= 16 else 1


def vertices(upper, inequalities):
    """Clip a box. A point (x_0, ..., x_k, q) has denominator q > 0."""
    d = len(upper)
    points = {}
    for bits in product(range(2), repeat=d):
        p = tuple(u * b for u, b in zip(upper, bits)) + (1,)
        points[p] = sum(1 << (2*i + b) for i, b in enumerate(bits))
    for j, (row, rhs) in enumerate(inequalities):
        cut = 1 << (2*d + j)
        inside, outside, result = [], [], {}
        for p, mask in points.items():
            value = sum(a * b for a, b in zip(p, row)) - p[-1]*rhs
            if value < 0:
                inside.append((p, mask, value))
                result[p] = mask
            elif value == 0:
                result[p] = mask | cut
            else:
                outside.append((p, mask, value))
        # Two vertices span an edge exactly when their smallest common
        # face contains no third vertex. Keep incidence lists as bit sets.
        faces = [(1 << len(points)) - 1]
        for k in range(2*d + j):
            faces.append(sum(1 << i for i, mask in enumerate(points.values()) if mask >> k & 1))
        for p, mp, a in inside:
            for q, mq, b in outside:
                common = mp & mq
                if common.bit_count() < d - 1:
                    continue
                face = faces[0]
                while common:
                    bit = common & -common
                    face &= faces[bit.bit_length()]
                    common ^= bit
                if face.bit_count() != 2:
                    continue
                z = tuple(b*x - a*y for x, y in zip(p, q))
                scale = gcd(*z)
                result[tuple(v // scale for v in z)] = (mp & mq) | cut
        points = result
    return points


def body_tail(d, m, limits):
    # The body amplitude is coordinate 0. Tail indices in this routine
    # run from 1 to d-32, one higher than the labels in the text.
    n = d - 32
    cuts = []

    def add(rhs, coefficients):
        cuts.append(([coefficients.get(i, 0) for i in range(n+1)], rhs))

    add(16, {0: m - 2*radius32(m)})
    for i, j in combinations(range(1, n+1), 2):
        centers = {(1, 2): 2, (1, 5): 1, (2, 3): 2}
        if d == 37 and (i, j) in centers:
            coeff = {i: 1, j: 1}
            coeff[centers[i, j]] = 2
            add(8, coeff)
        else:
            add(4, {i: 1, j: 1})
    if d == 37:
        for i in range(2, n+1):
            add(4, {0: 1, i: 1})
    for i, j in combinations(range(1, n+1), 2):
        if d == 37 and (i, j) in ((3, 5), (4, 5)):
            continue
        lo = m - 8
        a = min(s - 2*radius24(s) for s in range(lo, min(m, 24)+1))
        add(16, {0: limits.get((i, j), a), i: 2, j: 2})
    points = vertices([2] + [4]*n, cuts)
    return max(F(m*p[0]**2 + sum(x*x for x in p[1:-1]), p[-1]**2) for p in points)


def dim39(m):
    # Normalize old rows to norm sqrt(40). Dot cap 20.
    r = 8 if m == 36 else 7 if m >= 33 else 6 if m >= 29 else 5
    a = m - 2*r
    # Tail norm t <= sqrt(20) from pair roots. Handle small b first.
    cap = m*F(18, 25)**2 + 20
    # For b >= 0.72 the largest tail entry is at most sqrt(20) - 0.72.
    # Maximize v^2 + 2(sqrt(20)-v)^2 on the remaining interval.
    root = F(4473, 1000)
    check(root**2 > 20 and (root - F(18, 25))**2 + 2*F(18, 25)**2 < F(39, 10)**2)
    if m == 29:
        # The first projected distance is <= 5, or another layer is within 3.
        cap = max(cap, m*F(21, 19)**2 + F(1, 4))
    check(3*F(23, 20)**2 < 4)
    for t in (F(int(m == 29), 2), F(39, 10)):
        cap = max(cap, m*((20 - F(23, 20)*t) / a)**2 + t*t)
    return cap


def run():
    for d, start, stop in [(32, 19, 32), (35, 20, 32), (36, 20, 32),
                           (37, 20, 32), (39, 27, 36), (40, 25, 40)]:
        caps = {}
        for m in range(start, stop+1):
            if d in (32, 40):
                s = m if d == 32 else m - m//5
                min_dot = min(k - 2*radius32(k) for k in range(s, (s if d == 32 else 32)+1))
                if d == 40 and m == 25:
                    # If s = 20, all five blocks contain exactly five
                    # active positions. The balanced scan gives radius <= 2.
                    min_dot = min([20 - 2*2] + [k - 2*radius32(k) for k in range(21, 33)])
                caps[m] = m*F(16, min_dot)**2
            elif d == 39:
                caps[m] = dim39(m)
            elif d == 37 and m in (20, 21, 24):
                pairs = [[(3, 4), (1, 2)], [(2, 4), (1, 3)],
                         [(2, 5), (1, 4)], [(2, 3), (1, 5)]]
                # A componentwise smaller tuple gives a superset of the polytope.
                branches = set()
                for counts in product(range(9), repeat=4):
                    if sum(counts) != m:
                        continue
                    a = tuple(m-k - 2*radius24(m-k) for k in counts)
                    if any(all(v <= w for v, w in zip(prev, a)) for prev in branches):
                        continue
                    branches = {prev for prev in branches
                                if not all(v <= w for v, w in zip(a, prev))}
                    branches.add(a)
                caps[m] = max(body_tail(d, m, {edge: v for v, group in zip(a, pairs)
                                               for edge in group}) for a in branches)
            else:
                caps[m] = body_tail(d, m, {})
        worst = max(caps.values())
        norm2 = 40 if d == 39 else 32
        check(worst * MARGIN**2 < norm2)
        print(f'{d}D  m={start}..{stop}  max squared norm <= {worst}  target {norm2}')
    print(f'Every tested direction has a normalized dot product above {MARGIN/2}.')


if __name__ == '__main__':
    run()
