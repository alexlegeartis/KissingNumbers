"""Finite bounds for complete shells certified by the D4 distance test."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[2] / 'verifications' / 'improved'
D4 = ROOT / 'dim44-d4-section'
FRAME = ROOT / 'dim45-three-new-shells' / 'families.json'


def table(calibration):
    normal = np.array([[6, -3, -3, -3], [-3, 6, 0, 0], [-3, 0, 6, 0], [-3, 0, 0, 6]])
    adj = np.rint(324*np.linalg.inv(normal)).astype(np.int64)
    assert np.array_equal(normal @ adj, 324*np.eye(4, dtype=int))
    p = np.array(list(product(range(-4, 5), repeat=4)))
    labels, ids = np.unique(p @ adj % 324, axis=0, return_inverse=True)
    assert len(labels) == 324
    index = {tuple(c): i for i, c in enumerate(labels)}
    cost = np.full(324, 10000)
    np.minimum.at(cost, ids.ravel(), ((p @ adj)*p).sum(1))
    assert cost.max() == 972 and not (cost % 27).any()
    low = 72 - cost//27
    delta = (labels[:, None]-labels).reshape(-1, 4)
    diff = np.array([index[tuple(c)] for c in delta % 324]).reshape(324, 324)
    _, orbit = np.unique(np.minimum(diff[0], np.arange(324)), return_inverse=True)
    counts = np.load(D4/'families.npz')['affine_counts'].astype(object) @ [1, *calibration]
    assert np.all(counts >= 0)
    distance = (low + 24*(counts[orbit] == 0))[diff]
    counts_by_shell = {}
    for i, r in enumerate(low):
        for k in (0, 1):
            n = int(counts[orbit[i]+164*k])
            if n and r+24*k <= 72:
                counts_by_shell[i, int(r+24*k)] = n
    return distance, counts_by_shell


def dim44():
    d, count = table([0, 0, 0, 134])
    i, r = np.array(list(count)).T
    n = np.array(list(count.values()))
    s = r[:, None] + r - d[i[:, None], i]
    conflict = np.maximum(0, s)**2 > r[:, None]*r
    totals = []
    for c in np.flatnonzero(r == 72):
        allowed = ~conflict[c]
        big = allowed & (r >= 60)
        assert not conflict[np.ix_(big, big)].any()
        assert n[allowed & ~big].sum() < n[big].min()
        keep = allowed & ~conflict[big].any(0)
        assert not conflict[np.ix_(keep, keep)].any()
        totals.append(int(n[keep].sum()))
    assert len(totals) == 33 and max(totals) == 4940961
    print('44D maximum with a radius-72 shell', max(totals))


def dim45(d, count):
    families = json.loads(FRAME.read_text())
    scale = 16
    fixed = {30: 0, 41: -2, 47: 2}

    def incompatible(group):
        # The excess is separately concave, so its minimum over a
        # rectangle is attained at one of its four corners.
        intervals = {}
        for j in group:
            i, r, _ = families[j]
            assert (i, r) in count
            if j in fixed:
                z = scale*fixed[j]
                intervals[j] = np.array([[z, z]])
            else:
                a = isqrt((72-r)*scale**2)+1
                t = np.arange(-a, a, dtype=np.int64)
                intervals[j] = np.column_stack((t, t+1))
        changed = True
        while changed:
            changed = False
            for j, k in permutations(group, 2):
                i, r, _ = families[j]
                l, s, _ = families[k]
                x, y = intervals[j], intervals[k]
                ok = np.zeros(len(x), bool)
                for a in x.T:
                    for b in (y[0, 0], y[-1, 1]):
                        z = (r+s-d[i, l])*scale**2 + 2*a*b
                        ok |= np.maximum(0, z)**2 <= (r*scale**2+a*a)*(s*scale**2+b*b)
                if not ok.any():
                    return True
                if not ok.all():
                    intervals[j] = x[ok]
                    changed = True
        return False

    core, left, right = [families[j][:2] for j in (30, 41, 47)]
    assert core == [121, 72] and left[1] == right[1] == 68
    assert d[121, left[0]] == d[121, right[0]] == 68 and d[left[0], right[0]] == 56
    for extra in ((5, 23, 49, 56), (39, 29, 24, 57), (16, 15, 27, 58)):
        assert incompatible((30, 47, 41, 25, 26, *extra))
    print('45D three incompatible nine-shell sets under scalar heights')


# Head (x,y) in this section denotes (x,sqrt(3)y).
RING = {81: (2, 0), 100: (1, 1), 139: (-1, 1), 210: (1, -1), 250: (-1, -1), 268: (-2, 0)}
SECOND = {10: (0, 2), 55: (-3, -1), 63: (3, -1), 231: (0, -2), 276: (3, 1), 287: (-3, 1)}
THIRD = {37: (-2, -2), 74: (-4, 0), 158: (-2, 2), 192: (2, -2), 258: (4, 0), 295: (2, 2)}


def norm(v):
    return v[0]**2 + 3*v[1]**2


def vertices(i, r, frame, d, radius):
    # Round an upper bound on the radical outwards to 5 decimal places.
    scale = 100000
    w = 72*(r+radius)*scale**2
    root = isqrt(int(w))
    root += int(root*root < w)
    lines = []
    for j, (a, b) in frame.items():
        s = 72 - norm((a, b))
        k = root - (r+s-int(d[i, j]))*scale
        lines.append((2*a*scale, 6*b*scale, k))
    points = set()
    for (a, b, c), (u, v, t) in combinations(lines, 2):
        m = a*v-b*u
        if not m:
            continue
        x, y = v*c-b*t, a*t-u*c
        if m < 0:
            x, y, m = -x, -y, -m
        if all(g*x+h*y <= k*m for g, h, k in lines):
            points.add((Fraction(x, m), Fraction(y, m)))
    return points


def single(i, r, frame, d):
    # Closed rectangles, scaled by 2**level. The largest axis length
    # before scaling is 12. All quadratic tests fit easily in int64.
    boxes = np.array([[-6, 6, -4, 4]], dtype=np.int64)
    for level in range(8):
        scale = 2**level
        x, u, y, v = boxes.T
        base = r*scale**2
        upper = base + np.maximum(x*x, u*u) + 3*np.maximum(y*y, v*v)
        lower = base + np.maximum(0, np.maximum(x, -u))**2 + 3*np.maximum(0, np.maximum(y, -v))**2
        upper = np.minimum(upper, 72*scale**2)
        ok = (lower <= upper) & ((r+72-d[121, i])**2*scale**2 <= 72*upper)
        for j, (a, b) in frame.items():
            s = 72 - norm((a, b))
            lo = (r+s-d[i, j])*scale + 2*(np.minimum(a*x, a*u)+3*np.minimum(b*y, b*v))
            ok &= np.maximum(0, lo)**2 <= 72*upper
        if not ok.any():
            return True
        boxes = boxes[ok]
        x, u, y, v = boxes.T

        def separated(points):
            gram = (points*[1, 3]) @ points.T
            lengths = np.diag(gram)
            return (lengths[:, None] + lengths - 4*gram).max() < 2*base

        corners = np.array(list(product((x.min(), u.max()), (y.min(), v.max()))))
        if separated(corners):
            return True
        if 3 <= level and len(boxes) < 400:
            corners = np.vstack([boxes[:, (a, b)] for a in (0, 1) for b in (2, 3)])
            if separated(np.unique(corners, axis=0)):
                return True
        boxes = np.vstack([np.column_stack((a, b, c, e))
                           for a, b in ((2*x, x+u), (x+u, 2*u))
                           for c, e in ((2*y, y+v), (y+v, 2*v))])
    return False


def dim46(d, count):
    for i, j in product(RING, repeat=2):
        assert d[121, i] == 68
        a, b = RING[i]
        x, y = RING[j]
        assert d[i, j] == 64 + 2*(a*x+3*b*y)
    # First restrict every class just by the core and the six outer heads.
    possible = {}
    for (i, r), size in count.items():
        if d[121, i] < r:
            continue
        if r >= 68:
            assert (i, r) == (121, 72) or (r == 68 and i in RING)
            possible[i, r] = size
            continue
        radius = 72-r
        minimum = max(0, Fraction((r+72-int(d[121, i]))**2, 72)-r)
        for _ in range(50):
            v = vertices(i, r, RING, d, radius)
            if not v or max(map(norm, v)) < minimum:
                break
            bound = max(map(norm, v))
            if bound >= radius:
                possible[i, r] = size
                break
            radius = bound
        else:
            possible[i, r] = size  # inconclusive, retain it
    total = sum(possible.values())
    assert total == 13387794

    def forced(frame, pinned):
        for i, head in pinned.items():
            r = 72 - norm(head)
            assert (i, r) in possible and d[121, i] == r
            v = vertices(i, r, frame, d, 72-r)
            assert max(map(norm, v)) == 72-r
            assert {z for z in v if norm(z) == 72-r} == {head}

    forced(RING, SECOND | THIRD)
    for frame, next_ring in ((RING, SECOND), (RING | SECOND, THIRD),
                             (RING | SECOND | THIRD, {})):
        extra = 0
        for (i, r), size in possible.items():
            if r <= 52 and not single(i, r, frame, d):
                extra += ({36: 4, 44: 4, 48: 3, 52: 2}[r]-1)*size
        print('46D fixed heads', len(frame), 'extra allowance', extra)
        if next_ring:
            smallest = min(possible[i, 72-norm(h)] for i, h in next_ring.items())
            assert smallest > extra+6
        else:
            assert extra == 0
    three = {313: (1, 3), 47: (4, -2), 203: (-5, -1)}
    forced(RING | SECOND | THIRD, three)
    assert min(possible[i, 44] for i in three) > 6
    assert all(x*u+3*y*v == -14 for (x, y), (u, v) in combinations(three.values(), 2))
    print('46D bound with the six selected radius-68 shells', total+3)


# In dimensions 47 and 48 a row t represents the head t/sqrt(2).
# The order is the order of the 24 radius-68 class indices.
ROOTS = np.array([
    [-1,-1,0,0], [-1,1,0,0], [1,-1,0,0], [1,1,0,0],
    [0,-1,-1,0], [0,1,-1,0], [-1,0,-1,0], [1,0,-1,0],
    [0,-1,1,0], [0,1,1,0], [-1,0,1,0], [1,0,1,0],
    [0,0,1,-1], [1,0,0,-1], [0,1,0,-1], [0,-1,0,-1],
    [-1,0,0,-1], [0,0,-1,-1], [0,0,-1,1], [0,0,1,1],
    [-1,0,0,1], [1,0,0,1], [0,-1,0,1], [0,1,0,1]
], dtype=np.int64)


def systems(heads):
    # Enumerate every full rank subsystem. The determinant test uses
    # integers, and each proposed scaled inverse is checked by multiplication.
    k = heads.shape[1]
    choices = np.array(list(combinations(range(len(heads)), k)))
    a = heads[choices]//2
    assert np.array_equal(a*2, heads[choices])
    det = np.zeros(len(a), np.int64)
    for p in permutations(range(k)):
        sign = (-1)**sum(p[i] > p[j] for i in range(k) for j in range(i+1, k))
        det += sign*a[:, range(k), p].prod(axis=1)
    a = a[det != 0]
    inverse = np.rint(4*np.linalg.inv(a)).astype(np.int64)
    assert abs(inverse).max() <= 16
    assert np.all(a @ inverse == 4*np.eye(k, dtype=np.int64))
    return choices[det != 0], inverse


def high(dimension, d, count):
    k = dimension-44
    eligible = [(i, r) for i, r in count if d[0, i] >= r]
    assert all(d[0, i] == r for i, r in eligible)
    outer = [i for i, r in eligible if r == 68]
    assert len(outer) == 24
    ring = [(i, 68, 2*v[:k]) for i, v in zip(outer, ROOTS) if not v[k:].any()]
    heads = np.array([h for i, r, h in ring])
    assert len(ring) == (12 if k == 3 else 24) and not heads.sum(0).any()
    assert all(d[i, j] == 64 + v@w for (i, _, v), (j, _, w) in product(ring, repeat=2))
    if k == 4:
        multipliers = {36: 8, 44: 4, 48: 3, 52: 2}
        cap = sum(count[i, r]*multipliers.get(r, 1) for i, r in eligible)
        assert cap == 52505096
        assert cap - min(count[i, 68] for i in outer) + 81 < 52416000

    def extend(fixed):
        active = np.array([i for i, _, _ in fixed])
        lengths = np.array([r for _, r, _ in fixed])
        heads = np.array([v for _, _, v in fixed])
        choices, inverse = systems(heads)
        exact, unresolved = [], []
        for i, r in eligible:
            if r >= 68 or (r == 64 and len(fixed) == 18):
                continue
            rhs = 72-r-lengths + d[i, active]
            # Solve heads @ t <= rhs. The integral vector z represents 8*t.
            z = np.einsum('ijk,ik->ij', inverse, rhs[choices])
            z = np.unique(z[(z@heads.T <= 8*rhs).all(axis=1)], axis=0)
            target = 128*(72-r)
            squared = (z*z).sum(1)
            if (squared > target).any():
                unresolved.append((i, r))
            else:
                for v in z[squared == target]:
                    assert not (v % 8).any()
                    exact.append((i, r, v//8))
        return exact, unresolved

    candidates, uncertain = extend(ring)
    if k == 3:
        assert len(uncertain) == 8 and all(r == 44 for i, r in uncertain)
        six = [(i, r, h) for i, r, h in candidates if r == 64]
        assert len(six) == 6 and len(set(i for i, _, _ in six)) == 6
        assert min(count[i, 64] for i, _, _ in six) > 4*sum(count[p] for p in uncertain)+27
        ring += six
        candidates, uncertain = extend(ring)
    assert not uncertain
    all_heads = ring + candidates
    body = count[0, 72] + sum(count[i, r] for i, r, _ in all_heads)
    assert body == (23766954 if k == 3 else 52415976)
    # Distinct copies of one shell contain an identical body.
    for (i, r, v), (j, s, w) in combinations(all_heads, 2):
        delta = 0 if (i, r) == (j, s) else d[i, j]
        assert r+s-delta+v@w <= 72
    boundary = [(i, v) for i, r, v in all_heads if r == 44]
    assert min(count[i, 44] for i, _ in boundary) > 3**k
    signs = product((-1, 1), repeat=k)
    expected = {tuple(a*b for a, b in zip(s, p)) for s in signs
                for p in permutations([6, 4, 2, 0][:k])}
    assert {tuple(v) for i, v in boundary} == expected
    pure = np.vstack((2*np.eye(k, dtype=int), -2*np.eye(k, dtype=int)))
    if k == 4:
        pure = np.vstack((pure, list(product((-1, 1), repeat=4))))
    assert (pure @ np.array([h for _, _, h in all_heads]).T).max() <= 12
    assert (pure @ pure.T - 4*np.eye(len(pure), dtype=int)).max() <= 2
    print(f'{dimension}D body points {body}, pure heads {len(pure)}, maximum {body+len(pure)}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    dim44()
    distance, counts = table([0, 20, 20, 148])
    dim45(distance, counts)
    dim46(distance, counts)
    high(47, distance, counts)
    high(48, distance, counts)
