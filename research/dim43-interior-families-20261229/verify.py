"""Sharp 43D interior count for one cuboctahedral assignment, plus a construction."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "verifications/improved/dim41-46-p48-heads/data"
D = 10**6
CENTER = 5599
ROOTS = [5999, 2652, 5605, 5356, 4199, 285, 3713, 4479, 1586, 4719, 1589, 4722]


def require(test, label):
    if not test:
        raise ValueError(label)


def load(name, digest):
    path = DATA / name
    require(sha256(path.read_bytes()).hexdigest() == digest, name)
    with np.load(path) as data:
        return {key: data[key].astype(np.int64) for key in data.files}


geo = load("e8_geometry.npz", "52344b145c5a5a5f5c64784a63011f1981d9ee2b7080fb625e1d7bc5863239e7")
tiny = load("population_table.npz", "d5800f72f2f6cceab7918b8c88c7af434d1287ff98f56d12cd21bba5ac4612ed")["tiny"]
digits, powers, mu = (geo[k] for k in ("digits", "powers", "mu"))


def distance(i, j):
    return mu[((digits[i]-digits[j]) % 3) @ powers] // 4


def construction():
    data = np.loadtxt(HERE / "families.txt", dtype=np.int64)
    require(data.shape == (297, 5), "families")
    r, c, h = data[:, 0], data[:, 1], data[:, 2:]
    require(np.array_equal(digits @ powers, np.arange(6561)) and
            set(mu.tolist()) == {0, 8, 16, 24, 32}, "geometry")
    require((c >= 0).all() and (c < 6561).all() and
            ((-3*D <= h) & (h <= 3*D)).all(), "ranges")
    require(r.tolist() == [18]+[16]*12+[14]*45+[12]*58+[10]*181, "radii")
    require(c[:13].tolist() == [CENTER]+ROOTS and (h[0] == 0).all(), "assignment")
    H = h[1:13] // D
    vertices = {v for v in product((-1, 0, 1), repeat=3) if sum(x*x for x in v) == 2}
    require((H*D == h[1:13]).all() and set(map(tuple, H)) == vertices, "cuboctahedron")

    require(mu[CENTER] == 24 and (mu[c[r == 16]] == 32).all() and
            (mu[c[r == 14]] == 16).all() and (mu[c[r == 12]] == 24).all() and
            (mu[c[r == 10]] == 32).all(), "population classes")
    totals = [1084590, int((116235-40*tiny[ROOTS]).sum()), 45*9180, 58*495,
              int(tiny[c[r == 10]].sum())]
    require(totals == [1084590, 1388940, 413100, 28710, 3006], "populations")
    norm = r*D**2 + (h*h).sum(1)
    require((norm <= 18*D**2).all() and ((r == 14) & (norm < 18*D**2)).sum() == 42,
            "interior count")
    q = r[:, None] + r - 18 + distance(c[:, None], c)
    q[(c[:, None] == c) & (r[:, None] == r)] += 18
    np.fill_diagonal(q, 2*r-18)
    p = D**2*q + 2*(h @ h.T)
    for i, j in combinations_with_replacement(range(len(c)), 2):
        t = int(p[i, j])
        require(t <= 0 or t*t <= int(norm[i])*int(norm[j]), ("angle", i, j))
    print(f"PASS  {sum(totals):,} points from inherited P48n populations")
    return H, c[(r == 14) & (norm < 18*D**2)]


def triples(H):
    for ids in combinations(range(12), 3):
        m = H[list(ids)]
        adj = np.cross(m[[1, 2, 0]], m[[2, 0, 1]]).T
        det = int(m[0] @ adj[:, 0])
        if det:
            require(abs(det) in (1, 2), "determinant")
            inverse = (2//det)*adj
            require(np.array_equal(inverse @ m, 2*np.eye(3, dtype=int)), "inverse")
            yield list(ids), inverse


def possible(e, H, bases):
    """Can any vertex attain at least the required squared norm for 0 <= t < 1?"""
    for ids, inverse in bases:
        a, b = inverse @ (2-e[ids]), inverse.sum(1)
        require(b @ b >= 2, "strict convexity")
        lo, hi = Fraction(0), Fraction(1)
        # Intersect 12 inequalities slope*t >= intercept.
        for slope, intercept in zip(2-H @ b, H @ a+2*e-4):
            if slope > 0:
                lo = max(lo, Fraction(int(intercept), int(slope)))
            elif slope < 0:
                hi = min(hi, Fraction(int(intercept), int(slope)))
            elif intercept > 0:
                break
            if lo > hi or lo >= 1:
                break
        else:
            def excess(t):
                squared = sum((int(x)+t*int(y))**2 for x, y in zip(a, b))
                return 9*squared-4*(2+32*t+2*t*t)

            if excess(lo) >= 0 or excess(hi) > 0 or (hi < 1 and excess(hi) == 0):
                return True
    return False


def matching(labels):
    if not labels:
        return []
    x, *rest = labels
    for i, y in enumerate(rest):
        if distance(x, y) >= 4:
            sub = matching(rest[:i]+rest[i+1:])
            if sub is not None:
                return [(x, y)] + sub
    return None


def bound(H, occupied):
    labels = np.flatnonzero((mu == 16) & (distance(np.arange(len(mu)), CENTER) == 2))
    profiles = distance(labels[:, None], ROOTS) // 2
    require(len(labels) == 81 and set(profiles.flat) == {1, 2, 3}, "layer")
    bases = list(triples(H))
    keep = [possible(e, H, bases) for e in profiles]
    labels, profiles = labels[keep], profiles[keep]
    require(len(labels) == 57 and len(set(occupied)) == 42 and
            set(occupied) <= set(labels), "vertex filter")
    pairs = []
    for corner in product((-1, 1), repeat=3):
        dots = H @ corner
        rigid = ((profiles[:, dots == 2] == 1).all(1) &
                 (profiles[:, dots == 0] == 2).all(1) &
                 (profiles[:, dots == -2] >= 2).all(1))
        if rigid.sum() == 6:
            choice = matching(labels[rigid].tolist())
            require(choice is not None, "corner matching")
            pairs.extend(choice)
    require(len(pairs) == 15 and len(set(x for pair in pairs for x in pair)) == 30,
            "disjoint pairs")
    require(all(len(set(p) & set(occupied)) == 1 for p in pairs), "attainment")
    print("PASS  81 labels, 57 survive, 15 disjoint incompatible pairs")
    print("PASS  Sharp interior count 42, hence at most 48 including boundary heads")


if __name__ == "__main__":
    bound(*construction())
