"""Exclude radial and nearby pairs against 971 independently movable triples."""
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "25-27-centres-and-frames-20261212"))
import centres

# The cross product of two points is a + b cos(x) + c cos(y)
# + d cos(x)cos(y) + 12 sin(x)sin(y). Order the classes from 0 to 2.
AC = (10, 2, 2, -6)
AC2 = (6, 2, 6, -6)
AB = (8, 0, 0, -8)
BC = (8, 0, 0, 0)


def census():
    """Find the small obstruction used at each possible centre, without symmetry."""
    cert = json.loads((centres.HERE / "data/centres25.json").read_bytes())
    shell, _ = centres.exact.independent_shell()
    *_, m, group = centres.exact.reconstruct(cert, set(shell))
    v = np.array([c["shift"] for c in cert["classes"]], np.int64)[group]
    ends = np.vstack([m+v, m-v])
    assert not np.any(ends % 2) and len(ends) == 1942
    deleted = set(map(tuple, ends//2))
    x = np.array([s for s in shell if s not in deleted], np.int64)
    assert len(x) == 194618 and len(m) == 971
    # m is twice the centre. All products here are small integers, exact
    # even in binary32 (24 summands of absolute value at most 32).
    assert np.abs(x).max() <= 4 and np.abs(m).max() <= 8
    peaks = np.concatenate([(b.astype("f") @ m.T.astype("f")).max(1)
                            for b in np.array_split(x, 100)])
    assert set(peaks) == {16, 24, 32}
    # If m.x/2 >= 12, the endpoint products bound |v.x/2| by 16-m.x/2.
    # Integrality of shell products forces the two possibilities at 12.
    for block in np.array_split(x[peaks == 24], 60):
        i, j = np.nonzero(block.astype("f") @ m.T.astype("f") == 24)
        assert np.all(abs((block[i]*v[j]).sum(1)) == 8)

    high = int(sum(peaks == 32))
    middle = int(sum(peaks == 24))
    left = x[peaks == 16]
    assert len(left) == 5193
    a = left @ m.T == 16
    b = left @ v.T
    assert np.all(abs(b[a]) <= 16)
    minus, plus, zero = a & (b == -16), a & (b == 16), a & (b == 0)
    # Check every coefficient of each witness, including the direction
    # of the two arcs. No table of centre representatives is needed.
    dot = (m @ m.T, v @ m.T, m @ v.T, v @ v.T)

    def edges(coef):
        return (group[:, None] < group) & np.logical_and.reduce(
            [x == 4*y for x, y in zip(dot, coef)])

    ac, ac2, ab, bc = map(edges, (AC, AC2, AB, BC))
    two = (minus & ac.any(1)).any(1)
    reverse = ~two & ((plus.astype("f") @ ac2.astype("f") > 0) & minus).any(1)
    remaining = np.flatnonzero(~(two | reverse))
    for k in remaining:
        i, j, l = [np.flatnonzero(z[k] & (group == h))
                   for h, z in enumerate([plus, minus, zero])]
        assert np.any(ab[np.ix_(i, j)] & (
            ac[np.ix_(i, l)].astype("f") @ bc[np.ix_(j, l)].T.astype("f") > 0))
    counts = [high, middle, int(two.sum()), int(reverse.sum()), len(remaining)]
    assert counts == [118239, 71186, 3246, 957, 990]
    return counts


S = 10**6
N = 224
GAP = 68
# Margin for the rounding of the arc endpoints, in units of S^2.
ROUND = 200*S
# Allow an extra 1/4 on products between the proposed pair and a circle.
EXTRA = S*S//4


def grid():
    # Trigonometry proposes integer directions only. Verify a positively
    # oriented partition of each quadrant and the norm error separately.
    t = np.arange(N) * (2*np.pi/N)
    u = np.rint(S*np.stack([np.cos(t), np.sin(t)], axis=1)).astype(np.int64)
    assert np.array_equal(u[::N//4], S*np.array([[1, 0], [0, 1], [-1, 0], [0, -1]]))
    assert np.all(abs((u*u).sum(1)-S*S) < 2*S)
    c, s = u.T
    for _ in range(4):
        assert np.all(c[:N//4] >= 0) and np.all(s[:N//4] >= 0)
        c, s = np.roll(s, -N//4), -np.roll(c, -N//4)
    assert np.all(c*np.roll(s, -1) > s*np.roll(c, -1))
    # If the indices differ by at most GAP-1, all angles in these
    # cells are too close. The largest span is at most GAP steps.
    assert 4*GAP < 2*N
    assert np.all(3*(u*np.roll(u, -GAP, axis=0)).sum(1) > -S*S + ROUND)
    return u.T


def cells(ok):
    """Keep a closed cell if either endpoint passes the relaxed test."""
    return ok | np.roll(ok, -1)


def cross(c, s, coeff):
    a, b, d, e = coeff
    assert a + max(abs(b), abs(d)) <= 16
    z = (a*S*S + b*S*c[:, None] + d*S*c + e*c[:, None]*c + 12*s[:, None]*s)
    ok = z <= 16*S*S + ROUND
    ok |= np.roll(ok, -1, axis=0)
    return ok | np.roll(ok, -1, axis=1)


def radial(c, s, a, b, lo, hi):
    # For fixed angle the maximum against the two wings is concave
    # in lambda. The square root is rounded down in both endpoint tests.
    live = np.zeros(N, bool)
    for k in [lo, hi]:
        h = isqrt(384*(S*S-k*k))
        z = k*(a*S + b*c) + h*abs(s)
        live |= cells(z <= 16*S*S + ROUND + EXTRA)
    return live


def triples(mask):
    """Enumerate all possible unordered triples of cells in this mask."""
    u = np.flatnonzero(mask)
    i, j = np.where(u-u[:, None] >= GAP)
    l, k = np.where((u-u[j, None] >= GAP) & (u-u[i, None] <= N-GAP))
    return np.column_stack([u[i[l]], u[j[l]], u[k]])


def supports(mask):
    """For each row, test for three cyclically separated indices."""
    f = np.arange(N)
    ext = np.tile(mask, (1, 2))
    pos = np.arange(2*N)
    after = np.minimum.accumulate(np.where(ext, pos, 2*N)[:, ::-1], axis=1)[:, ::-1]
    before = np.maximum.accumulate(np.where(ext, pos, -1), axis=1)
    # Given the first cell, use the earliest second and latest third.
    return (mask & (after[:, f+GAP] + GAP <= before[:, f+N-GAP])).any(1)


def extend(options, ok, mask):
    live = []
    for block in np.array_split(options, len(options)//256+1):
        live.append(supports(ok[block].all(1) & mask))
    return options[np.concatenate(live)]


def check():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    counts = census()
    c, s = grid()
    ac, ac2, ab, bc = (cross(c, s, w) for w in (AC, AC2, AB, BC))
    intervals = [200000, 600000, 810000, 866026]
    assert 4*intervals[-1]**2 > 3*S*S
    proof = []
    for lo, hi in zip(intervals, intervals[1:]):
        def mask(a, b):
            return radial(c, s, a, b, lo, hi)

        for a, b in [(16, 0), (12, -4), (12, 4)]:
            assert not len(triples(mask(a, b)))
        plus, minus, zero = (mask(8, b) for b in [8, -8, 0])
        left, right = triples(plus), triples(minus)
        assert not len(extend(right, ac, np.ones(N, bool)))
        assert not len(extend(left, ac2, minus))
        # The last 990 sites each give a triangle of circles. Keep a
        # complete triple on each of the first two, then price the third.
        a = extend(extend(left, ab, minus), ac, zero)
        b = extend(extend(right, ab.T, plus), bc, zero)
        a_to_b = ab[a].all(1)
        a_to_c = ac[a].all(1)
        b_to_c = bc[b].all(1)
        checked = 0
        for start in range(0, len(a), 64):
            i, j = np.where(a_to_b[start:start+64][:, b].all(2))
            checked += len(i)
            for k in range(0, len(i), 256):
                t = slice(k, k+256)
                assert not supports(a_to_c[start+i[t]] & b_to_c[j[t]] & zero).any()
        proof.append(dict(lambda_millionths=[lo, hi], triples=[len(a), len(b)],
                          compatible_pairs=checked))
    return dict(sites=sum(counts), cases=counts, cells=N, gap=GAP, intervals=proof)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
