"""Exact projected cap certificates generated from rational squared heights."""

from fractions import Fraction as R
from functools import lru_cache
from math import comb

from .bounds import normalized


def times(p, q):
    r = [R(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def value(p, t):
    v = 0
    for a in reversed(p):
        v = v * t + a
    return v


basis = lru_cache(maxsize=256)(normalized)


def coefficients(p, n):
    p = list(p)
    c = []
    for row in reversed(basis(n, len(p) - 1)):
        k = p[len(row) - 1] / row[-1]
        for j, x in enumerate(row):
            p[j] -= k * x
        c.append(k)
    return c[::-1]


def kernel(n, s, d):
    """Expand (t-s) Z(t)^2, with one extra factor 1+t in even degree.

    Use a Jacobi reproducing kernel to choose Z. Only the exact
    coefficients of the product matter for validity.
    """
    k = (d + 1) // 2
    even = d % 2 == 0
    m = n + 2 * even
    P = basis(m, k)
    z = [R(0)] * k
    for j in range(k):
        weight = comb(m + j - 1, j) - (comb(m + j - 3, j - 2) if j >= 2 else 0)
        if even:
            r = P[j]
        else:
            r = []
            u = R(0)
            for x, y in zip(P[j], P[j + 1]):
                u += x - y
                r.append(u)
            weight *= P[j][-1] / P[j + 1][-1]
        v = weight * value(r, s)
        for i, x in enumerate(r):
            z[i] += x * v
    p = times([-s, R(1)], times(z, z))
    if even:
        p = times([1, 1], p)
    return coefficients(p, n)


@lru_cache(maxsize=512)
def capacity(n, h2):
    """Bound the projected code. The caller must justify the angle.

    h2 is the *squared* height in dimension n. The projection lives in
    dimension n-1. For negative q use the norm of the sum directly.
    """
    if not R(1, 64) <= h2 < 1:
        raise ValueError("bad height")
    q = (R(1, 2) - h2) / (1 - h2)
    if q < 0:
        return int(1 - 1 / q)
    # The sign test chooses trial degrees. It is not a bound.
    for d in range(2, 36):
        k = (d + 1) // 2
        P = basis(n - 1 + 2 * (d % 2 == 0), k + 1)
        if value(P[k], q) > (value(P[k + 1], q) if d % 2 else 0):
            continue
        c = kernel(n - 1, q, d)
        if c[0] > 0 and min(c) >= 0:
            return int(sum(c) / c[0])
    raise ValueError("no projected polynomial")
