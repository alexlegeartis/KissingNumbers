"""Exact LP bounds for spherical caps and counts of ordered triples."""

from fractions import Fraction as Q
from math import comb

from .bounds import unipoly


def nonpositive(p, end):
    """Prove p <= 0 on [-1, end] by exact Bernstein subdivision."""
    d = len(p) - 1
    t = [
        (end + 1) ** j
        * sum(p[k] * comb(k, j) * (-1) ** (k - j) for k in range(j, d + 1))
        / comb(d, j)
        for j in range(d + 1)
    ]
    b = [sum(t[j] * comb(i, j) for j in range(i + 1)) for i in range(d + 1)]
    stack = [(b, 0)]
    while stack:
        row, depth = stack.pop()
        if max(row) <= 0:
            continue
        if depth >= 40 or row[0] > 0 or row[-1] > 0:
            raise ValueError("unverified cap polynomial")
        lo, hi = [], []
        while row:
            lo.append(row[0])
            hi.append(row[-1])
            row = [(a + b) / 2 for a, b in zip(row, row[1:])]
        stack.extend([(lo, depth + 1), (hi[::-1], depth + 1)])


def count(n, h, coeffs):
    """Cap bound at +x, or at -x for h >= 7/16. Exclude the root x."""
    if not Q(1, 4) <= h <= Q(13, 16):
        raise ValueError("invalid cap height")
    if not coeffs or any(type(c) is not int or c < 0 for c in coeffs):
        raise ValueError("invalid cap coefficients")
    q = (Q(1, 2) - h * h) / (1 - h * h)
    a = [Q(t, 2**44) for t in coeffs]
    p = unipoly(n - 1, a)
    p[0] += 1
    nonpositive(p, q)
    # floor(f(1)) plus one possible point at height above 7/8.
    return 2 + sum(a) // 1


def price(n, N, details):
    """Return the cost after division by N and the box tests for the verifier."""
    if not details:
        return Q(0), []
    caps = {Q(k): count(n, Q(k), a) for k, a in details["polynomials"].items()}
    unit = 1 << 32
    cost = Q(0)
    rules = []
    for h, s, r, charge in details["rules"]:
        h, s, r, charge = map(Q, (h, s, r, charge))
        if not 0 < charge <= 1 or (h and h < Q(7, 16)) or not 0 <= r <= s <= Q(1, 2):
            raise ValueError("invalid triple price")
        if any((v * unit).denominator != 1 for v in (h, s, r)):
            raise ValueError("non-dyadic threshold")
        if h and s and not r:
            bound = 6 * caps[h] * caps[s]
        elif not h and r:
            bound = (3 if r == s else 6) * caps[r] * caps[s]
        elif h and not s:
            bound = 3 * (N - 2) * caps[h]
        else:
            raise ValueError("unsupported cap combination")
        cost += charge * bound
        rules.append((int(unit * h), int(unit * s), int(unit * r), charge))
    return cost, rules
