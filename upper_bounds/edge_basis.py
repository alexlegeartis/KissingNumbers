"""Conditioning for the optional coupled search. Proof replay uses monomials."""

import math
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache

import numpy as np
from numpy.polynomial import chebyshev

from .refine_9 import monomials


def evaluate(t, d, k, jacobi):
    """Columns T_j(y) or P_j^(0,k)(y), where y = (4t+1)/3."""
    y = (4 * t + 1) / 3
    if not jacobi:
        return chebyshev.chebvander(y, d)
    p = [np.ones_like(t)]
    if d:
        p.append(((k + 2) * y - k) / 2)
    for j in range(1, d):
        s = 2 * j + k
        p.append(
            ((s + 1) * (s * (s + 2) * y - k * k) * p[-1]
             - 2 * j * (j + k) * (s + 2) * p[-2])
            / (2 * (j + 1) * (j + k + 1) * s)
        )
    return np.array(p).T


@lru_cache(maxsize=128)
def coefficients(d, k, jacobi):
    """Integer coefficient rows in powers of t, with common denominator 3^d."""
    if not jacobi:
        return monomials(d)
    p = np.zeros((d + 1, d + 1), dtype=object)
    p[0, 0] = 1
    if d:
        p[1, :2] = [1 - k, 2 * (2 + k)]
    for j in range(1, d):
        s = 2 * j + k
        r = (s + 1) * (s * (s + 2) - 3 * k * k) * p[j]
        r[1:] += 4 * (s + 1) * s * (s + 2) * p[j, :-1]
        r -= 18 * j * (j + k) * (s + 2) * p[j - 1]
        den = 2 * (j + 1) * (j + k + 1) * s
        if (r % den).any():
            raise ArithmeticError("nonintegral Jacobi numerator")
        p[j + 1] = r // den
    for j in range(d):
        p[j] *= 3 ** (d - j)
    return p.tolist()


@lru_cache(maxsize=128)
def inverse(d, k, jacobi):
    """Expand powers of t by multiplying the previous row by t exactly."""
    rows = [[Q(1)] + [Q(0)] * d]
    for i in range(d):
        row = [Q(0)] * (d + 1)
        for j, a in enumerate(rows[-1][:i + 1]):
            row[j] -= a / 4
            if jacobi:
                s = 2 * j + k
                row[j + 1] += a * Q(3 * (j + 1) * (j + k + 1), 2 * (s + 1) * (s + 2))
                if s:
                    row[j] += a * Q(3 * k * k, 4 * s * (s + 2))
                if j:
                    row[j - 1] += a * Q(3 * j * (j + k), 2 * s * (s + 1))
            else:
                row[j + 1] += a * Q(3, 8)
                row[abs(j - 1)] += a * Q(3, 8)
        rows.append(row)
    den = math.lcm(*(x.denominator for row in rows for x in row))
    return np.array([[int(x * den) for x in row] for row in rows], dtype=object), den


def factor(matrix, den):
    """Delay binary64 rounding until after factorization of the Gram matrix."""
    with localcontext() as ctx:
        ctx.prec = 200
        lower = []
        for i, row in enumerate(matrix):
            a = []
            for j in range(i + 1):
                prev = a if i == j else lower[j]
                pivot = Decimal(row[j]) / den - sum(x * y for x, y in zip(a, prev))
                a.append(pivot.sqrt() if j == i else pivot / prev[j])
            lower.append(a + [Decimal(0)] * (len(matrix) - i - 1))
        return np.array(lower, dtype=float)


def normalization(size):
    return 1 << max(0, (size * size).bit_length() - 13)


def start(data, jacobi):
    """Recover factors from a published coupled witness with its existing degree."""
    scale = (1 << data["bits"]) * normalization(data["N"])
    b = np.array([v / scale for v in data["b"]])
    blocks = []
    for k, triangle in enumerate(data["Y"]):
        r = range(len(triangle))
        gram = np.array([[triangle[min(i, j)][abs(i - j)] for j in r] for i in r], dtype=object)
        t, den = inverse(len(triangle) - 1, k, jacobi)
        blocks.append(factor(t.T @ gram @ t, scale * den * den))
    return b, blocks
