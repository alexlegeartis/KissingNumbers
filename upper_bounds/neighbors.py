"""Exact local restrictions for excluding 361 points in dimension nine."""

from fractions import Fraction as Q
from math import ceil, comb, lcm

from .kernel import direct, pd, scale, trans

SLOPES = (96, 256)
DEGREE = 11
CUTOFF_SCALE = 1 << 21


def adaptive():
    """Slopes and common-neighbor allowances on negative edge supports."""
    for i in range(-75, -3):
        L = 1 + Q(i + 1, 128)
        j = min(9, L // (1 - L))
        k = j + 1
        e = 1
        if j == 9:
            # Positive weight implies membership in a strict obtuse cap.
            while (e - 1) ** 2 < L * e**2:
                e += 1
        else:
            # At k=j+1, the bound k-e*(k-sqrt(L*k*(k+1))) must be <= j.
            while (k * e - 1) ** 2 <= L * k * (k + 1) * e**2:
                e += 1
        yield e
        yield j


def cutoff(e):
    if type(e) is not int or e not in SLOPES:
        raise ValueError("invalid neighborhood slope")
    a = Q(1, 2) - Q(1, e)
    s = (Q(1, 2) - a * a) / (1 - a * a)
    upper = ceil(s * CUTOFF_SCALE)
    if Q(upper, CUTOFF_SCALE) >= Q(3, 8) - Q(1, 1 << 32):
        raise ValueError("projected dot product outside the table")
    return upper


def local_cube(S, denominator, upper):
    """Bernstein ordinates on [-1,upper/2^21]^3 rounded towards +infinity."""
    d = DEGREE
    s = Q(upper, CUTOFF_SCALE)
    den, matrix = scale([
        [
            sum(
                Q(comb(r, i) * comb(d - r, j - i) * (-1) ** (j - i), comb(d, j)) * s**i
                for i in range(max(0, j - d + r), min(j, r) + 1)
            )
            for j in range(d + 1)
        ]
        for r in range(d + 1)
    ])
    for _ in range(3):
        S = trans(S, d + 1, matrix)
    return [-((-x << 60) // (denominator * den**3)) for x in S]


def projection(block):
    """Recover both the triple and pair polynomials from the same Gram blocks."""
    upper = cutoff(block["e"])
    Y, bias = block["Y"], block["bias"]
    if (
        len(Y) != DEGREE + 1
        or len(bias) != DEGREE + 2
        or any(type(x) is not int for x in bias)
        or bias[-1] <= 0
    ):
        raise ValueError("invalid local block dimensions or bias")
    denominator = bias[-1]
    S, den = direct(8, Y, denominator)
    # Include the constant vector in the degree-zero block. Checking
    # only its principal submatrix would leave the linear terms free.
    gram = [
        [Y[0][min(i, j)][abs(i - j)] for j in range(DEGREE + 1)] + [bias[i]]
        for i in range(DEGREE + 1)
    ]
    pd(gram + [bias])

    # The rooted diagonal is sum_k (1-t^2)^k Z_k(t,t).
    p = [2 * x for x in bias[:-1]] + [0] * DEGREE
    for k, triangle in enumerate(Y):
        for i, row in enumerate(triangle):
            for offset, x in enumerate(row):
                for r in range(k + 1):
                    p[2 * (i + r) + offset] += (
                        (2 if offset else 1) * x * (-1) ** r * comb(k, r)
                    )
    return [Q(x, denominator) for x in p], local_cube(S, den, upper), upper


def cells(poly):
    """Upper power coefficients for p((a+z)/128), with 0 <= z <= 1."""
    d = len(poly) - 1
    common = lcm(*(x.denominator for x in poly))
    row = [(x * common).numerator * 128 ** (d - j) for j, x in enumerate(poly)]
    den = common * 128**d
    for a in range(-128, 48):
        # Horner substitution using integer coefficients throughout.
        P = [row[-1]]
        for x in row[-2::-1]:
            P = [x + a * P[0], *(u + a * v for u, v in zip(P, P[1:])), P[-1]]
        for x in P:
            value = -((-x) // den)
            if not -(1 << 63) <= value < 1 << 63:
                raise ValueError("local correction does not fit int64")
            yield value


def corrections(data, check_local):
    """Only release the pair corrections after both projected checks pass."""
    if (
        (data["n"], data["N"]) != (9, 361)
        or len(data["prices"]) != 438
        or tuple(b["e"] for b in data["local"]) != SLOPES
    ):
        raise ValueError("invalid neighborhood certificate")
    prices = data["prices"]
    extra = [*prices[227:299], *adaptive(), *prices[299:436], len(SLOPES)]
    for block, price in zip(data["local"], prices[436:]):
        p, volume, upper = projection(block)
        check_local(DEGREE, volume, upper)
        extra.extend((block["e"], price, 2 * DEGREE))
        extra.extend(cells([price * (data["N"] - 2) * x for x in p]))
    return extra
