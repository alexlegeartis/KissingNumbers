"""Count possible common near contacts in the seven-dimensional complement."""

from fractions import Fraction as Q


def capacity(e, i):
    """Integer allowance over the full support of the hat centered at i/64."""
    if e not in (16, 64, 256) or not -30 <= i <= 22:
        raise ValueError("outside the common-neighbor grid")
    a, b = Q(i - 1, 64), Q(i + 1, 64)
    c = 1 - Q(1, e)
    delta = (1 - c) ** 2 / (2 * (1 - b))
    parallel = c**2 / (2 * (1 + b))
    upper = Q(1, 2) - parallel + delta
    if upper < 0:
        # The projections form an obtuse set. Also use their squared sum.
        return min(8, (1 - (1 - parallel) / upper) // 1)

    lower = 1 - Q(1, 2) / (1 + a) - delta
    if lower <= 0 or 7 * upper**2 >= lower**2:
        raise ValueError("cannot apply the cubic bound")
    q = upper / lower
    p = (1 + q) / (1 + 7 * q)
    # (x-q)(x+p)^2 in normalized 7D Gegenbauer polynomials.
    constant = (2 * p - q) / 7 - q * p**2
    if constant <= 0 or 2 * p < q or Q(1, 3) + p**2 < 2 * p * q:
        raise ValueError("invalid cubic coefficients")
    return ((1 - q) * (1 + p) ** 2 / constant) // 1


def capacities():
    return tuple(capacity(e, i) for e in (16, 64, 256) for i in range(-30, 23))
