"""Count possible common near contacts in the orthogonal complement of a pair."""

from fractions import Fraction as Q


def capacity(e, i, n=9, others=360):
    """Integer allowance over the full support of the hat centered at i/64."""
    if e not in (16, 64, 256) or not -30 <= i <= 22:
        raise ValueError("outside the common-neighbor grid")
    if not 9 <= n <= 48 or not 1 <= others <= 1 << 30:
        raise ValueError("invalid common-neighbor dimension or cardinality")
    r = n - 2
    a, b = Q(i - 1, 64), Q(i + 1, 64)
    c = 1 - Q(1, e)
    delta = (1 - c) ** 2 / (2 * (1 - b))
    parallel = c**2 / (2 * (1 + b))
    upper = Q(1, 2) - parallel + delta
    if upper < 0:
        # The projections form an obtuse set. Also use their squared sum.
        return min(others, r + 1, (1 - (1 - parallel) / upper) // 1)

    lower = 1 - Q(1, 2) / (1 + a) - delta
    if lower <= 0 or r * upper**2 >= lower**2:
        # No cubic certificate on this support. Each ramp is at most 1.
        return others
    q = upper / lower
    p = (1 + q) / (1 + r * q)
    # (x-q)(x+p)^2 in normalized r-dimensional Gegenbauer polynomials.
    constant = (2 * p - q) / r - q * p**2
    if constant <= 0 or 2 * p < q or Q(3, r + 2) + p**2 < 2 * p * q:
        raise ValueError("invalid cubic coefficients")
    return min(others, ((1 - q) * (1 + p) ** 2 / constant) // 1)


def capacities(n=9, others=360):
    return tuple(
        capacity(e, i, n, others) for e in (16, 64, 256) for i in range(-30, 23)
    )
