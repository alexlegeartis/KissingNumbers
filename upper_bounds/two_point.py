"""All-degree comparison with the unrestricted Delsarte polynomial method."""

from fractions import Fraction as R
from math import comb

from .bands import peak, powers, upper

U = 1 << 156


def tail(n, h, nodes, weights):
    """Bound every degree >= 2h by one even moment of the integral formula."""
    # coef[j]/den is the 2j-th moment of a coordinate in dimension n-1.
    coef = [1]
    den = 1
    for j in range(1, h + 1):
        a = n + 2 * j - 3
        coef = [x * a for x in coef] + [coef[-1] * (2 * j - 1)]
        den *= a
    coeff = [x * comb(h, j) for j, x in enumerate(coef)]
    total = 0
    for t, w in zip(nodes, weights):
        a = t * t
        b = U * U - a
        p = coeff[0]
        r = 1
        for c in coeff[1:]:
            r *= b
            p = p * a + c * r
        total += w * p
    return total < U ** (2 * h + 1) * den


def verify(n, row):
    """Certify both sides of the integer floor for the pure two-point LP."""
    L = row["lp"]
    t, w, f = row["nodes"], row["weights"], row["dual"]
    if (
        type(L) is not int
        or L <= 1
        or len(t) != len(w)
        or not t
        or any(type(x) is not int for x in t + w + f)
        or min(t) < -U
        or max(t) > U // 2
        or min(w) <= 0
        or U + sum(w) < L * U
    ):
        raise ValueError("bad pair data")
    if not f or f[0] <= 0 or min(f) < 0 or sum(f) // f[0] != L:
        raise ValueError("bad LP coefficients")
    p = powers(n, [R(k, U) for k in f])
    if peak(upper(p, R(-1), R(1, 2), len(p) - 1)) > 0:
        raise ValueError("LP sign failed")
    h = 64
    if not tail(n, h, t, w):
        raise ValueError("harmonic tail failed")
    # cur[j]/D is P_i(nodes[j]/U). Track the previous denominator
    # ratio exactly, including the exceptional first step.
    last = [1] * len(t)
    cur = t
    D = U
    for i in range(1, 2 * h):
        if D * U + sum(a * b for a, b in zip(w, cur)) < 0:
            raise ValueError(("negative harmonic", i))
        scale = 1 if i == 1 else n + i - 3
        last, cur = (
            cur,
            [
                (n + 2 * i - 2) * x * y - i * U**2 * scale * z
                for x, y, z in zip(t, cur, last)
            ],
        )
        D *= U * (n + i - 2)
    return L
