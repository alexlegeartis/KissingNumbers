"""Evaluate historical general kissing bounds without floating-point rounding."""

from fractions import Fraction as Q
from math import comb, factorial, floor, isqrt

# Lower endpoints in units of 10^-80. Keep the two endpoint calculations
# independent so a floor that cannot be certified fails the build.
UNIT = 10**80
PI = Q(314159265358979323846264338327950288419716939937510582097494459230781640628620899, UNIT)
ROOT3 = Q(isqrt(3 * UNIT**2), UNIT)
R = Q(isqrt(UNIT**2 // 2), UNIT)  # sin(pi/4) = cos(pi/4)


def integrals(angle, boundary):
    """I_k(angle) = integral from zero to angle of sin(t)^k dt, k = d-2.

    boundary(k) encloses cos(angle) * sin(angle)^(k-1) on the opposite
    side from the requested integral endpoint, including k = 1.
    """
    values = [angle, 1 - boundary(1)]
    for k in range(2, 95):
        values.append(((k - 1) * values[-2] - boundary(k)) / k)
    return values


def geometry():
    """Disjoint caps and Rankin (1955), theorem 2, equation (14)."""
    endpoints = []
    for side in (0, 1):
        err = Q(side, UNIT)
        opposite = Q(1 - side, UNIT)
        pi = PI + err
        r = R + err
        sphere = integrals(pi, lambda k: -1 if k == 1 else Q(0))
        cap = integrals((PI + opposite) / 6, lambda k: (ROOT3 + err) / 2**k)

        def power(k):
            # One radical at most, even at high degrees.
            return (R + opposite if k % 2 else Q(1)) / 2**(k // 2)

        wide = integrals(pi / 4, power)
        caps, rankin = {}, {}
        for d in range(3, 97):
            k = d - 2
            caps[d] = floor(sphere[k] / cap[k])
            mass = power(d - 1) / (d - 1) - r * wide[k]
            if mass <= 0 or cap[k] <= 0:
                raise ArithmeticError(f"Invalid spherical integral in {d}D")
            rankin[d] = floor(sphere[k] * r / (2 * mass))
        endpoints.append((caps, rankin))
    if endpoints[0] != endpoints[1]:
        raise ArithmeticError("Ambiguous historical floor")
    return endpoints[0]


def gegenbauer(d):
    """Normalized Gegenbauer polynomials P_i^(d) at 1/2."""
    a, b = Q(1), Q(1, 2)
    yield a
    for i in range(1, 97):
        yield b
        a, b = b, ((2*i + d - 2)*b/2 - i*a) / (i + d - 2)


def levenshtein(d):
    """Theorem 2 in arXiv:1507.03631, specialized to s = 1/2.

    Stop at the first Levenshtein interval reaching s. Interlacing
    makes the first nonpositive sign the crossing of the largest root.
    The adjacent Jacobi polynomials (1,0) and (1,1) have the signs
    of P_k - P_{k+1} and P_k^(d+2), respectively.
    """
    p = gegenbauer(d)
    a, b = next(p), next(p)
    q = gegenbauer(d + 2)
    next(q)
    for k, (c, adjacent) in enumerate(zip(p, q), start=1):
        if b <= c:
            return floor(comb(k+d-3, k-1) * (Q(2*k+d-3, d-1) - 2*(a-b)/b))
        if adjacent <= 0:
            return floor(comb(k+d-2, k) * (Q(2*k+d-1, d-1) - 3*(b-c)/(b+c)))
        a, b = b, c
    raise ArithmeticError(f"No interval in {d}D")


def _moments(n, prev, side):
    """Fixed-point enclosure of E[(1 - sum U_i²)^m], U uniform on the simplex."""
    row = [UNIT]
    for m in range(1, len(prev)):
        a = (n-1) * (n * prev[m] + 2*m * row[-1])
        b = n * (n+2*m-1)
        row.append((a + side*(b-1)) // b)
    return row


def _solid(n, t, moments, side):
    """Spherical fraction of a regular simplex with vertex inner products 1/t.

    Expand the radial Gaussian integral in positive powers of 1 - sum U_i².
    Round down or up at each division. The tail uses a geometric majorant
    since c_(m+1)/c_m decreases with m, and every moment is at most 1.
    """
    coef = total = UNIT
    for m in range(1, len(moments)):
        a, b = (n+2*m-2)*(t-1), 2*m*t
        coef = (coef*a + side*(b-1)) // b
        total += (coef*moments[m] + side*(UNIT-1)) // UNIT
    if a >= b:
        raise ArithmeticError("Series too short")
    if side:
        total += (coef*a + b-a-1) // (b-a)
    det = (t+n-1)*(t-1)**(n-1)
    root = Q(isqrt(det * UNIT**2 // t**n) + side, UNIT)
    # Gamma(n/2) / pi^(n/2), with the square root of pi canceled in odd n.
    k = n // 2
    gamma = Q(factorial(2*k), 4**k * factorial(k)) if n % 2 else Q(factorial(k-1))
    pi = PI + Q(1-side, UNIT)
    return root * gamma * total / (UNIT * 2 * pi**k * factorial(n-1))


def simplex():
    """Coxeter–Böröczky. Each of the n vertex figures has inner product 1/3."""
    results = []
    for side in (0, 1):
        previous = [UNIT] + [0]*420
        opposite = previous
        floors = {}
        for n in range(2, 97):
            current = _moments(n, opposite, 1-side)
            if n >= 3:
                angle = _solid(n-1, 3, previous, side)
                volume = _solid(n, 2, current, 1-side)
                floors[n] = floor(n * angle / volume)
            previous = _moments(n, previous, side)
            opposite = current
        results.append(floors)
    if results[0] != results[1]:
        raise ArithmeticError("Ambiguous simplex floor")
    return results[0]
