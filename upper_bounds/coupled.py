"""One polynomial inequality for distinct triples with their diagonal terms."""

from fractions import Fraction as Q

from .bounds import pair_poly
from .kernel import bern_map, cube, direct


def diagonal(n, Y, den, S, D, b, m):
    """Return m B(t) + W(t,t,1) in powers of t for W before symmetrizing."""
    u = pair_poly(n, S, D, [m * x for x in b])
    # At (t,t,1) the two other choices of root each contribute Z_0(t,1).
    # All their positive projected degrees vanish at the pole.
    for i in range(len(Y)):
        row = sum(Y[0][min(i, j)][abs(i - j)] for j in range(len(Y)))
        u[i] -= Q(2 * row, den)
    return u


def coupled(n, N, data):
    """Exact upper ordinates in degrees (d,d,d) plus one edge of degree 2d."""
    m = N - 1
    Y = data["Y"]
    d = len(Y) - 1
    b = data["b"]
    if (
        (data["n"], data["N"], data["bits"]) != (n, N, 232)
        or not 2 <= d <= 32
        or len(b) != 2 * d
        or any(type(t) is not int or t < 0 for t in b)
    ):
        raise ValueError("invalid coupled certificate")
    den = 1 << 232
    S, D = direct(n, Y, den)
    b = [Q(t, den) for t in b]
    u = diagonal(n, Y, den, S, D, b, m)
    margin = Q(1, 1 << 30)
    # This constant is divided by m, then averaged over the three edges.
    u[0] += sum(b) + m * margin
    L, M = bern_map(2 * d)
    edge = [sum(x * y for x, y in zip(row, u)) / (3 * m * L) for row in M]
    T, R = cube(S, D, d)
    T = [t * (m - 1) for t in T]
    R *= m
    size = max(max(map(abs, T)) // R, max(map(abs, edge)) // 1)
    bits = 113 - size.bit_length()
    if bits < 0:
        raise ValueError("coupled ordinates out of range")
    grid = 1 << bits
    volume = [-((-t * grid) // R) for t in T]
    axis = [-((-t * grid) // 1) for t in edge]
    return volume, axis, bits, margin
