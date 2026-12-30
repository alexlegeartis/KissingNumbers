"""One polynomial inequality for distinct triples with their diagonal terms."""

from fractions import Fraction as Q

from .bounds import pair_poly
from .kernel import bern_map, cube, direct


def compact_blocks(data):
    """Round the global matrices to 48 fractional bits and omit tiny terms.

    The storage scale stays at 2^232 so the same exact reader can be used.
    No decision about validity relies on the size of the rounding error.
    """
    if data["bits"] != 232:
        raise ValueError("unexpected global scale")
    unit = 1 << (232 - 48)
    tiny = 1 << (232 - 40)

    def rounded(x):
        return (x + unit // 2) // unit * unit

    blocks = []
    for block in data["Y"]:
        mass = sum(abs(x) * (1 if j == 0 else 2) for row in block for j, x in enumerate(row))
        if mass <= tiny:
            blocks.append([[0] * len(row) for row in block])
        else:
            # The maximum absolute row sum of the rounding error is
            # at most half a unit times the order of the block.
            shift = (len(block) + 1) // 2 * unit
            blocks.append([[rounded(row[0]) + shift, *map(rounded, row[1:])] for row in block])
    return dict(data, Y=blocks, b=[0 if x <= tiny else rounded(x) for x in data["b"]])


def diagonal(n, Y, den, S, D, b, m):
    """Return m B(t) + W(t,t,1) in powers of t for W before symmetrizing."""
    u = pair_poly(n, S, D, [m * x for x in b])
    # At (t,t,1) the two other choices of root each contribute Z_0(t,1).
    # All their positive projected degrees vanish at the pole.
    for i in range(len(Y)):
        row = sum(Y[0][min(i, j)][abs(i - j)] for j in range(len(Y)))
        u[i] -= Q(2 * row, den)
    return u


def coupled(n, N, data, *, compact=False, reuse=False):
    """Exact upper ordinates in degrees (d,d,d) plus one edge of degree 2d."""
    m = N - 1
    Y = data["Y"]
    d = len(Y) - 1
    b = data["b"]
    if (
        (data["n"], data["N"], data["bits"]) != (n, N, 232)
        or not 2 <= d <= 52
        or len(b) != 2 * d
        or any(type(t) is not int or t < 0 for t in b)
    ):
        raise ValueError("invalid coupled certificate")
    den = 1 << 232
    S, D = direct(n, Y, den, allow_zero=compact)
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
    # Use the remaining input bit at the smaller targets. The C++ reader
    # still enforces the same strict 114-bit magnitude limit.
    bits = (114 if reuse else 113) - size.bit_length()
    if bits < 0:
        raise ValueError("coupled ordinates out of range")
    grid = 1 << bits
    volume = [-((-t * grid) // R) for t in T]
    axis = [-((-t * grid) // 1) for t in edge]
    return volume, axis, bits, margin
