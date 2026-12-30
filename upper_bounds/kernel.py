"""Exact Gegenbauer reconstruction and Bernstein basis conversion for 3-point bounds."""

from math import comb, lcm
from fractions import Fraction as Q


def dy(pair):
    return sum(Q(float.fromhex(t)) for t in pair)


def gegen(n, d):
    # Gegenbauer C_i^((n-2)/2), power coefficients in ascending order.
    C = [[Q(1)]]
    for i in range(1, d + 1):
        row = [Q(0)] + [x * Q(2 * i + n - 4, i) for x in C[-1]]
        if i > 1:
            for j, x in enumerate(C[-2]):
                row[j] -= x * Q(i + n - 4, i)
        C.append(row)
    return C


def scale(rows):
    den = lcm(*(x.denominator for row in rows for x in row))
    return den, [[x.numerator * (den // x.denominator) for x in row] for row in rows]


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def pd(g):
    """Bareiss elimination. Reject a singular matrix as well as an indefinite one."""

    def exact(x, y):
        v, r = divmod(x, y)
        if r:
            raise ArithmeticError("nonintegral Bareiss step")
        return v

    if g != list(map(list, zip(*g))):
        raise ValueError("asymmetric")
    a = g
    den = 1
    # Fraction-free elimination of the positive pivots.
    while a:
        if a[0][0] <= 0:
            raise ValueError("nonpositive pivot")
        a, den = [
            [exact(a[0][0] * x - r[0] * y, den) for x, y in zip(r[1:], a[0][1:])]
            for r in a[1:]
        ], a[0][0]


def build(n, blocks):
    """Return S in powers of (u,v,t) over a denominator and the normalized block K."""
    d = len(blocks) - 1
    # First form the bivariate Y_k.  Use a common denominator.
    ys = []
    for k, block in enumerate(blocks):
        m = d + 1 - k
        gd, g = scale([[dy(x) for x in row] for row in block["entries"]])
        if len(g) != m or any(len(row) != m for row in g) or k != block["k"]:
            raise ValueError("block shape")
        pd(g)
        cd, c = scale([row + [0] * (m - len(row)) for row in gegen(n + 2 * k, m - 1)])
        y = matmul(list(zip(*c)), matmul(g, c))
        if k == 0:
            c1 = list(map(sum, c))
            K = [
                [Q(x * c1[i] * c1[j], gd * cd * cd) for j, x in enumerate(r)]
                for i, r in enumerate(g)
            ]
        ys.append((gd * cd * cd, y))
    S, D = expand(n, ys)
    if Q(sum(S), D) != sum(map(sum, K)):
        raise ArithmeticError("S(1,1,1)")
    return S, D, K


def direct(n, blocks, denominator, *, allow_zero=False):
    """Read the upper triangles in ascending monomial order, with row i starting at column i."""
    ys = []
    for k, block in enumerate(blocks):
        m = len(blocks) - k
        if len(block) != m or any(len(row) != m - i for i, row in enumerate(block)):
            raise ValueError("invalid upper triangle")
        y = [[block[min(i, j)][abs(i - j)] for j in range(m)] for i in range(m)]
        if any(type(x) is not int for row in y for x in row):
            raise ValueError("noninteger matrix entry")
        if not allow_zero or any(any(row) for row in y):
            pd(y)
        ys.append((denominator, y))
    return expand(n, ys)


def expand(n, ys):
    """Symmetrize the polynomial built from bivariate power coefficients."""
    d = len(ys) - 1
    L = lcm(*(v for v, _ in ys))
    # Clenshaw expansion of sum_k Y_k H_k. H_0=1, H_1=t-uv.
    # H_{k+1}=((n-3+2k)(t-uv) H_k-k (1-u^2)(1-v^2) H_{k-1})/(n-3+k).
    h = d + 1
    w = h * h
    N = h**3
    A = B = {}
    div = 1
    for k in range(d, -1, -1):
        if k < d:
            div *= n - 3 + k
        den, Y = ys[k]
        fac = (L // den) * div
        tab = [0] * N
        for i, row in enumerate(Y):
            for j, x in enumerate(row):
                tab[w * i + h * j] = x * fac
        for i, x in A.items():
            z = (n - 3 + 2 * k) * x
            tab[i + 1] += z
            tab[i + w + h] -= z
        for i, x in B.items():
            z = (k + 1) * (n - 3 + k) * x
            tab[i] -= z
            tab[i + 2 * w] += z
            tab[i + 2 * h] += z
            tab[i + 2 * w + 2 * h] -= z
        B, A = A, {i: x for i, x in enumerate(tab) if x}
    # W symmetric in u,v. S is its full symmetrization.
    S = [
        tab[i * w + j * h + k] + tab[i * w + k * h + j] + tab[j * w + k * h + i]
        for i in range(h)
        for j in range(h)
        for k in range(h)
    ]
    return S, 3 * L * div


def trans(S, h, M):
    # Multiply the outer axis of the cube by M, rotating into the last axis.
    cols = list(zip(*(S[i : i + h * h] for i in range(0, len(S), h * h))))
    return [sum(x * y for x, y in zip(col, row) if y) for col in cols for row in M]


def bern_map(d):
    # monomial t^p = product of p linear factors, times d-p unit factors
    return scale(
        [
            [
                # Clear 2^p inside the integer convolution. Construct just
                # one rational per matrix entry, even for an edge of degree 104.
                Q(
                    sum(
                        (-2) ** (p - i) * comb(r, i) * comb(d - r, p - i)
                        for i in range(max(0, p - d + r), min(r, p) + 1)
                    ),
                    2**p * comb(d, p),
                )
                for p in range(d + 1)
            ]
            for r in range(d + 1)
        ]
    )


def cube(S, D, d):
    den, M = bern_map(d)
    for i in range(3):
        S = trans(S, d + 1, M)
    return S, D * den**3


def extra(n, features):
    """Positive rank-one projected harmonics, independent of the seed blocks."""
    # Features are nonnegative multiples of H_k times two affine functions.
    # Build the symmetric polynomial in ascending powers of the three variables.
    from collections import defaultdict

    V = defaultdict(Q)
    last = {}
    cur = {(0, 0, 0): Q(1)}
    for k in range(max((row[0] for row in features), default=0) + 1):
        for degree, a, b, value in features:
            if degree != k:
                continue
            if k < 1 or value < 0:
                raise ValueError("invalid feature")
            for (i, j, t), x in cur.items():
                for l, A in enumerate((a, b)):
                    for m, B in enumerate((a, b)):
                        w = value * x * A * B / 3
                        V[i + l, j + m, t] += w
                        V[i + l, t, j + m] += w
                        V[t, i + l, j + m] += w
        nxt = defaultdict(Q)
        for (i, j, t), x in cur.items():
            w = x * Q(n - 3 + 2 * k, n - 3 + k)
            nxt[i, j, t + 1] += w
            nxt[i + 1, j + 1, t] -= w
        for (i, j, t), x in last.items():
            w = x * Q(k, n - 3 + k)
            nxt[i, j, t] -= w
            nxt[i + 2, j, t] += w
            nxt[i, j + 2, t] += w
            nxt[i + 2, j + 2, t] -= w
        last, cur = cur, nxt
    return {key: v for key, v in V.items() if v}


def increment(S, D, d, V):
    h = d + 1
    mult = lcm(D, *(x.denominator for x in V.values()))
    out = [v * (mult // D) for v in S]
    for (i, j, k), v in V.items():
        if max(i, j, k) > d:
            raise ValueError("degree overflow")
        out[(i * h + j) * h + k] += v.numerator * (mult // v.denominator)
    return out, mult
