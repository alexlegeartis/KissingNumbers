"""Exact pair bounds, cap capacities, triple input and harmonic quadratic floor."""

from fractions import Fraction as Q
from math import comb
from .kernel import gegen, bern_map, scale


def normalized(n, d):
    return [[x / c for x in row] for row in gegen(n, d) for c in [sum(row)]]


def unipoly(n, a):
    p = [Q(0)] * (len(a) + 1)
    for c, row in zip(a, normalized(n, len(a))[1:]):
        if c:
            for i, x in enumerate(row):
                p[i] += c * x
    return p


def pair_poly(n, S, D, a):
    d = len(a) // 2
    h = d + 1
    if len(a) != 2 * d or len(S) != h**3:
        raise ValueError("pair shape")
    p = unipoly(n, a)
    for i in range(h):
        for j in range(h):
            pos = (i * h + j) * h
            p[i + j] += Q(3 * sum(S[pos : pos + h]), D)
    return p


def capacity(n, h):
    # Project the points at height >= h to dimension n-1.
    if not Q(1, 2) < h < 1:
        raise ValueError("bad height")
    s = (Q(1, 2) - h * h) / (1 - h * h)
    if s < 0:
        return (1 - 1 / s) // 1
    r = n - 1
    if r * s * s >= 1:
        raise ValueError("cap too wide for the cubic")
    # (t-s)(t+a)^2 in the normalized Gegenbauer basis.
    a = (1 + s) / (1 + r * s)
    f0 = (2 * a - s) / r - s * a * a
    if f0 <= 0 or 2 * a < s or a * a - 2 * a * s + Q(3, r + 2) < 0:
        raise ValueError("invalid cubic")
    return (1 - s) * (1 + a) ** 2 // f0


def pairbound(p, caps):
    """Bound p(t) minus the cap prices on every closed subinterval.
    Use the smaller deduction at a shared boundary. The integer midpoint
    updates in de Casteljau subdivision round upwards on the 2^-80 lattice.
    """

    def transform(lo, hi, offset):
        d = len(p) - 1
        t = [
            (hi - lo) ** j
            * sum(p[k] * comb(k, j) * lo ** (k - j) for k in range(j, d + 1))
            / comb(d, j)
            for j in range(d + 1)
        ]
        values = [
            sum(t[j] * comb(i, j) for j in range(i + 1)) - offset for i in range(d + 1)
        ]
        return [-((-v * 2**80) // 1) for v in values]

    nodes = []
    lo = Q(-1)
    offset = sum(w for h, w in caps)
    for h, w in sorted(caps, reverse=True):
        if w < 0:
            raise ValueError("negative price")
        nodes.append(transform(lo, -h, offset))
        lo = -h
        offset -= w
    nodes.append(transform(lo, Q(1, 2), offset))
    best = max(max(row[0], row[-1]) for row in nodes)
    count = 0
    while nodes:
        row = nodes.pop()
        if max(row) <= best + 2**19:
            continue
        count += 1
        if count > 30000:
            raise ValueError("pair inconclusive")
        left = []
        right = []
        while row:
            left.append(row[0])
            right.append(row[-1])
            row = [(a + b + 1) // 2 for a, b in zip(row, row[1:])]
        best = max(best, left[-1])
        nodes.extend([right[::-1], left])
    return Q(best + 2**19, 2**80)


def lower(K, a, N, free):
    """Minimize along the specified face, then check the supporting plane.
    Exact substitution checks all slopes again, even the eliminated entries.
    """
    d = len(K) - 1
    if any(x < 0 for x in a[d:]):
        raise ValueError("signed tail")
    idx = list(free)
    if len(set(idx)) != len(idx) or not all(1 <= i <= d for i in idx):
        raise ValueError("bad free list")
    A = [[K[i][j] for j in idx] + [-K[i][0] * N - a[i - 1] / 2] for i in idx]
    for k, row in enumerate(A):
        for i in range(k + 1, len(idx)):
            m = A[i][k] / row[k]
            for j in range(k + 1, len(idx) + 1):
                A[i][j] -= m * row[j]
    z = [N] + [Q(0)] * d
    for k in reversed(range(len(idx))):
        row = A[k]
        z[idx[k]] = (
            row[-1] - sum(row[j] * z[idx[j]] for j in range(k + 1, len(idx)))
        ) / row[k]
    for i in range(1, d + 1):
        slope = a[i - 1] + 2 * sum(x * y for x, y in zip(K[i], z))
        if slope < 0 or (i in idx and slope != 0):
            raise ValueError(f"invalid supporting slope {i}")
    return sum(x * sum(y * v for y, v in zip(row, z)) for x, row in zip(z, K)) + sum(
        x * y for x, y in zip(a, z[1:])
    )


def combine(K, S, D, N, U, a, H, beta, free, cap_cost):
    b = [v + (N - 2) * h for v, h in zip(a, H + [0] * (len(a) - len(H)))]
    energy = lower(K, b, N, free)
    return (
        energy
        - cap_cost
        - (Q(sum(S), D) + (N - 1) * U + sum(b) - (N - 1) * (N - 2) * beta)
    )


def root(T, R, n, d, H, beta):
    """Round scaled Bernstein ordinates of S + beta + average(H) upwards."""
    if len(T) != (d + 1) ** 3 or len(H) > d:
        raise ValueError("triple shape")
    V = unipoly(n, H + [0] * (d - len(H)))
    return root_power(T, R, d, V, beta)


def root_power(T, R, d, V, beta, *, with_scale=False):
    """As root, with H already in ascending powers, including the constant."""
    if len(T) != (d + 1) ** 3 or len(V) > d + 1:
        raise ValueError("triple shape")
    L, M = bern_map(d)
    B = [sum(x * y for x, y in zip(row, V)) / (3 * L) for row in M]
    mul, V = scale([B, [beta]])
    U = V[0]
    b = V[1][0]
    top = [
        t * mul + R * s
        for t, s in zip(T, (i + j + k + b for i in U for j in U for k in U))
    ]
    den = R * mul
    bits = 124 - (max(map(abs, top)) // den).bit_length()
    ordinates = [-((-t << bits) // den) for t in top]
    return (ordinates, bits) if with_scale else ordinates
