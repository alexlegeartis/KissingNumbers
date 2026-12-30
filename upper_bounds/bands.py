"""Exact upper bounds from conditional cap counts and projected neighbors."""

from fractions import Fraction as R
from math import comb, lcm

from .cap_polynomials import basis, capacity

SCALE = 1 << 112
HALF = R(1, 2)


def powers(n, c):
    """Convert a normalized Gegenbauer expansion to ascending powers."""
    p = [R(0)] * len(c)
    for a, r in zip(c, basis(n, len(c) - 1)):
        for k, x in enumerate(r):
            p[k] += x * a
    return p


def ordinates(p, lo, hi, d):
    """Exact Bernstein coefficients of p on [lo,hi], elevated to degree d."""
    if len(p) > d + 1 or lo >= hi:
        raise ValueError("invalid Bernstein interval")
    # Clear denominators before substituting t=(a+(b-a)u)/H.
    D = lcm(*(x.denominator for x in p))
    H = lcm(lo.denominator, hi.denominator)
    a = int(lo * H)
    b = int(hi * H)
    degree = len(p) - 1
    c = [int(x * D) * H ** (degree - i) for i, x in enumerate(p)]
    T = lcm(*(comb(d, i) for i in range(degree + 1)))
    t = [
        sum(c[i] * comb(i, j) * a ** (i - j) for i in range(j, degree + 1))
        * (b - a) ** j
        * (T // comb(d, j))
        for j in range(degree + 1)
    ]
    return [
        sum(comb(i, j) * v for j, v in enumerate(t) if j <= i) for i in range(d + 1)
    ], T * D * H**degree


def upper(p, lo, hi, d):
    b, D = ordinates(p, lo, hi, d)
    return [-((-x * SCALE) // D) for x in b]


def peak(b):
    """Upper bound on a univariate maximum. Every exit retains an upper bound."""
    best = max(b[0], b[-1])
    stack = [(b, 0)]
    while stack:
        r, depth = stack.pop()
        top = max(r)
        if top <= best:
            continue
        if top - best <= 1 << 26 or depth == 66:
            best = top
            continue
        lo = []
        hi = []
        while r:
            lo.append(r[0])
            hi.append(r[-1])
            r = [(a + c + 1) // 2 for a, c in zip(r, r[1:])]
        best = max(best, lo[-1])
        stack.extend([(lo, depth + 1), (hi[::-1], depth + 1)])
    return R(best, SCALE)


def stationary(poly):
    """Enclose every positive interior stationary value, including split points.

    Strictly monotone ordinates exclude zero derivatives even at the ends.
    The exact integer subdivision multiplies each denominator by 2**d.
    """
    d = len(poly) - 1
    row, D = ordinates(poly, R(-1), HALF, d)
    # For constant polynomials the moving endpoints suffice.
    if len(set(row)) == 1:
        return []
    out = []
    stack = [(row, R(-1), HALF, D, 0)]
    while stack:
        p, a, b, den, depth = stack.pop()
        if (
            max(p) <= 0
            or all(x > y for x, y in zip(p, p[1:]))
            or all(x < y for x, y in zip(p, p[1:]))
        ):
            continue
        if depth == 52:
            out.append((a, b, R(max(p), den)))
            continue
        lo = []
        hi = []
        while p:
            lo.append(p[0] << (len(p) - 1))
            hi.append(p[-1] << (len(p) - 1))
            p = [x + y for x, y in zip(p, p[1:])]
        mid = (a + b) / 2
        stack.extend(
            [(lo, a, mid, den << d, depth + 1), (hi[::-1], mid, b, den << d, depth + 1)]
        )
    return out


def dyadics(values):
    if not values or any(type(x) is not int for x in values):
        raise ValueError("expected integer coefficients")
    return [R(x, 1 << 108) for x in values]


def projected_capacity(n, h2):
    """For strictly negative products, at most n points fit in R^(n-1)."""
    count = capacity(n, h2)
    return min(n, count) if h2 > HALF else count


def intersection_capacity(n, a, end, *, mean=None):
    """Heights in [a,1/2], optionally with a stronger lower bound on their mean."""
    b = a if mean is None else mean
    if not a <= b <= HALF:
        raise ValueError("invalid common-neighbor height")
    h2 = 2 * b * b / (1 + end)
    count = projected_capacity(n, h2)
    if h2 >= HALF:
        return count
    # After removing y+z, the squared coordinate along y-z is at most
    # delta when t >= -1/4. The other case has at most 12 points.
    # A large mean also forces the two heights closer together.
    delta = 3 * min(HALF - a, 1 - 2 * b) ** 2
    q = ((HALF - h2) / (1 - h2) + delta) / (1 - delta)
    if q > R(3, 10):
        return count
    # Reuse the cap polynomial with product q in dimension n-2.
    second = capacity(n - 1, (HALF - q) / (1 - q))
    return min(count, max(12, second))


def layer_peak(n, a, end, lo, hi, p, row, count, stationary_boxes, layers, original):
    """Upper bound on f plus the score sum. See LAYERS.md for the sorted-count proof."""
    if not (R(-1, 8) <= lo < hi <= end <= HALF):
        raise ValueError("invalid layer interval")
    d = len(row) - 1

    def endpoint(h):
        return upper(p, (lo - h*h) / (1 - h*h), (hi - h*h) / (1 - h*h), d)

    right = endpoint(a)
    # Both terms are available at every threshold. Skip if no gain is possible.
    base = max(peak(row), peak([x + count*y for x, y in zip(row, right)]))
    if base >= original:
        return original
    tail = count
    groups = []
    for j in range(1, layers):
        b = a + (HALF - a) * j / layers
        limit = min(tail, intersection_capacity(n, a, end, mean=b))
        if limit < tail:
            groups.append((tail - limit, b))
            tail = limit
    if not groups:
        return original

    def choices(b):
        # Polynomial ordinates use SCALE. Constant offsets stay rational until
        # after peak(), including when a stationary point lies on a cell face.
        rate = max((value for start, r, value in stationary_boxes
                    if lo < b*b + (1 - b*b)*r and start < hi), default=R(0))
        return [(endpoint(b), 0), (right, 0), ([0] * (d + 1), rate)]

    # Keep the high group coupled with each lower group in turn.
    # The same f and tail occur in every summand of a convex combination.
    lead = [([x + tail*y for x, y in zip(row, q)], tail*c) for q, c in choices(HALF)]
    rest = count - tail
    total = R(0)
    for weight, b in groups:
        best = base
        for q, c in choices(b):
            for main, offset in lead:
                v = peak([x + rest*y for x, y in zip(main, q)]) + offset + rest*c
                best = max(best, v)
        # Both intervals lie in the original projection interval.
        total += weight * min(original, best)
    return total / rest


def evaluate(n, data, *, shared=False, narrow=False, joint=False):
    """Return the exact rational bound before the integer floor."""
    from . import ranks

    if type(n) is not int or not 49 <= n <= 96:
        raise ValueError("bad dimension")
    c = dyadics(data["f"])
    if min(c) < 0 or c[0] != 1:
        raise ValueError("bad f")
    f = powers(n, c)
    # The original archive omits mass. Keep its exact rounding and counts
    # for historical replay, even where we can now prove something stronger.
    refined = "mass" in data
    intersection = ranks.two_coordinates if narrow else intersection_capacity
    if (shared or narrow or joint) and not refined:
        raise ValueError("rank bounds require the refined cap counts")
    layers = data.get("layers", 1)
    if type(layers) is not int or layers < 1 or (layers > 1 and not refined):
        raise ValueError("invalid layers")
    count = projected_capacity if refined else capacity
    mass = dyadics([data.get("mass", 0)])[0]
    if mass < 0:
        raise ValueError("negative squared-height price")
    cost = sum(c) + mass
    cuts = {
        R(-1),
        R(-867, 1000),
        R(-3, 4),
        R(-7, 10),
        R(-13, 20),
        R(-3, 5),
        R(-11, 20),
        HALF,
        R(-1, 2),
        R(-9, 20),
        R(9, 20),
        R(2, 5),
    }
    if refined:
        # In each added strip [h,2h] the derivative test still applies.
        cuts.update({R(k, 8) for k in (-2, -1, 1, 2)})
    if mass:
        # Split near the kink of max(0, 2t^2-1). Validity does not
        # depend on which side of the kink this rational falls on.
        cuts.add(R(-707106781186547525, 10**18))
    charges = []
    for h, A, fee in data["caps"]:
        h = R(h)
        A = R(A)
        fee = dyadics([fee])[0]
        if not (
            HALF < h <= A < 1
            and A * h > HALF
            and A * A + h * h - A * h > R(3, 4)
            and fee > 0
        ):
            raise ValueError(("bad cap", h, A, fee))
        m = count(n, h * h)
        cost += fee * m
        cuts.update([-h, -A])
        # The deeper threshold uses the remainder of this same cap budget.
        charges.extend([(-h, fee), (-A, fee * (m - 1))])
    a = HALF
    bonus = 0
    common = {}
    z = []
    p = []
    d = max(len(f) - 1, 2 if mass else 0)
    if "band" in data:
        a, M, Q, ends = data["band"]
        a = R(a)
        Q = dyadics(Q)
        if not (
            R(9, 20) < a < HALF
            and type(M) is int
            and M > 0
            and Q[0] > 0
            and min(Q) >= 0
        ):
            raise ValueError("bad band")
        p = powers(n - 1, Q)
        d = max(d, len(p) - 1)
        bonus = 2 * M * Q[0] - sum(Q)
        cost += Q[0] * M * M
        for t in map(R, ends):
            if not 2 * a * a - 1 < t <= HALF:
                raise ValueError("invalid range")
            common[t] = (
                intersection(n, a, t) if refined
                else capacity(n, 2 * a * a / (1 + t))
            )
        if HALF not in common:
            raise ValueError("missing final endpoint")
        cuts.update([a, 2 * a * a - 1, *common])
        # Every critical point in [l,r] can occur only for original
        # inner products in [a^2+(1-a^2)l, 1/4+(3/4)r].
        for left, right, k in stationary(p):
            q = a * a + (1 - a * a) * left
            s = R(1, 4) + R(3, 4) * right
            if q <= HALF:
                z.append((q, right, k))
                cuts.update([q, min(s, HALF)])
    cuts = sorted(cuts)
    bounds = []
    for lo, hi in zip(cuts, cuts[1:]):
        row = upper(f, lo, hi, d)
        v = peak(row)
        if mass and hi < 0 and lo * lo > HALF:
            # Subtract mass * max(0, 2t^2-1). Both polynomials are
            # upper bounds, including on an interval straddling the kink.
            charge = upper([mass, R(0), -2 * mass], lo, hi, d)
            v = min(v, peak([x + y for x, y in zip(row, charge)]))
        if common and lo >= 2 * a * a - 1:
            end = min(t for t in common if t >= hi)
            m = common[end]
            if narrow and hi < end:
                # The actual cell may stop before the archived count interval.
                end = hi
                m = min(m, intersection(n, a, end))
            # A positive maximum in the projection interval is stationary
            # or occurs at a moving endpoint (possibly clipped at -1).
            rate = max([R(0)] + [k for q, r, k in z if 4 * lo < 1 + 3*r and hi > q])
            if hi <= -HALF:
                rate = max(rate, sum((-1) ** i * x for i, x in enumerate(p)))
            v += rate * m
            for h in (a, HALF):
                if lo < 2 * h * h - 1:
                    continue
                q = upper(p, (lo - h * h) / (1 - h * h), (hi - h * h) / (1 - h * h), d)
                v = max(v, peak([x + m * y for x, y in zip(row, q)]))
            if layers > 1 and lo >= R(-1, 8) and m > 1 and v > (bonus if lo >= a else 0):
                if joint:
                    v = ranks.common_peak(n, a, end, lo, hi, p, row, m, z, layers, v, intersection)
                else:
                    v = layer_peak(n, a, end, lo, hi, p, row, m, z, layers, v)
        if lo >= a:
            v -= bonus
        v -= sum(price for limit, price in charges if hi <= limit)
        # Any residual is charged globally or to a cap on this piece.
        if v > 0:
            h = max(lo, -hi)
            if lo >= R(9, 20) or hi <= R(-9, 20):
                cap = count(n, h * h) + int(hi < 0 and h <= HALF)
            elif refined and h >= R(1, 8) and max(-lo, hi) <= 2 * h:
                cap = count(n, h * h)
            else:
                cap = None
            bounds.append((lo, hi, v, cap))
    if shared:
        bounds = ranks.shared_residuals(bounds)
    return residual_bound(cost, bounds, refined)


def residual_bound(cost, bounds, refined):
    """Charge each root for at most N-1 edges plus the priced excess."""
    eps = max([R(0)] + [v for _, _, v, cap in bounds if cap is None])
    if eps >= 1:
        raise ValueError("residual at least one")
    excess = sorted((v, cap) for _, _, v, cap in bounds if v > eps)
    total = sum(cap for v, cap in excess)
    extra = sum((v - eps) * cap for v, cap in excess)
    best = (cost + extra - eps) / (1 - eps)
    if refined:
        # Any larger global allowance below one also proves a bound.
        # Evaluate each breakpoint, updating the excess by its exact slope.
        for value, cap in excess:
            if value >= 1:
                break
            extra -= (value - eps) * total
            eps = value
            total -= cap
            best = min(best, (cost + extra - eps) / (1 - eps))
    return best
