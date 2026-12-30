"""Simultaneous bounds on ordered scores. See SYNTHESIS.md for the proof."""

from collections import defaultdict
from fractions import Fraction as Q

from . import bands

HALF = Q(1, 2)


def rank_groups(rows):
    """(upper score, capacity of this and all earlier ranks), highest height first.

    Relax the scores to a decreasing sequence and tighten the prefix
    capacities to an increasing sequence. Each output multiplicity covers
    a disjoint interval of integer ranks. Empty slots have score zero.
    """
    ceiling = 0
    limit = None
    envelope = []
    for score, count in reversed(rows):
        if type(count) is not int or count < 0:
            raise ValueError("invalid rank count")
        ceiling = max(ceiling, score)
        limit = count if limit is None else min(limit, count)
        envelope.append((ceiling, limit))
    previous = 0
    for level, count in reversed(envelope):
        if count > previous:
            yield level, count - previous
            previous = count


def shared_residuals(bounds):
    """Split by pole and by the range on which a cap counts an entire prefix."""
    groups = defaultdict(list)
    result = []
    for lo, hi, value, cap in bounds:
        if cap is None:
            result.append((lo, hi, value, None))
            continue
        h = max(lo, -hi)
        if h < Q(1, 8):
            raise ValueError("no prefix count below the first strip")
        # In the first two strips all heights are at most twice the
        # minimum. From 9/20 on the old whole-cap bound applies.
        band = 2 if h >= Q(9, 20) else int(h >= Q(1, 4))
        if band < 2 and max(-lo, hi) > (Q(1, 4), Q(9, 20))[band]:
            raise ValueError("piece crosses a strip boundary")
        groups[lo >= 0, band].append((h, value, cap))
    for group in groups.values():
        rows = [(v, c) for _, v, c in sorted(group, reverse=True)]
        result.extend((None, None, v, count) for v, count in rank_groups(rows))
    return result


def two_coordinates(n, a, end, *, mean=None):
    """Bound a common neighborhood using its sum and difference simultaneously."""
    b = a if mean is None else mean
    if not Q(49, 100) <= a <= b <= HALF or not -1 < end <= HALF:
        raise ValueError("invalid narrow band")
    h2 = 2 * b * b / (1 + end)
    if h2 >= 1:
        return int(h2 == 1)
    first = bands.projected_capacity(n, h2)
    if h2 > HALF:
        return first
    delta = min(2 * (b - a), 1 - 2 * b)**2 / (2 * (1 - end))
    q = (HALF - h2 + delta) / (1 - h2 - delta)
    second = bands.capacity(n - 1, (HALF - q) / (1 - q))
    return min(first, second)


def halves(row):
    """Upper Bernstein ordinates on the two halves by de Casteljau."""
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(x + y + 1) // 2 for x, y in zip(row, row[1:])]
    return left, right[::-1]


def joint_peak(row, groups, depth=0):
    """One variable shared by every maximum. Each branch is an upper polynomial."""
    total = row[:]
    mixed = []
    for count, options in groups:
        top = list(map(max, zip(*options, strict=True)))
        total = [x + count*y for x, y in zip(total, top, strict=True)]
        if top in options:
            row = [x + count*y for x, y in zip(row, top, strict=True)]
        else:
            mixed.append((count, options))
    # Every return uses a proved upper bound. Only the amount of subdivision
    # depends on the stopping tests, including the single-branch heuristic.
    bound = bands.peak(total)
    if not mixed or depth == 15 or max(total) <= max(total[0], total[-1]) + (1 << 26):
        return bound
    i = total.index(max(total))
    trial = row
    for count, options in mixed:
        choice = max(options, key=lambda p: p[i])
        trial = [x + count*y for x, y in zip(trial, choice)]
    if bound <= bands.peak(trial) + Q(1 << 26, bands.SCALE):
        return bound
    children = ([], [])
    for count, options in mixed:
        for child, parts in zip(children, zip(*(halves(p) for p in options))):
            child.append((count, parts))
    refined = max(joint_peak(part, child, depth + 1)
                  for part, child in zip(halves(row), children))
    return min(bound, refined)


def common_peak(n, a, end, lo, hi, p, row, count, boxes, layers, original, capacity):
    """Sort neighbors by mean height and maximize all groups at the same t."""
    if not -Q(1, 8) <= lo < hi <= end <= HALF:
        raise ValueError("invalid layer interval")
    degree = len(row) - 1

    def endpoint(h):
        return bands.upper(p, (lo - h*h)/(1 - h*h), (hi - h*h)/(1 - h*h), degree)

    right = endpoint(a)
    if (bands.peak(row) >= original
            or bands.peak([x + count*y for x, y in zip(row, right)]) >= original):
        return original
    groups = []
    tail = count
    for j in range(1, layers + 1):
        h = a + (HALF - a)*j/layers
        limit = 0 if j == layers else min(tail, capacity(n, a, end, mean=h))
        if limit < tail:
            rate = max((v for left, r, v in boxes
                        if lo < h*h + (1 - h*h)*r and left < hi), default=Q(0))
            constant = -((-rate*bands.SCALE) // 1)
            groups.append((tail - limit, (right, endpoint(h), [constant]*(degree + 1))))
            tail = limit
    return min(original, joint_peak(row, groups))
