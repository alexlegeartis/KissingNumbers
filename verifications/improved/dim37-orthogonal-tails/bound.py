"""Finite parts of the conditional 37D bound. See BOUND.md."""

import subprocess
import sys
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

from verify import (
    BLOCKS,
    BODY,
    HALF,
    HERE,
    LAYOUT,
    MAIN,
    SUPPORT,
    allowed,
    axes,
    banks,
    compatible,
    dot,
    mask,
    signed,
)


def omissions(stock, short):
    for k in range(1, 8):
        transform = sum(
            (-1) ** i * comb(k, i) * comb(23 - k, j - i)
            for j in range(4)
            for i in range(j + 1)
        )
        assert transform != 0
    possible = set()
    h = Counter()
    for omitted in short:
        assert omitted.bit_count() == 8 and omitted <= BODY
        c = [8] * 32
        for t in stock:
            c[t >> 32] = min(c[t >> 32], 8 - (t & (BODY ^ omitted)).bit_count())
        large = [1 << i for i in range(5) if c[1 << i] > 1]
        assert all(c[b] == 2 for b in large)
        h[len(large)] += 1
        for b in large:
            assert any(s & b and s.bit_count() == c[s] for s in range(1, 32))
        pairs = [(i, j) for i, j in combinations(large, 2) if c[i + j] >= 4]
        triples = [
            (i, j, k)
            for i, j, k in combinations(large, 3)
            if c[i + j + k] >= 4 and min(c[i + j], c[i + k], c[j + k]) >= 3
        ]
        if pairs or triples:
            assert omitted in BLOCKS
            possible.add(omitted)
            layout = LAYOUT[BLOCKS.index(omitted)]
            for i, j in combinations(range(5), 2):
                if not any(i in a and j in a for a in layout):
                    assert c[(1 << i) + (1 << j)] <= 2
    assert h == {1: 76, 4: 3, 5: 1} and possible == set(BLOCKS)
    print("Possible 24-support omissions", list(map(hex, sorted(possible))))


def extra_bounds(bs, free):
    regular = bs[1:17] + bs[27:]
    fail = Counter()
    for t in free:
        for i, b in enumerate(regular):
            if not allowed(t, [b]):
                fail[i] += 1
    rest = [t for t in free if allowed(t, regular)]
    assert len(rest) == 23 and max(fail.values()) <= 42
    print(
        "Sparse masks failing all-bank magnitude checks on at least one regular block",
        len(free) - len(rest),
    )
    print("Mask count per potentially lost regular direction", sorted(fail.values()))
    c = Counter((t >> 32, 8 - (t & SUPPORT[2]).bit_count()) for t in rest)
    print("After regular blocks, counts by (tail support, ceiling)", sorted(c.items()))
    assert set(c) == {(1, 1), (8, 1), (9, 2), (17, 2), (24, 2), (25, 3), (25, 4)}
    last = [t for t in rest if t >> 32 == 25]
    D = []
    while last:
        v = last.pop()
        component = [v] + [u for u in last if (u & v).bit_count() >= 5]
        for u in component[1:]:
            last.remove(u)
        assert all((u & w).bit_count() == 5 for u, w in combinations(component, 2))
        for u in component:
            assert any(
                all(w == u or not (w >> i & 1) for w in component)
                for i in axes(u & BODY)
            )
        D.append(len(component))
    assert sorted(D) == [1, 2, 3]
    assert max(fail.values()) * 64 + 89 * 8 < 4096 and len(rest) * 128 + 89 * 8 < 4096
    print(
        "Classes of intersecting supports",
        sorted(D),
        "signed octad limit",
        len(D) * 4 * 16,
    )
    return regular


def clique(n, edge):
    # A vertex set in a recursive call is stored as a bit mask.
    adj = [sum(1 << j for j in range(i) if edge(i, j)) for i in range(n)]
    best = 0

    def visit(candidates, k):
        nonlocal best
        best = max(best, k)
        while k + candidates.bit_count() > best:
            i = candidates.bit_length() - 1
            candidates ^= 1 << i
            visit(candidates & adj[i], k + 1)

    visit((1 << n) - 1, 0)
    return best


def stars(stock, regular):
    blocked = {mask(sub) for s in stock for sub in combinations(axes(s), 4)}
    feasible = []
    for i in range(37):
        c = 1 << i
        for leaves in combinations([1 << j for j in range(37) if j != i], 4):
            t = c + sum(leaves)
            if all(t ^ x not in blocked for x in leaves):
                feasible.append((i, t ^ c))
    assert len(feasible) == 89
    ok = []
    for i, t in feasible:
        S = [
            s
            for s in signed((t | 1 << i) >> 32)
            if allowed(t | 1 << i, regular, s << 32, i)
        ]
        if S:
            assert len(S) == 1 << ((t | 1 << i) >> 32).bit_count()
            ok.append((i, t))
    assert len(ok) == 71
    mutual = [
        (p, q)
        for p, q in combinations(ok, 2)
        if p[1] >> q[0] & 1 and q[1] >> p[0] & 1 and compatible(p, q)
    ]
    assert len(mutual) == 90
    w = clique(
        len(mutual),
        lambda i, j: all(
            a == b or compatible(a, b) for a in mutual[i] for b in mutual[j]
        ),
    )
    assert w == 10
    print(
        "Stars",
        len(feasible),
        "after regular groups",
        len(ok),
        "reciprocal pairs",
        len(mutual),
        "maximum simultaneous",
        w,
    )
    # Allow arbitrary individual signs. A fixed oriented incidence uses at most four stars.
    points = []
    for i, t in ok:
        for s in signed(t | 1 << i):
            points.append(
                {
                    j: (1 + (i == j)) * (-1 if s >> j & 1 else 1)
                    for j in axes(t | 1 << i)
                }
            )

    def max_count(vertices):
        def edge(i, j):
            return sum(x * vertices[j].get(k, 0) for k, x in vertices[i].items()) <= 4

        return clique(len(vertices), edge)

    arrows = {(i, j) for i, t in ok for j in axes(t)}
    for i, j in arrows:
        if i >= j or (j, i) not in arrows or 34 in (i, j):
            continue
        v = [p for p in points if (p.get(i), p.get(j)) in ((1, 2), (2, 1))]
        assert max_count(v) <= 4
    incoming = {i for i, j in arrows if j == 34 and (j, i) in arrows}
    assert incoming == {i for i, j in arrows if j == 34}
    core = {5, 6, 16, 21}
    assert core <= incoming and len(incoming) == 14
    v = [
        p for p in points if p.get(34) == 1 and any(abs(p.get(i, 0)) == 2 for i in core)
    ]
    assert len(v) == 80 and max_count(v) == 16
    assert 2 * (16 + 8 * len(incoming - core)) == 192
    print(
        "Net stars minus missing roots, full star maximum 40, arbitrary signs upper bound 48"
    )
    return ok


def quotient(g, support):
    pivots = {}

    def reduce(v):
        for i in sorted(pivots, reverse=True):
            if v >> i & 1:
                v ^= pivots[i]
        return v

    for v in g:
        w = reduce(v & support)
        if w:
            pivots[w.bit_length() - 1] = w
    k = [i for i in axes(support) if i not in pivots]
    cols = [
        sum(((reduce(1 << j) >> a) & 1) << i for i, a in enumerate(k))
        if support >> j & 1
        else 0
        for j in range(32)
    ]
    d = [99] * (1 << len(k))
    d[0] = 0
    for v in cols:
        d = [min(x, d[i ^ v] + 1) for i, x in enumerate(d)]
    assert max(d) < 99
    return cols, d


def saturation(bs, exe, kept):
    cols, d = quotient(MAIN, BODY)
    assert len(d) == 1 << 15 and max(d) < 8
    census = subprocess.run(
        [exe],
        input=" ".join(map(str, cols)),
        check=True,
        capture_output=True,
        text=True,
    )
    records = census.stdout.splitlines()
    assert records[-1] == "N 10518300"
    masks = {int(x.split()[1]) for x in records[:-1] if x.startswith("P ")}
    assert len(masks) == 88 and set(BLOCKS) <= masks
    for z in masks:
        # Bounds from the retained supports alone.
        caps = [8] * 32
        for t in kept:
            caps[t >> 32] = min(caps[t >> 32], 8 - (t & (BODY ^ z)).bit_count())
        if z not in BLOCKS:
            assert all(caps[1 << i] == 1 for i in range(5))
            continue
        assert all(caps[1 << i] <= 2 for i in range(5))
        for i, j in combinations(range(5), 2):
            if not any(i in a and j in a for a in LAYOUT[BLOCKS.index(z)]):
                assert caps[(1 << i) + (1 << j)] <= 2
    stats = Counter()
    vacant = []
    for p in SUPPORT:
        banks = [(t, g, a, b) for q, t, g, a, b in bs if q == p]
        assert all(g == banks[0][1] for _, g, _, _ in banks)
        for t, g, a, b in banks:
            assert (t, g, tuple(-u for u in a), tuple(-u for u in b)) in banks
        frame = banks[::2]
        assert len(frame) * 2 == len(banks)
        for (_, _, a, b), (_, _, c, e) in combinations(frame, 2):
            assert dot(a, c) + 2 * dot(b, e) == dot(a, e) + dot(b, c) == 0
        active = {i for _, _, a, b in frame for i in range(5) if a[i] or b[i]}
        assert len(frame) == len(active)
        vacant.append(set(range(5)) - active)
    assert all(not (x & y) for x, y in combinations(vacant, 2))
    for j, L in enumerate(vacant):
        for i in L:
            assert any(
                q != SUPPORT[j] and abs(a[i]) == 2 and all(x == 0 for x in b)
                for q, _, _, a, b in bs
            )
    for z in masks:
        assert sorted((z & b).bit_count() for b in BLOCKS) == (
            [0, 0, 0, 8] if z in BLOCKS else [0, 0, 4, 4]
        )
        assert max(quotient(MAIN, BODY ^ z)[1]) >= 4
        for p in SUPPORT:
            g = next(g for q, t, g, a, b in bs if q == p)
            common = p & ~z
            r = max(quotient(g, common)[1])
            stats[common.bit_count(), r] += 1
    assert stats == {(24, 4): 4, (16, 2): 180, (20, 3): 168}
    print(
        "Single insertions, main radius",
        max(d),
        "allowed body masks",
        len(masks),
        "intersections and radii",
        sorted(stats.items()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    tmp = Path(sys.argv[1]).resolve()
    stock = list(map(int, (HERE / "supports.txt").read_text().split()))
    free = list(map(int, (tmp / "free.txt").read_text().split()))
    assert len(set(free)) == len(free) == 137 and set(HALF) <= set(free)
    bs = banks()
    omissions(stock, list(map(int, (tmp / "omissions.txt").read_text().split())))
    normal = extra_bounds(bs, free)
    ids = list(map(int, (HERE / "fixed.txt").read_text().split()))
    assert ids == sorted(set(ids)) and 0 <= min(ids) <= max(ids) < 2570
    assert len(ids) == 1559
    kept = [stock[i] for i in ids]
    print(
        "Fixed points",
        131072 + 128 * len(ids),
        "replaceable",
        602192 - 131072 - 128 * len(ids),
    )
    star_list = stars(kept, normal)
    if len(sys.argv) > 2:
        from stars_exact import exact

        exact(star_list, int(sys.argv[2]))
    saturation(bs, tmp / "project", kept)
    print(
        "PASS 37D",
        "arbitrary star signs" if len(sys.argv) > 2 else "full stars",
        131072 + 34 * 4096 + 2570 * 128 + 2664 + 192 + 40,
    )
