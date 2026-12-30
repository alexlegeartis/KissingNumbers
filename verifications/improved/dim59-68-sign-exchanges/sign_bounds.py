"""Nonlinear upper bounds with fixed supports and with fixed shared equations."""
from collections import Counter
import gzip
from itertools import product
import struct


def read_equations(v, path):
    raw = gzip.decompress(path.read_bytes())
    off = 0
    masks, eq = [], []
    while off < len(raw):
        x, n = struct.unpack_from('<QH', raw, off)
        off += 10
        sites = list(v.bits(x))
        masks.append(x)
        eq.append([])
        for _ in range(n):
            j, bits, side = struct.unpack_from('<HHB', raw, off)
            off += 5
            z = v.mask(sites[k] for k in v.bits(bits))
            eq[-1].append((z, side))
            eq[j].append((z, 1-side))
    assert off == len(raw)
    return zip(masks, eq)


def patterns(v, d, x):
    if d < 61:
        axes = v.axes(d)
        hits = [j for j in axes if (x >> j) & 1]
        if len(hits) == 3:
            return [dict.fromkeys(hits, 1)]
        if d == 59 and len(hits) == 2:
            return [z for s in product((1, -1), repeat=2) for z in [dict(zip(hits, s))]
                    if v.permitted(d, tuple(z.get(j, 0) for j in axes))]
    return [{}]


# Upper bounds for binary distance four. The only possible lengths here
# are 1..8 (an eight-set equation is present), or 13,14,16 (none).
A = {1: 1, 2: 1, 3: 1, 4: 2, 5: 2, 6: 4, 7: 8, 8: 16,
     13: 256, 14: 512, 16: 2048}


def bound(v, x, equations, d):
    p = {}
    assert v.insert(p, x, int(d < 64))
    for z, side in equations:
        assert v.insert(p, z, side)
    with_checks = free = 0
    for signs in patterns(v, d, x):
        free += A[16-len(signs)]
        q = p.copy()
        if not all(v.insert(q, 1 << j, int(s < 0)) for j, s in signs.items()):
            continue
        columns = Counter(tuple((w >> i) & 1 for w, _ in q.values()) for i in v.bits(x))
        m = max(columns.values())
        # Fixing the outside bits leaves one parity equation on m columns.
        with_checks += A[m] * (1 << (16-len(q)-m+1))
    return with_checks, min(2048, free)


def check_bounds(v, folder, claims):
    for d in range(59, 65):
        caps = [bound(v, x, eq, d)
                for x, eq in read_equations(v, folder / f'body{d}.gz')]
        exact, relaxed = map(sum, zip(*caps))
        for row in claims:
            if min(64, row['dimension']) == d:
                assert row['sparse'] == exact
                room = relaxed - exact
                assert 0 <= 100*room < row['lower_bound']
                print(row['dimension'], 'fixed checks', exact, 'fixed supports at most', relaxed,
                      'room', room)
