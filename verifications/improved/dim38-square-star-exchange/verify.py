#!/usr/bin/env python3
"""Exact standard-library replay. Pass Carder's original hexadecimal support file."""
import argparse
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
SOURCE = 'https://aeb.win.tue.nl/codes/cwc/d8/a38.8.8.3106H'
SOURCE_SHA256 = '9a52876a3f1d72314ba49510f5f92302b19a5824ab99a4ec26bcd0d9d1c0760c'
G = [22107734017, 40657289218, 44821725188, 33731903496, 63733579792,
     40410611744, 58870480960, 37175705728, 26757562624, 23359209984,
     63939019776, 732710912, 50480025600, 43911241728, 66115174400, 14182383616]


def verify(raw):
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert hashlib.sha256(raw).hexdigest() == SOURCE_SHA256
    header, *lines = raw.decode('ascii').splitlines()
    assert header == '$BASE=16'
    supports = [int(x, 16) for x in lines if x]
    assert len(supports) == len(set(supports)) == 3106
    assert all(0 < x < 1 << 38 and x.bit_count() == 8 for x in supports)
    overlap = max((x & y).bit_count() for x, y in combinations(supports, 2))
    assert overlap <= 4

    witness = json.loads((HERE / 'star_banks.json').read_text())
    stars = []
    blocked = set()
    assert len(witness) == len({tuple(row) for row in witness}) == 16
    for c, leaves, head_negative, leaf_parity in witness:
        assert 0 <= c < 38 and 0 < leaves < 1 << 38 and leaves.bit_count() == 4
        head = 1 << c
        assert not leaves & head and head_negative in (0, 1) and leaf_parity in (0, 1)
        subset = [i for i in range(38) if leaves >> i & 1]
        assert all(2 * bool(x & head) + (x & leaves).bit_count() <= 4 for x in supports)
        for neg in product((0, 1), repeat=4):
            if sum(neg) % 2 != leaf_parity:
                continue
            signs = {c: 1 - 2*head_negative, **dict(zip(subset, (1 - 2*b for b in neg)))}
            stars.append({i: s * (2 if i == c else 1) for i, s in signs.items()})
            for i in subset:
                # The root must match both nonzero signs to exceed raw dot 4.
                u, v = sorted((c, i))
                blocked.add((u, v, signs[u], signs[v]))
    assert len(stars) == len({tuple(sorted(x.items())) for x in stars}) == 128
    assert all(sum(a*a for a in x.values()) == 8 for x in stars)
    star_dot = max(sum(a*y.get(i, 0) for i, a in x.items()) for x, y in combinations(stars, 2))
    assert star_dot <= 4
    all_roots = {(i, j, a, b) for i, j in combinations(range(38), 2)
                 for a, b in product((-1, 1), repeat=2)}
    assert blocked <= all_roots and len(blocked) == 112
    roots = all_roots - blocked
    # Independent exhaustive enumeration of star-root conflicts.
    for i, j, a, b in roots:
        assert all(a*x.get(i, 0) + b*x.get(j, 0) <= 2 for x in stars)

    words = [0]
    for g in G:
        assert 0 < g < 1 << 36
        words += [x ^ g for x in words]
    assert len(words) == len(set(words)) == 65536
    a, b = 144977367, 2282006927
    d = [min(x.bit_count() for x in words[1:])]
    d += [min((x ^ p).bit_count() for x in words) for p in (a, b, a ^ b)]
    assert d == [10, 8, 8, 6]
    # Dense body signs +/-1, two head coordinates +/-sqrt(2), norm squared 40.
    assert all(36 - 2*m + h <= 20 for m, h in zip(d, (4, 0, 0, -4)))
    # Dense/sparse products use sqrt(2)<3/2. For octads and stars the
    # upper bounds are strict before substituting 3/2. Roots have extra slack.
    assert 2*44 + 24*3 == 2*80  # octads: (6 + 2 sqrt(2))^2
    assert 2*27 + 18*3 < 2*80   # stars: (3 + 3 sqrt(2))^2
    assert 32 < 80              # roots: (4 sqrt(2))^2
    return len(words), overlap, star_dot, len(stars), len(roots), d


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('source_file', nargs='?', type=Path)
    mode.add_argument('--download', action='store_true')
    args = parser.parse_args()
    if args.download:
        with urlopen(SOURCE, timeout=30) as f:
            raw = f.read()
    else:
        raw = args.source_file.read_bytes()
    bank, overlap, star_dot, stars, roots, distances = verify(raw)
    total = 4*bank + 128*3106 + stars + roots
    assert total == 662540
    print(json.dumps(dict(dimension=38, points=total, compared_to=662524, gain=16,
                          dense=4*bank, octads=128*3106, stars=stars, roots=roots,
                          max_octad_overlap=overlap, max_star_dot=star_dot,
                          coset_distances=distances)))
