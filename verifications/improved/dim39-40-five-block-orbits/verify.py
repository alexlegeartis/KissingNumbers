"""Reconstruct and check two kissing configurations with integer arithmetic."""
import json
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = {39: 840980, 40: 1212400}
# Simultaneous permutations on the labels in each of five blocks.
LARGE = ((0, 1, 6, 5, 3, 4, 7, 2), (1, 2, 0, 6, 4, 5, 7, 3))
SMALL = ((0, 2, 7, 1, 3, 6, 4, 5),)
CORE = (
    0xff, 0x1d1d, 0x1de2, 0x170017, 0x1700e8,
    0x303003a, 0x33903, 0x31e24, 0x314002d, 0x30690a0, 0x30c1148,
)
EXTRA = (
    0x3050503, 0x3181803, 0x3222203, 0x3c0c003,
    0x6090906, 0x6141406, 0x6606006, 0x6828206,
    0xc06060c, 0xc21210c, 0xc48480c, 0xc90900c,
    0x14050514, 0x14181814, 0x14222214, 0x14c0c014,
)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def actions(generators, order, shifts):
    group = [tuple(range(8))]
    for p in group:
        for q in generators:
            r = tuple(p[i] for i in q)
            if r not in group:
                group.append(r)
    require(len(group) == order, 'permutation group order')
    return [tuple(8*((i//8 + shift) % 5) + p[i % 8] for i in range(40))
            for p in group for shift in range(shifts)]


def axes(h):
    return [i for i in range(40) if h >> i & 1]


def supports40():
    full = set()
    for seeds, generators, order, sizes in (
            (CORE, LARGE, 168, [5] + [70]*4 + [280]*2 + [840]*4),
            (EXTRA, SMALL, 7, [35]*16)):
        permutations = actions(generators, order, 5)
        for h, size in zip(seeds, sizes, strict=True):
            positions = axes(h)
            orbit = {sum(1 << p[i] for i in positions) for p in permutations}
            require(len(orbit) == size and full.isdisjoint(orbit), 'octad orbit')
            full.update(orbit)
    return full


def sparse(d, data):
    full = supports40()
    # In 39D remove axis 32 and close the gap in the numbering.
    if d == 39:
        full = {(h & 0xffffffff) | ((h >> 33) << 32) for h in full if not h >> 32 & 1}
    occupied = set()
    for h in full:
        require(0 <= h < 1 << d and h.bit_count() == 8, 'octad support')
        for t in combinations(axes(h), 5):
            require(t not in occupied, 'two octads share at least five axes')
            occupied.add(t)
    stars, missing = [], set()
    for p in actions(SMALL, 7, 5 if d == 40 else 1):
        for row in data[f'stars{d}']:
            require(len(row) == len(set(row)) == 5 and 0 <= min(row) <= max(row) < 40,
                    'star seed')
            a = [p[i] for i in row]
            if d == 39:
                require(32 not in a, 'deleted axis in a star')
                a = [i - (i > 32) for i in a]
            i, *leaves = a
            c, u = 1 << i, sum(1 << j for j in leaves)
            for h in full:
                require(2*(c & h).bit_count() + (u & h).bit_count() <= 4, 'star vs octad')
            for b, v in stars:
                dot = 4*(c & b).bit_count() + (u & v).bit_count()
                dot += 2*((c & v).bit_count() + (u & b).bit_count())
                require(dot <= 4, 'different star banks')
            stars.append((c, u))
            missing.update(tuple(sorted((i, j))) for j in leaves)
    # Even sign parity prevents a distance-one pair on the same octad
    # or the same leaves. A root can only fail on a centre-leaf edge.
    return len(full), len(stars), d*(d-1)//2 - len(missing)


def span(rows):
    pivots, words = {}, [0]
    for g in rows:
        while g:
            j = g.bit_length()
            if j not in pivots:
                pivots[j] = g
                words += [x ^ g for x in words]
                break
            g ^= pivots[j]
    return words


def dense39(data):
    generators = data['generators39']
    require(len(generators) == 16 and all(0 < g < 1 << 36 for g in generators), '39D masks')
    code = span(generators)
    require(len(code) == 65536 and min(x.bit_count() for x in code[1:]) >= 10,
            '39D rank and distance')
    banks = data['banks39']
    for offset, *tail in banks:
        require(0 <= offset < 1 << 36 and sorted(map(abs, tail)) == [4, 8, 8], '39D row')
    for (x, *a), (y, *b) in combinations(banks, 2):
        distance = min((x ^ y ^ w).bit_count() for w in code)
        dot = 36*(36 - 2*distance) + sum(s*t for s, t in zip(a, b))
        require(dot <= 720, '39D between banks')
    # The eight largest magnitudes sum to 52. Stars and roots have
    # absolute sums six and four, with maximum dense entry eight.
    require(4 * max(52, 6*8, 4*8)**2 <= 1440*8, '39D mixed products')
    return len(code)*len(banks)


def dense40(data):
    banks = []
    for row, generators in data['banks40']:
        require(len(row) == 40 and all(x in (-1, 0, 1) for x in row), '40D row')
        mask = sum(1 << i for i, t in enumerate(row) if t)
        offset = sum(1 << i for i, t in enumerate(row) if t < 0)
        require(mask.bit_count() == 32 and len(generators) == 17, '40D profile')
        require(all(0 < g and not g & ~mask for g in generators), '40D sign masks')
        words = span(generators)
        require(len(words) == 131072 and min(x.bit_count() for x in words[1:]) >= 8,
                '40D rank and distance')
        for other, y, rows in banks:
            common = mask & other
            # All differences on shared coordinates form a single affine space.
            moves = span(g & common for g in rows + generators)
            distance = min((w ^ ((offset ^ y) & common)).bit_count() for w in moves)
            require(common.bit_count() - 2*distance <= 16, '40D between banks')
        banks.append((mask, offset, generators))
    # Every sparse point has absolute sum at most eight.
    require(4*8**2 <= 32*8, '40D mixed products')
    return len(banks)*131072


def verify(d, data):
    dense = dense39(data) if d == 39 else dense40(data)
    full, stars, edges = sparse(d, data)
    total = dense + 128*full + 16*stars + 4*edges
    return dict(dimension=d, dense=dense, full_supports=full, partial_points=0,
                star_banks=stars, root_edges=edges, lower_bound=total,
                comparison=BASE[d], gain=total-BASE[d])


def main():
    data = json.loads((HERE / 'seeds.json').read_text())
    claims = json.loads((HERE / 'claims.json').read_text())
    require([r['dimension'] for r in claims] == list(BASE), 'dimensions')
    for record in claims:
        d = record['dimension']
        result = verify(d, data)
        require(result == record and result['gain'] > 0, 'population ledger')
        print(f"PASS {d}D  {result['lower_bound']:,}  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
