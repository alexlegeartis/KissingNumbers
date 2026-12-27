"""Reconstruct the 38D, 39D and 40D codes. Python 3.10+, standard library."""
from itertools import combinations
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = {38: 695800, 39: 885964, 40: 1270640}
# Each row gives the selected labels on the first and second projective lines.
SEEDS = (
    ((11, 15, 16, 17), (0, 1, 2, 6), 285),
    ((8, 9, 10, 14), (0, 4, 5, 6), 285),
    ((1, 7, 12, 17), (0, 2, 3, 6), 855),
    ((16, 18), (0, 1, 4, 5, 6, 7), 570),
    ((2, 4, 5, 11, 13, 14), (0, 1), 570),
    ((0, 9, 10, 12), (0, 1, 2, 6), 1140),
    ((2, 3, 10, 15), (0, 1, 2, 3), 1710),
)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def permutations():
    """Close x -> x+1 and x -> -1/x, with label 19 for infinity."""
    translation = tuple((x+1) % 19 for x in range(19)) + (19,)
    inversion = (19,) + tuple(-pow(x, -1, 19) % 19 for x in range(1, 19)) + (0,)
    group = [tuple(range(20))]
    seen = set(group)
    for p in group:
        for q in (translation, inversion):
            r = tuple(q[i] for i in p)
            if r not in seen:
                group.append(r)
                seen.add(r)
    require(len(group) == 3420, 'permutation group order')
    return group


def supports40():
    group = permutations()
    full = set()
    for a, b, count in SEEDS:
        orbit = {tuple(sorted([p[i] for i in a] + [20+p[i] for i in b])) for p in group}
        require(len(orbit) == count and full.isdisjoint(orbit), 'octad orbit')
        full.update(orbit)
    require(len(full) == 5415, 'number of octads')
    return full


def supports(d, full):
    """Shorten at infinity on the second line, then also on the first."""
    require(d in BASE, 'dimension')
    if d == 40:
        return full
    if d == 39:
        return {u for u in full if 39 not in u}
    return {tuple(i - (i > 19) for i in u) for u in full if 19 not in u and 39 not in u}


def check_sparse(d, octads):
    occupied = set()
    for u in octads:
        require(len(u) == 8 and tuple(sorted(set(u))) == u
                and 0 <= u[0] and u[-1] < d, 'invalid octad')
        for five in combinations(u, 5):
            require(five not in occupied, 'octads meet in at least five axes')
            occupied.add(five)
    # All even signings on one support differ in >=2 positions. Distinct
    # roots share <=1 axis or differ in a sign. A root meets an octad in
    # <=2 axes. All these cases give product <=4 at squared norm 8.
    require(len(occupied) == 56*len(octads), 'five-set count')
    return len(octads), d*(d-1)//2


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


def orthogonal_banks(d, data):
    generators = data['generators']
    require(len(generators) == 16 and all(type(g) is int and 0 < g < 1 << 36
            for g in generators), 'binary generators')
    code = span(generators)
    require(len(code) == 65536 and min(x.bit_count() for x in code[1:]) >= 10,
            'binary code rank and distance')
    if d == 38:
        # Body magnitudes 1. Each head entry is sqrt(2) times the given sign.
        scale, head_weight, norm = 1, 2, 40
        banks = data['square']
        profile = [1, 1]
        # 6+2*sqrt(2) <= sqrt(80) iff 24*sqrt(2) <= 36.
        require(2*24**2 <= 36**2 and 32 <= 80, '38D octads and roots')
    else:
        scale, head_weight, norm = 6, 1, 1440
        banks = data['orthoplex']
        profile = [4, 8, 8]
        require(4*max(6*6 + 8 + 8, 4*8)**2 <= 8*norm, '39D octads and roots')
    require(len(banks) == 2*(d-36), 'bank count')
    for offset, *tail in banks:
        require(type(offset) is int and 0 <= offset < 1 << 36 and
                all(type(t) is int for t in tail) and sorted(map(abs, tail)) == profile,
                'dense profile')
        require(36*scale**2 + head_weight*sum(t*t for t in tail) == norm, 'dense norm')
    require(2*(norm - 2*10*scale**2) <= norm, 'within each bank')
    for (x, *a), (y, *b) in combinations(banks, 2):
        distance = min((x ^ y ^ w).bit_count() for w in code)
        dot = scale**2*(36 - 2*distance) + head_weight*sum(s*t for s, t in zip(a, b))
        require(2*dot <= norm, 'between dense banks')
    return len(code)*len(banks)


def dense40(data):
    banks = []
    for row, generators in data['banks40']:
        require(len(row) == 40 and all(type(x) is int and abs(x) <= 1 for x in row),
                '40D dense row')
        mask = sum(1 << i for i, t in enumerate(row) if t)
        offset = sum(1 << i for i, t in enumerate(row) if t < 0)
        require(mask.bit_count() == 32 and len(generators) == 17, '40D dense profile')
        require(all(type(g) is int and 0 < g and not g & ~mask for g in generators),
                '40D sign masks')
        words = span(generators)
        require(len(words) == 131072 and min(x.bit_count() for x in words[1:]) >= 8,
                '40D rank and distance')
        for other, y, rows in banks:
            common = mask & other
            moves = span(g & common for g in rows + generators)
            distance = min((w ^ ((offset ^ y) & common)).bit_count() for w in moves)
            require(common.bit_count() - 2*distance <= 16, '40D between banks')
        banks.append((mask, offset, generators))
    require(len(banks) == 5 and 4*8**2 <= 32*8, '40D mixed products and bank count')
    return len(banks)*131072


def verify(d, data, full=None):
    if full is None:
        full = supports40()
    count, pairs = check_sparse(d, supports(d, full))
    dense = dense40(data) if d == 40 else orthogonal_banks(d, data)
    n = dense + 128*count + 4*pairs
    return dict(dimension=d, dense=dense, full_supports=count, partial_points=0,
                star_banks=0, root_edges=pairs, lower_bound=n, comparison=BASE[d],
                gain=n-BASE[d])


def main():
    data = json.loads((HERE / 'dense.json').read_text())
    claims = json.loads((HERE / 'claims.json').read_text())
    require([r['dimension'] for r in claims] == list(BASE), 'dimensions')
    full = supports40()
    for row in claims:
        d = row['dimension']
        result = verify(d, data, full)
        require(row == result and result['gain'] > 0, 'population ledger')
        print(f"PASS {d}D  {result['full_supports']:,} octads  {result['lower_bound']:,} points")


if __name__ == '__main__':
    main()
