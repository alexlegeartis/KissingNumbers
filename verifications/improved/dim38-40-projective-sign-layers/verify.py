"""Reconstruct the extra sign layers and verify the three bounds with integers."""
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim38-40-two-projective-lines'
original = run_path(str(PARENT / 'verify.py'))
require = original['require']
span = original['span']
BASE = {38: 710012, 39: 950676, 40: 1351600}
SQUARE = [[0, 1, 1], [265229, -1, -1], [80172, 1, -1], [341281, -1, 1]]
# Numerators of three orthonormal directions in the last three coordinates.
DEN = 113825
FRAME = ((106200, -25728, -31871), (26800, 110625, 0), (30975, -7504, 109272))
LINES40 = (
    (0, 6, 10, 11, 5, 7, 9, 12, 18, 19, 25, 28, 21, 23, 24, 30, 33, 34, 35, 36),
    (1, 4, 8, 14, 2, 3, 13, 15, 16, 22, 26, 27, 17, 20, 29, 31, 32, 37, 38, 39),
)


def axes(mask):
    return [i for i in range(40) if mask >> i & 1]


def mask(indices):
    return sum(1 << i for i in indices)


def scatter(word, order):
    return mask(order[i] for i in axes(word))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def parity(word):
    return word.bit_count() & 1


def check_parities(parts, data, banks):
    """The dense negative masks have even parity on each designated part."""
    words = data['generators'] + [row[0] for row in banks]
    require(all(not (a & b) for a, b in combinations(parts, 2)),
            'disjoint parts')
    for h in parts:
        require(0 < h < 1 << 36 and all(not parity(h & x) for x in words), 'dense parity')


def extra38(data):
    parts = (66571993088, 302007313, 67306208)
    check_parities(parts, data, SQUARE)
    order = [i for h in parts for i in axes(h)] + [1]
    require(list(map(int.bit_count, parts)) == [5, 6, 7], 'check sizes')
    columns = (0, 11, 22, 46, 61, 0, 7, 25, 42, 53, 64, 0, 1, 2, 4, 8, 16, 32, 13)
    checks = [mask(i for i, col in enumerate(columns) if col >> j & 1) for j in range(7)]
    support = mask(order)
    rows = []
    for w in range(1 << 19):
        if any(parity(w & h) for h in checks):
            continue
        neg = scatter(w, order)
        if all(parity(neg & h) for h in parts):
            rows.append((support, neg))
    # Three forced disagreements give product <= 13 at norms squared 19 and 40.
    require(4*13**2 <= 19*40 and len(rows) == 512, '38D interface and count')
    return [(order, rows)]


def quadratic(x, label):
    """Truth table of a quadratic function on F_2^4, in input order 0..15."""
    y = (0, 1, 3, 6, 7, 4, 5, 2)[x] ^ label
    word = 0
    for j in range(16):
        a, b, c, e = (j >> k & 1 for k in range(4))
        u = a*b + 2*a*c + 4*b*c
        v = c*e + 2*b*e + 4*a*e
        word |= (parity(x & u) ^ parity(y & v)) << j
    return word


def sign_class(label, shortened):
    for x in range(8):
        q = quadratic(x, label)
        # When shortening at 0 and 8 both values must be zero.
        for z in range(8 if shortened else 32):
            affine = mask(j for j in range(16) if parity(j & z) ^ (z >> 4))
            w = q ^ affine
            if shortened:
                require(w & 257 == 0, 'shortening')
                w = ((w >> 1) & 127) | ((w >> 9) << 7)
            yield w


def check_rotation(data):
    # The old coordinates use body amplitude 6. Replacing the three opposite
    # pairs of heads by +/- 12 times the rows of FRAME / DEN preserves the Gram.
    heads = list(FRAME) + [tuple(-x for x in v) for v in reversed(FRAME)]
    old = [t for _, *t in data['orthoplex']]
    for i, u in enumerate(heads):
        for j, v in enumerate(heads):
            require(dot(old[i], old[j])*DEN**2 == 144*dot(u, v), 'rotated Gram')
        # In body units every octad takes at most the eight largest magnitudes.
        top = sorted([DEN]*36 + [2*abs(x) for x in u], reverse=True)
        require(4*sum(top[:8])**2 <= 40*8*DEN**2, 'rotation vs octads')
        require(4*(2*sum(top[:2]))**2 <= 40*8*DEN**2, 'rotation vs roots')


def extra39(data):
    parts = (5670715460, 146801411)
    check_parities(parts, data, data['orthoplex'])
    require(all(h.bit_count() == 7 for h in parts), 'two sevens')
    body = axes(parts[0]) + axes(parts[1])
    free = [i for i in range(36) if i not in body][:3]
    rows = []
    for k in range(2):
        for i in range(8):
            pos = (0, 1, 2, 3, 2, 3, 4, 5)[i]
            axis = free[pos // 2]
            tail = (1-2*k, 1-2*k, 1-2*(i//4))
            # The two odd parities bound the body product by 10. The extra
            # body coordinate contributes at most 1. Both head signs occur.
            bound = 11*DEN + 2*max(abs(dot(tail, r)) for r in FRAME)
            require(4*bound**2 <= 18*40*DEN**2, '39D dense interface')
            support = mask(body + [axis, 36, 37, 38])
            fixed = ((pos % 2) << axis) | mask(36+j for j, v in enumerate(tail) if v < 0)
            for w in sign_class(i ^ k, True):
                neg = scatter(w ^ 129 ^ (3*k), body) | fixed
                require(all(parity(neg & h) for h in parts), '39D opposite checks')
                rows.append((support, neg))
    require(len(rows) == 1024, '39D sign count')
    return [(body + free + [36, 37, 38], rows)]


def extra40(data):
    require(sorted(LINES40[0] + LINES40[1]) == list(range(40)), '40D partition')
    result = []
    for order in LINES40:
        rows = []
        for i in range(8):
            pair = order[16:18] if i < 4 else order[18:20]
            support = mask(order[:16] + pair)
            for w in sign_class(i, False):
                # Toggle positions 0 and 4 and label the two extra signs by i mod 4.
                neg = scatter(w ^ 17, order[:16]) | scatter(i % 4, pair)
                rows.append((support, neg))
        require(len(rows) == 2048, '40D sign count')
        check_dense40(rows, data['banks40'])
        result.append((order, rows))
    return result


def check_dense40(rows, banks):
    # At squared norms 18 and 32 the product cutoff is exactly 12.
    for support in {h for h, _ in rows}:
        for row, generators in banks:
            shared = support & mask(i for i, t in enumerate(row) if t)
            offset = shared & mask(i for i, t in enumerate(row) if t < 0)
            n = shared.bit_count()
            require(n in (14, 16), '40D projected length')
            bad = {offset ^ v for v in span(g & shared for g in generators)}
            if n == 16:
                # A single discrepancy would still give product 14.
                bad.update({v ^ (1 << j) for j in axes(shared) for v in bad})
            require(all((neg & shared) not in bad for h, neg in rows if h == support),
                    '40D added rows vs dense banks')


def check_line(order, rows, weight):
    require(len(order) == len(set(order)), 'distinct line coordinates')
    line = mask(order)
    for h, s in rows:
        require(h.bit_count() == weight and h & ~line == 0 and s & ~h == 0, 'signed row')
    for (a, s), (b, t) in combinations(rows, 2):
        u = a & b
        require(2*(u.bit_count() - 2*(((s ^ t) & u).bit_count())) <= weight, 'line pair')
    return len(rows)


def verify(d, data, full):
    # Assign the projective labels in order to the specified line axes.
    # Use the remaining axes in increasing order for the other line.
    octads = original['supports'](d, full)
    n, pairs = original['check_sparse'](d, octads)
    if d == 38:
        dense = original['orthogonal_banks'](38, dict(data, square=SQUARE))
        lines = extra38(data)
    elif d == 39:
        dense = original['orthogonal_banks'](39, data)
        check_rotation(data)
        lines = extra39(data)
    else:
        dense = original['dense40'](data)
        lines = extra40(data)
    weight = 19 if d == 38 else 18
    order = list(lines[0][0])
    order += list(lines[1][0]) if len(lines) == 2 else sorted(set(range(d)) - set(order))
    require(sorted(order) == list(range(d)), 'permutation')
    require(len(lines[0][0]) == (19 if d == 38 else 20), 'first line size')
    added = 0
    for part, rows in lines:
        require(all(sum(order[j] in part for j in octad) <= 6 for octad in octads),
                'at most six entries in this line')
        added += check_line(part, rows, weight)
    # Rows on distinct lines are orthogonal. A signed octad and a root have
    # product at most six and four respectively with any added row.
    require(4*6**2 <= 8*weight, 'sparse interface')
    before = dense + 128*n + 4*pairs
    require(before == BASE[d], 'previous layer sizes')
    return dict(dimension=d, dense=dense, full_supports=n, root_edges=pairs,
                partial_points=0, star_banks=0, line_points=added,
                lower_bound=before+added, comparison=before, gain=added)


def main():
    data = json.loads((PARENT / 'dense.json').read_text())
    full = original['supports40']()
    claims = json.loads((HERE / 'claims.json').read_text())
    require([r['dimension'] for r in claims] == list(BASE), 'dimensions')
    for claim in claims:
        d = claim['dimension']
        result = verify(d, data, full)
        require(result == claim, 'population ledger')
        print(f"PASS {d}D  {result['lower_bound']:,} points  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
