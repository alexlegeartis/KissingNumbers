"""Independent integer check of the 35D, 36D and 37D constructions. Python 3.10+."""
import json
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = {35: 456344, 36: 537496, 37: 594440}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def axes(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def span(generators):
    """Enumerate an XOR span once, including zero, even after projection."""
    pivots = {}
    words = [0]
    for g in generators:
        while g:
            i = g.bit_length()
            if i not in pivots:
                pivots[i] = g
                words += [x ^ g for x in words]
                break
            g ^= pivots[i]
    return words


def dense_layers(d, layers):
    banks = []
    total = 0
    profiles = set()
    for row, generators in layers:
        require(len(row) == d and all(type(x) is int and abs(x) <= 2 for x in row), 'dense row')
        require(sum(x*x for x in row) == 32, 'dense norm')
        one = sum(1 << i for i, x in enumerate(row) if abs(x) == 1)
        two = sum(1 << i for i, x in enumerate(row) if abs(x) == 2)
        neg = sum(1 << i for i, x in enumerate(row) if x < 0)
        require(len(generators) <= 17 and
                all(type(g) is int and g > 0 and not g & ~one for g in generators),
                'sign generator')
        words = span(generators)
        require(len(words) == 1 << len(generators), 'rank')
        require(all(w.bit_count() >= 8 for w in words[1:]), 'within dense bank')
        for u, v, s, rows in banks:
            require(not (one & v or two & u), 'variable vs fixed coordinates')
            common = one & u
            fixed = two & v
            fixed_dot = 4 * (fixed.bit_count() - 2 * ((s ^ neg) & fixed).bit_count())
            # The signed differences on the shared unit entries form one coset.
            differences = span(g & common for g in generators + rows)
            offset = (neg ^ s) & common
            distance = min((w ^ offset).bit_count() for w in differences)
            require(fixed_dot + common.bit_count() - 2*distance <= 16, 'between dense banks')
        banks.append((one, two, neg, generators))
        profiles.add((one, two))
        total += len(words)
    return total, profiles


def sparse_layers(d, data, profiles):
    # Sparse amplitudes are divided by two. Compare with dense rows in the original scale.
    def check_dense(support, centre=0):
        for one, two in profiles:
            dot = (one & support).bit_count() + 2 * (two & support).bit_count()
            dot += (one & centre).bit_count() + 2 * (two & centre).bit_count()
            require(dot <= 8, 'sparse vs dense')

    full, partial = data['full'], data['partial']
    occupied = set()
    for h in full:
        require(type(h) is int and 0 <= h < 1 << d and h.bit_count() == 8, 'full octad')
        check_dense(h)
        for t in combinations(axes(h), 5):
            require(t not in occupied, 'full vs full')
            occupied.add(t)
    extra = set()
    for h, s in partial:
        require(type(h) is int and 0 <= h < 1 << d and h.bit_count() == 8, 'partial octad')
        require(type(s) is int and s >= 0 and not s & ~h, 'sign mask')
        if h not in extra:
            check_dense(h)
            require(occupied.isdisjoint(combinations(axes(h), 5)), 'partial vs full')
            extra.add(h)
    for (a, s), (b, t) in combinations(partial, 2):
        overlap = a & b
        require(overlap.bit_count() - 2 * (overlap & (s ^ t)).bit_count() <= 4,
                'partial vs partial')

    missing = set()
    stars = []
    for row in data['stars']:
        require(len(row) == len(set(row)) == 5 and
                all(type(i) is int and 0 <= i < d for i in row), 'star axes')
        i, *leaves = row
        c, h = 1 << i, sum(1 << j for j in leaves)
        check_dense(c | h, c)
        for u in full + list(extra):
            require(2 * (c & u).bit_count() + (h & u).bit_count() <= 4, 'star vs octad')
        for a, b in stars:
            dot = 4 * (c & a).bit_count() + (h & b).bit_count()
            dot += 2 * ((c & b).bit_count() + (a & h).bit_count())
            require(dot <= 4, 'star vs star')
        stars.append((c, h))
        missing.update(tuple(sorted((i, j))) for j in leaves)
    # A root has two 4s in absolute value. Only a star centre with one of
    # its own leaves can take the absolute product above 16.
    return d * (d - 1) // 2 - len(missing)


def verify(d, data):
    dense, profiles = dense_layers(d, data['dense'])
    edges = sparse_layers(d, data, profiles)
    n, m, k = len(data['full']), len(data['partial']), len(data['stars'])
    size = dense + 128*n + m + 16*k + 4*edges
    return dict(dimension=d, dense=dense, full_supports=n, partial_points=m,
                star_banks=k, root_edges=edges, comparison=BASE[d],
                lower_bound=size, gain=size - BASE[d])


def main():
    claims = json.loads((HERE / 'claims.json').read_text())
    require([r['dimension'] for r in claims] == list(BASE), 'dimensions')
    for claim in claims:
        d = claim['dimension']
        result = verify(d, json.loads((HERE / f'd{d}.json').read_text()))
        require(result == claim and result['gain'] > 0, 'population ledger')
        print(f"PASS {d}D  {result['lower_bound']:,}  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
