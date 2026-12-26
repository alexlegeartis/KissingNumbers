"""Exact 39D kissing lower bound. Python 3.10+ and the standard library."""
import json
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent
D = 39


def require(ok, label):
    if not ok:
        raise ValueError(label)


def mask(m, length):
    return type(m) is int and 0 <= m < 1 << length


def dense(generators, banks):
    """Norm squared 1,440 with entries of magnitude six on 36 axes."""
    require(len(generators) == 16 and all(mask(g, 36) for g in generators), 'generators')
    code = [0]
    for g in generators:
        code += [w ^ g for w in code]
    # A nonempty combination equal to zero would fail this same test.
    require(min(w.bit_count() for w in code[1:]) >= 10, 'within dense bank')
    for offset, *tail in banks:
        require(mask(offset, 36) and all(type(t) is int for t in tail)
                and sorted(map(abs, tail)) == [4, 8, 8], 'dense profile')
    for (x, *a), (y, *b) in combinations(banks, 2):
        distance = min((x ^ y ^ w).bit_count() for w in code)
        dot = 36 * (36 - 2*distance) + sum(s*t for s, t in zip(a, b))
        require(dot <= 720, 'between dense banks')
    return len(code) * len(banks)


def five_subsets(h):
    require(mask(h, D) and h.bit_count() == 8, 'octad')
    return combinations([i for i in range(D) if h >> i & 1], 5)


def octads(full, half):
    occupied = set()
    for h in full:
        for t in five_subsets(h):
            require(t not in occupied, 'full vs full')
            occupied.add(t)
    equations = {}
    for h, p, a, q, b in half:
        require(h not in equations, 'repeated half support')
        require(occupied.isdisjoint(five_subsets(h)), 'full vs half')
        require(mask(p, D) and mask(q, D) and 0 < p < q and p | q == h, 'two checks')
        require(mask(a, 1) and mask(b, 1), 'parity values')
        # The distinct nonzero rows are independent. Every axis occurs,
        # so a change of just one sign is impossible in this family.
        equations[h] = {p: a, q: b, p ^ q: a ^ b}
    for x, y in combinations(equations, 2):
        overlap = (x & y).bit_count()
        if overlap <= 4:
            continue
        # A check present on both sides uses only shared axes. Opposite
        # parities force a mismatch, subtracting at least two from the dot.
        left, right = equations[x], equations[y]
        require(overlap <= 6 and any(t in right and left[t] != right[t] for t in left),
                'half vs half')
    return 128 * len(full) + 64 * len(half)


def verify(data):
    n = dense(data['generators'], data['dense'])
    m = octads(data['full'], data['half'])
    # Sparse points have norm squared eight. A root has two entries ±2.
    # It meets any octad or different root with dot at most four.
    # The largest eight dense magnitudes sum to 52, and a root gives at
    # most 32. Both are below half the product of the two norms.
    require(4 * (2*8 + 6*6)**2 <= 1440 * 8, 'mixed product')
    edges = D * (D - 1) // 2
    total = n + m + 4*edges
    return dict(dimension=D, dense=n, full_supports=len(data['full']),
                partial_points=64*len(data['half']), star_banks=0, root_edges=edges,
                lower_bound=total, comparison=840980, gain=total-840980)


def main():
    result = verify(json.loads((HERE / 'd39.json').read_text()))
    require([result] == json.loads((HERE / 'claims.json').read_text())
            and result['gain'] > 0, 'population ledger')
    print(f"PASS {D}D  {result['lower_bound']:,}  (+{result['gain']:,})")


if __name__ == '__main__':
    main()
