#!/usr/bin/env python3
"""Exact replay of a bank-specific amplitude obstruction for the fixed QR48 cut."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def qr_basis():
    p = 47
    residues = sum(1 << i for i in {j*j % p for j in range(1, p)})
    pivots = {}
    for i in range(p):
        x = ((residues << i) | (residues >> (p-i))) & ((1 << p)-1)
        x |= (x.bit_count() & 1) << p
        while x:
            h = x.bit_length() - 1
            if h not in pivots:
                pivots[h] = x
                break
            x ^= pivots[h]
    return list(pivots.values())


def verify():
    graph = json.loads((HERE / 'averaging_witness.json').read_text())
    graph = {int(p): {int(x): m for x, m in v.items()} for p, v in graph.items()}
    assert all(0 < p < 256 and v and all(0 < x < 1 << 40 and type(m) is int and m > 0
                                      for x, m in v.items()) for p, v in graph.items())
    unverified = {(z << 8) | p for p, data in graph.items() for z in data}
    basis = qr_basis()
    assert len(basis) == 24
    min_dist = [41] * 256
    population = [0] * 256
    weights = Counter()
    u = 0
    for i in range(1 << 24):
        if i:
            u ^= basis[(i & -i).bit_length() - 1]
        p = u & 255
        population[p] += 1
        weights[u.bit_count()] += 1
        if i:
            min_dist[p] = min(min_dist[p], (u >> 8).bit_count())
            unverified.discard(u)
    assert not unverified and set(population) == {65536}
    assert min(k for k in weights if k) == 12
    incompatible = {p for p, v in enumerate(min_dist) if v < 10}
    assert incompatible == set(graph)

    tightest_num, tightest_den = 2, 1
    for p, weights in graph.items():
        # Multiply all geometric products by 800, so each product is
        # between 16 and 25 and their sum is between 780 and 800.
        mass = sum(weights.values())
        g = [mass - 2*sum(m for w, m in weights.items() if w >> i & 1)
             for i in range(40)]
        assigned = 40*16
        objective = 16*sum(g)
        for a in sorted(g):
            lower_target = 800 if a < 0 else 780
            take = min(9, max(0, lower_target-assigned))
            objective += take*a
            assigned += take
        assert 780 <= assigned <= 800
        # Any admissible pair must have weighted average dot <= 1/2.
        assert 2*objective > 800*mass, p
        if objective*tightest_den < tightest_num*800*mass:
            tightest_num, tightest_den = objective, 800*mass

    compatible = set(range(1, 256)) - incompatible
    # Translation lets us require prefix zero. An exact branching search
    # looks only for ten banks. The original origin and eight unit prefixes work.
    checked = 0
    def find(candidates, needed):
        nonlocal checked
        checked += 1
        if needed == 0:
            return True
        for i, x in enumerate(candidates):
            if len(candidates)-i < needed:
                break
            if find([y for y in candidates[i+1:] if x ^ y in compatible], needed-1):
                return True
        return False
    assert not find(sorted(compatible), 9)
    old_prefixes = [0] + [1 << i for i in range(8)]
    assert all(x ^ y in compatible for x, y in combinations(old_prefixes, 2))
    return dict(blocked_differences=len(incompatible), admissible_nonzero_differences=len(compatible),
                coset_size=65536, max_banks=9, max_dense_points=589824, search_nodes=checked,
                smallest_proved_conflicting_average_ratio=[int(tightest_num), int(tightest_den)])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print(json.dumps(verify(), sort_keys=True))
