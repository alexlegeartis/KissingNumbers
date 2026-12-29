"""Sharp dense layer sizes for the specified 36-bit code and orthogonal axes."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
VERIFY = ROOT / 'verifications/improved/dim38-39-dodecad/verify.py'
BITS = tuple(1 << i for i in range(12))
PAIRS = tuple(x ^ y for x, y in combinations(BITS, 2))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def quotient():
    kernel, lift = run_path(str(VERIFY))['shorten']()
    basis = {}
    for w in kernel:
        while w:
            j = w.bit_length() - 1
            if j not in basis:
                basis[j] = w
                break
            w ^= basis[j]
    free = sorted(set(range(36)) - set(basis))
    require(len(free) == 23, 'dimension of quotient')
    rows = sorted(basis.values(), reverse=True)

    def label(w):
        for row in rows:
            w = min(w, w ^ row)
        return sum(((w >> j) & 1) << i for i, j in enumerate(free))

    require(all(label(w) == 0 for w in kernel), 'kernel labels')
    idx = np.arange(2**23, dtype=np.int32)
    d = np.full(idx.size, 100, dtype=np.uint8)
    d[0] = 0
    for i in range(36):
        np.minimum(d, d[idx ^ label(1 << i)] + 1, out=d)
    counts = np.bincount(d).tolist()
    require(counts == [1, 36, 630, 7140, 58905, 376992, 1670206,
                       3516302, 2464318, 293834, 244], 'distance distribution')
    marks = {m: label(lift(m)) for m in range(4096) if m.bit_count() % 2 == 0}
    require([m for m in marks if not marks[m]] == [0, 4095], 'mark kernel')
    spokes = [marks[b ^ 1] for b in BITS]
    require(all(d[i ^ j] == 10 for i, j in combinations(spokes, 2)), 'spokes')
    print('Quotient distance counts', counts)
    return d, spokes, marks


def one_head(d, spokes):
    # Translate one member to zero. Enumerate maximal cliques on its neighbors.
    v = np.flatnonzero(d >= 10)
    adjacent = {int(i): set(map(int, v[d[v ^ i] >= 10])) for i in v}
    stars = [{a ^ t for a in spokes} for t in spokes]
    counts = Counter()

    def visit(chosen, possible, excluded):
        if not possible and not excluded:
            counts[len(chosen)] += 1
            if len(chosen) >= 7:
                require(any(chosen <= star for star in stars), 'uncovered clique')
            return
        pivot = max(possible | excluded, key=lambda a: len(possible & adjacent[a]))
        for a in possible - adjacent[pivot]:
            visit(chosen | {a}, possible & adjacent[a], excluded & adjacent[a])
            possible.remove(a)
            excluded.add(a)

    visit({0}, set(adjacent), set())
    require(counts == {2: 7, 4: 6795, 5: 1080, 6: 60, 12: 12}, 'clique counts')
    print('Maximal cliques through zero', dict(sorted(counts.items())))


def two_heads(d, spokes):
    # Distinct unexceptional offsets with d >= 8 need four disjoint
    # incompatible index pairs. Try different greedy orders until certified.
    exceptions = [a ^ b for a, b in combinations(spokes, 2)]
    ids = np.flatnonzero(d >= 8).astype(np.int32)
    ids = ids[~np.isin(ids, exceptions)]
    require(len(ids) == 2758330, 'offset count')
    sizes = np.array([m.bit_count() for m in range(4096)])
    remaining = [len(ids)]
    for shift in range(12):
        used = np.zeros(len(ids), dtype=np.uint16)
        order = [(i - shift) % 12 for i in range(12)]
        for i, j in combinations(order, 2):
            pair = BITS[i] | BITS[j]
            bad = d[ids ^ (spokes[i] ^ spokes[j])] < 8
            used[bad & ((used & pair) == 0)] |= pair
        ids = ids[sizes[used] < 8]
        remaining.append(len(ids))
        if not len(ids):
            break
    require(not len(ids), 'offsets without four disjoint pairs')
    print('Remaining offsets after each matching pass', remaining)


@lru_cache(None)
def neighbors(c):
    return {c ^ p for p in PAIRS}


@lru_cache(None)
def ball(c):
    # A common XOR by bit zero changes no union size. Identify complements.
    return {min(c ^ b, c ^ b ^ 4095) for b in BITS}


def capacities(k, omitted):
    counts = Counter()

    def visit(centers):
        u = len(centers)
        if u == 2*k - omitted:
            counts[len(set.union(*(ball(c) for c in centers)))] += 1
            return
        possible = set.intersection(*(neighbors(c) for i, c in enumerate(centers)
                                      if u - i != k))
        for c in possible.difference(centers):
            visit(centers + (c,))

    visit((0, 3))
    return counts


def attain(k, d, marks):
    centers = list(BITS[:k])
    centers += [15 ^ x for x in centers]
    owner = {}
    for i, c in enumerate(centers):
        for b in BITS:
            owner.setdefault(marks[c ^ b], i)
    for (x, i), (y, j) in combinations(owner.items(), 2):
        need = 10 if i == j else 6 if abs(i - j) == k else 8
        require(d[x ^ y] >= need, 'lower construction')
    return len(owner)


def main():
    d, spokes, marks = quotient()
    one_head(d, spokes)
    two_heads(d, spokes)
    bound = 24
    require(attain(1, d, marks) == bound, 'two opposite heads')
    print('37D', bound, 'translates')
    for k in range(2, 5):
        bound += 16
        for omitted in range(2):
            hist = capacities(k, omitted)
            print(f'{k+36}D, {2*k-omitted} large heads', dict(sorted(hist.items())))
            require(max(hist) + 6*omitted <= bound, 'union bound')
        require(attain(k, d, marks) == bound, 'attainment')
        print(f'{k+36}D', bound, 'translates')


if __name__ == '__main__':
    main()
