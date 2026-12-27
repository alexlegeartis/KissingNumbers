"""Reproduce the candidate pool and conflict graph for the fixed 32D frame."""
import argparse
from pathlib import Path
from runpy import run_path

import numpy as np

# Resolve this certificate's verifier even when a later package reuses
# the combinatorial exchange check from a different directory.
forms = run_path(str(Path(__file__).with_name('verify.py')))
block, choices, conflicts = forms['block'], forms['choices'], forms['conflicts']
extras, frame, require = forms['extras'], forms['frame'], forms['require']
saturation, weight = forms['saturation'], forms['weight']


def candidates():
    base = np.array(frame(), dtype=np.uint8)
    fixed, free = [], []
    for options in choices():
        if len(options) == 1:
            fixed.extend(options[0])
            continue
        data = np.array(options, dtype=np.uint8).reshape(6, 4)
        bad = conflicts(data, base).reshape(2, -1).any(axis=1)
        require(not bad.all(), 'inconsistent frame')
        if bad.any():
            fixed.extend(options[int(bad[0])])
        else:
            free.append(data)
    require((len(fixed), len(free)) == (3360, 720), 'triangle split')
    groups = block['alphabet']()
    w = np.array(list(map(weight, range(len(groups)))))
    bounds = saturation['local_bounds'](groups)
    words = saturation['root_candidates'](bounds, w, np.flatnonzero(w == 1), fixed)
    require(len(words) == 268800, 'triangle filter')
    words = words.astype(np.uint8)
    for i in range(0, len(base), 64):
        words = words[~conflicts(base[i:i+64], words).any(axis=0)]
    require(len(words) == 40800, 'frame filter')

    # A surviving word may forbid at most one option for each comparison.
    # Record the forbidden side so incompatible demands can be joined later.
    flags = np.empty((len(free), len(words)), dtype=np.int8)
    for j, data in enumerate(free):
        a, b = conflicts(data, words).reshape(2, 3, -1).any(axis=1)
        flags[j] = a.astype(np.int8) + 2*b
    keep = flags.max(axis=0) < 3
    return words[keep], flags[:, keep]


def graph(words, flags):
    size = len(words)
    adjacent = np.empty((size, size), dtype=bool)
    for i in range(0, size, 128):
        adjacent[i:i+128] = conflicts(words[i:i+128], words)
    for row in flags:
        left, right = np.flatnonzero(row == 1), np.flatnonzero(row == 2)
        adjacent[np.ix_(left, right)] = True
        adjacent[np.ix_(right, left)] = True
    np.fill_diagonal(adjacent, False)
    return adjacent


def check_exchanges(adjacent, chosen):
    """Exclude gains from deleting at most seven selected vertices in this graph."""
    limit = 7
    against = adjacent[chosen].T
    count = against.sum(axis=1)
    available = np.flatnonzero((count > 0) & (count <= limit))
    # A Python integer encodes a subset by the positions of its one bits.
    def mask(row):
        return sum(1 << int(i) for i in np.flatnonzero(row))

    neighboring = [set() for _ in chosen]
    by_blockers = {}
    for i, v in enumerate(available):
        blockers = mask(against[v])
        by_blockers[blockers] = by_blockers.get(blockers, 0) | (1 << i)
        for t in np.flatnonzero(against[v]):
            neighboring[t].add(blockers)
    conflict = [mask(row) for row in adjacent[np.ix_(available, available)]]

    def can_add(pool, need):
        if need == 0:
            return True
        while pool.bit_count() >= need:
            i = pool.bit_length() - 1
            pool ^= 1 << i
            if can_add(pool & ~conflict[i], need-1):
                return True
        return False

    # In a smallest improving exchange the sets of blockers are connected
    # by overlap. Otherwise some component alone has a positive gain.
    seen = set()
    pending = list(by_blockers)
    while pending:
        removed = pending.pop()
        if removed in seen:
            continue
        seen.add(removed)
        size = removed.bit_count()
        # Every eligible word has a nonempty subset of these blockers.
        pool = 0
        subset = removed
        while subset:
            pool |= by_blockers.get(subset, 0)
            subset = (subset - 1) & removed
        require(not can_add(pool, size+1), 'improving exchange found')
        if size == limit:
            continue
        bits = removed
        while bits:
            i = bits.bit_length() - 1
            bits ^= 1 << i
            for other in neighboring[i]:
                union = removed | other
                if union.bit_count() <= limit and union not in seen:
                    pending.append(union)
    print(f'PASS  {len(seen):,} connected removal sets, no gain through size {limit}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='save words, edges and selected indices as NPZ')
    parser.add_argument('--check-exchanges', action='store_true',
                        help='check all improvements deleting up to seven selected words')
    args = parser.parse_args()
    words, flags = candidates()
    require(len(words) == 15120, 'candidate count')
    adjacent = graph(words, flags)
    edges = int(adjacent.sum()) // 2
    require(edges == 2999880, 'edge count')
    lookup = {tuple(v): i for i, v in enumerate(words)}
    chosen = np.array([lookup[v] for v in extras()])
    require(len(set(chosen)) == len(chosen) and not adjacent[np.ix_(chosen, chosen)].any(),
            'invalid independent set')
    require(adjacent[chosen].any(axis=0).sum() == len(words)-len(chosen),
            'the independent set can be extended')
    print(f'PASS  {len(words):,} candidates, {edges:,} conflicts, {len(chosen)} selected')
    if args.check_exchanges:
        check_exchanges(adjacent, chosen)
    if args.export:
        pairs = np.column_stack(np.nonzero(np.triu(adjacent, 1))).astype(np.int32)
        with args.export.open('xb') as f:
            np.savez_compressed(f, words=words, edges=pairs, selected=chosen)


if __name__ == '__main__':
    main()
