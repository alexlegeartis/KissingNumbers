"""Recompute the compact input from the six published NPZ archives."""
import itertools
from pathlib import Path
import sys
import numpy as np


def describe(rows, rank):
    """Check that the signs fill the affine space and return check columns."""
    words = (rows < 0).astype(np.int32) @ (1 << np.arange(rows.shape[1]))
    assert len(words) == len(np.unique(words)) == 1 << rank
    base = int(min(words))
    values = words ^ base
    pivots = {}
    for j in range(rows.shape[1]):
        active = ((values >> j) & 1).astype(bool)
        if active.any():
            row = int(values[active.argmax()])
            values[active] ^= row
            for i, v in pivots.items():
                if v >> j & 1:
                    pivots[i] ^= row
            pivots[j] = row
    assert len(pivots) == rank
    free = [j for j in range(rows.shape[1]) if j not in pivots]
    cols = [sum(((pivots.get(i, 1 << i) >> j) & 1) << k for k, j in enumerate(free))
            for i in range(rows.shape[1])]
    syndrome = 0
    for i, c in enumerate(cols):
        if base >> i & 1:
            syndrome ^= c
    return tuple(cols), syndrome


def check_roots(x, d, first):
    roots = set()
    for row in x:
        i, j = map(int, np.flatnonzero(row))
        assert abs(row[i]) == abs(row[j]) == 4
        roots.add((i, j, int(row[i]), int(row[j])))

    def complete(i, j):
        return all((i, j, a, b) in roots for a, b in itertools.product((-4, 4), repeat=2))

    for i, j in itertools.combinations(range(first, d), 2):
        if d == 37 and (i, j) in [(32, 33), (32, 36), (33, 34)]:
            continue
        assert complete(i, j)
    if d == 37:
        for i in range(32, d):
            assert any(complete(j, i) for j in range(32))
            if i > 32:
                assert sum(complete(j, i) for j in range(32)) > 32 - 20
    if d == 39:
        assert all(complete(i, j) for i in range(36) for j in range(36, 39))


def check_stars(rows):
    for i, j in [(33, 32), (32, 36), (33, 34)]:
        for a, b in itertools.product((-4, 4), (-2, 2)):
            part = rows[(rows[:, i] == a) & (rows[:, j] == b)]
            assert len(part) and not np.any(np.delete(part, [i, j], axis=1).sum(axis=0))


def main(folder):
    codes = set()
    for d, total in zip((32, 35, 36, 37, 39, 40),
                        (353024, 456344, 537496, 594440, 840980, 1212400)):
        with np.load(folder / f'd{d}.npz', allow_pickle=False) as data:
            assert np.array_equal(data['metric'], np.eye(d))
            x = data['points']
        assert x.shape == (total, d) and x.dtype == np.int8
        sizes = np.count_nonzero(x, axis=1)
        if d in (35, 36, 37, 39):
            check_roots(x[sizes == 2], d, 36 if d == 39 else 32)
        if d == 39:
            rows = x[sizes == 39]
            assert len(rows) == 6 * 65536
            directions = set()
            cols = None
            offsets = []
            for tail in np.unique(rows[:, 36:], axis=0):
                r = rows[(rows[:, 36:] == tail).all(1), :36]
                assert np.all(abs(r) == 6)
                h, s = describe(r, 16)
                assert cols is None or h == cols
                cols = h
                directions.add(tuple(map(int, tail)))
                offsets.append(s)
            assert directions == set(itertools.permutations((4, -8, -8))) | set(
                itertools.permutations((-4, 8, 8)))
            print(36, *cols, *(s ^ offsets[0] for s in offsets))
            continue
        rows = x[sizes == 32]
        blocks = range(5) if d == 40 else [4]
        assert len(rows) == len(blocks) * 131072
        for b in blocks:
            axes = [i for i in range(d) if i // 8 != b]
            r = rows[(rows[:, axes] != 0).all(1)][:, axes]
            assert np.all(abs(r) == 1)
            h = describe(r, 17)[0]
            codes.add(h)
            if d == 40 and b == 0:
                balanced = h
        if d == 32 or d == 40:
            continue
        if d == 37:
            check_stars(x[sizes == 5])
        pairs = ([(0, 0, 1), (1, 0, 2), (2, 1, 2)] if d == 35 else
                 [(0, 2, 3), (0, 0, 1), (1, 1, 3), (1, 0, 2), (2, 0, 3), (3, 1, 2)])
        if d == 37:
            pairs.extend([(2, 1, 4), (3, 0, 4)])
        rows = x[sizes == 26]
        assert len(rows) == 16384 * len(pairs)
        for block, i, j in pairs:
            axes = [t for t in range(32) if t // 8 != block]
            for a, b in itertools.product((-2, 2), repeat=2):
                r = rows[(rows[:, 32+i] == a) & (rows[:, 32+j] == b)][:, axes]
                assert np.all(abs(r) == 1)
                codes.add(describe(r, 12)[0])
    for h in sorted(codes):
        print(len(h), *h, int(h == balanced))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
