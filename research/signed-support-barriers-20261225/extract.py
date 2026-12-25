"""Optional provenance replay. Print the octad anchors and dense mask pairs."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np


ARCHIVES = {
    32: 'b8b05b9e7bd0b02731e0290b392e62ad9eb5ab80bf77af79d43b8af7604b864f',
    35: '28b8c577e20934872399df096871913b6ca55fd67d207977cf5cfb3a8c6ef1c6',
    36: 'd320520eded61664969f2f854c40dbb438cf03d8203069c824c765c5057b2f7a',
    37: '747908690876dfe624570313ebfa53fa87eb0b3080087cab100b48be1be737c2',
    39: 'dde6225f6414b758be054e611c056fae8d445c33103422fc7f53800aa48a29d8',
}


def check(condition):
    if not condition:
        raise ValueError('Source check failed')


def span(generators):
    words = [0]
    for g in generators:
        words += [w ^ g for w in words]
    return words


def check_projection(signs):
    """A self-dual [24,12,8] difference code projects onto any seven axes."""
    check(len(signs) == len(set(signs)) == 4096)
    pivots = {}
    for word in signs:
        x = word ^ signs[0]
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    check(len(pivots) == 12)
    check(all((x & y).bit_count() % 2 == 0 for x in pivots.values() for y in pivots.values()))
    check(min(x.bit_count() for x in span(pivots.values()) if x) == 8)


def masks(a):
    return a.astype(np.int64) @ (1 << np.arange(a.shape[1]))


def pairs(dense, split=False):
    """List (unit support, fixed pair) and check all four tail signs."""
    output = {}
    for row, words in dense:
        unit = sum(1 << j for j, x in enumerate(row) if abs(x) == 1)
        tail = sum(1 << j for j, x in enumerate(row) if abs(x) == 2)
        check(unit.bit_count() == 24 and tail.bit_count() == 2)
        check(all(w & ~unit == 0 for w in words))
        check_projection(words)
        output.setdefault((unit, tail), set()).add(tuple(x for x in row if abs(x) == 2))
    fixed = {(-2, -2), (2, 2)} if split else set(product((-2, 2), repeat=2))
    check(all(s == fixed for s in output.values()))
    return sorted(output)


def archive(folder, d):
    path = folder / f'd{d}.npz'
    check(sha256(path.read_bytes()).hexdigest() == ARCHIVES[d])
    with np.load(path, allow_pickle=False) as data:
        check(np.array_equal(data['metric'], np.eye(d)))
        x = data['points']
    size = np.count_nonzero(x, axis=1)
    octads = x[size == 8]
    check(set(np.unique(octads)) == {-2, 0, 2})
    supports = masks(octads != 0)
    labels, counts = np.unique(supports, return_counts=True)
    check(max(counts) == 128)
    full = labels[counts == 128].tolist()
    signs = masks(octads < 0)
    ix = np.lexsort((signs, supports))
    check(np.all((np.diff(supports[ix]) != 0) | (np.diff(signs[ix]) != 0)))
    selected = signs[ix][np.isin(supports[ix], full)]
    parity = np.array([s.bit_count() % 2 for s in selected.tolist()]).reshape(-1, 128)
    check(np.all(parity == parity[:, :1]))
    if d == 32:
        check(np.sum(size == 32) == 131072)
        return full, []
    if d == 39:
        check(np.sum(size == 39) == 393216)
        return full, []
    rows = x[size == 26]
    pattern = rows.copy()
    pattern[pattern == -1] = 1
    labels, ids = np.unique(pattern, axis=0, return_inverse=True)
    return full, pairs((r, masks(rows[ids.ravel() == i] == -1).tolist())
                       for i, r in enumerate(labels))


def local(d):
    path = Path(__file__).resolve().parents[2] / 'verifications/improved'
    data = json.loads((path / f'dim33-38-joint-sign-exchanges/d{d}.json').read_text())
    codes = [(row, span(g)) for row, g in data['dense'] if 2 in map(abs, row)]
    return sorted(data['full']), pairs(codes, d == 33)


for d in range(32, 40):
    full, dense = local(d) if d in (33, 34, 38) else archive(Path(sys.argv[1]), d)
    print(d, len(full), len(dense))
    for a, b in dense:
        print(a, b)
    for i in range(0, len(full), 8):
        print(*full[i:i+8])
