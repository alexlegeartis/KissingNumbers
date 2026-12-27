"""Build a seven-dimensional section and refill the triangles via cycle matchings."""
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NORMAL = np.array([-1, 1, -1, 1, 1, 1, 1, 1], dtype=np.int16)
AXIS = 256

# The same doubled E8 alphabet as dim32-34-four-e8-blocks.
DUAL = np.array([
    [-3, -1, -1, -1, -1, -1, -1,  1],
    [-2, -2, -2,  0,  0,  0,  2,  0],
    [-2, -2,  0, -2,  2,  0,  0,  0],
    [-2,  0,  0, -2,  0,  0, -2, -2],
    [-4,  0,  0,  0,  0,  0,  0,  0],
    [-2, -2, -2,  0,  0,  0,  0, -2],
    [-2, -2,  0, -2,  0,  2,  0,  0],
    [-2,  0, -2,  0, -2,  2,  0,  0],
], dtype=np.int16)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def bit(x, y):
    return (x & y).bit_count() % 2


def weight(z):
    if z == AXIS:
        return 4
    return 2 - bit(z % 16, z // 16) if z else 0


def lattice(prefix, parity, remaining):
    if len(prefix) == 8:
        if sum(prefix) % 4 == 0:
            yield prefix
        return
    bound = isqrt(remaining)
    for v in range(-bound + (bound + parity) % 2, bound + 1, 2):
        yield from lattice(prefix + (v,), parity, remaining - v*v)


def alphabet():
    rows = [v for p in (0, 1) for v in lattice((), p, 16)]
    require(len(rows) == len(set(rows)) == 2401, 'short vector count')
    a = np.array(rows, dtype=np.int16)
    pairings = a @ DUAL.T
    require(not (pairings % 4).any(), 'nonintegral pairing')
    labels = ((pairings // 4) % 2) @ (1 << np.arange(8))
    groups = [a[labels == i] for i in range(256)]
    groups.append(2*a[(a*a).sum(axis=1) == 8])
    for i, g in enumerate(groups):
        size = {0: 1, 1: 2, 2: 16, 4: 240}[weight(i)]
        require(len(g) == size and ((g*g).sum(axis=1) == 8*weight(i)).all(),
                f'wrong multiplicity or norm in group {i}')
        require({tuple(-v) for v in g} == {tuple(v) for v in g}, f'antipodes in {i}')
    return groups


def section(groups):
    """Reflect the normal into (0,0,-2,0,0,0,0,2), then merge two equal coordinates."""
    root = NORMAL.copy()
    root[2] += 2
    root[7] -= 2
    require(root @ root == 8 and root @ NORMAL == 4, 'Invalid reflection')
    result = []
    for group in groups:
        a = group[group @ NORMAL == 0]
        require(not ((a @ root) % 4).any(), 'Nonintegral reflection')
        b = a - ((a @ root // 4)[:, None] * root)
        require(np.array_equal(b[:, 2], b[:, 7]), 'Wrong section')
        c = b[:, [0, 1, 3, 4, 5, 6, 2]]
        require(np.array_equal((c*c).sum(1) + c[:, -1]**2, (a*a).sum(1)), 'Lengths')
        result.append(c)
    return result


def maxima(groups, metric):
    """Maximum scalar products for distinct groups and local lift check."""
    sizes = np.array([len(g) for g in groups])
    used = np.flatnonzero(sizes)
    a = np.vstack(groups)
    gram = (a * metric) @ a.T
    starts = np.cumsum([0, *sizes[used]])
    result = np.zeros((257, 257), dtype=np.int16)
    reduced = np.maximum.reduceat(gram, starts[:-1], axis=0)
    result[np.ix_(used, used)] = np.maximum.reduceat(reduced, starts[:-1], axis=1)
    for t, i, j in zip(used, starts, starts[1:]):
        sub = gram[i:j, i:j].copy()
        require(np.all(np.diag(sub) == 8*weight(int(t))), 'Local norm')
        np.fill_diagonal(sub, -100)
        require(sub.max() <= 8*weight(int(t))-16, 'Local separation')
    return result


def fixed_words():
    for i in range(4):
        yield tuple(AXIS if j == i else 0 for j in range(4))
    for i, j in combinations(range(4), 2):
        for y in range(1, 16):
            yield tuple(16*y if k in (i, j) else 0 for k in range(4))


def cycles():
    """Each edge of a cycle represents one placement of two light labels."""
    for heavy in range(4):
        i, j, k = [p for p in range(4) if p != heavy]
        for x in range(1, 16):
            roots = [x + 16*y for y in range(16) if bit(x, y)]
            for a, b in combinations(roots, 2):
                yield from cycle(heavy, x, a, b, i, j, k)
            for a in roots:
                yield from cycle(heavy, x, a, a, i, j, k)


def cycle(heavy, x, a, b, i, j, k):
    vertices = [(i, a), (j, b), (k, a), (i, b), (j, a), (k, b)]
    if a == b:
        vertices = vertices[:3]
    edges = []
    for (p, r), (q, s) in zip(vertices, vertices[1:] + vertices[:1]):
        row = [0]*4
        row[heavy], row[p], row[q] = x ^ a ^ b, r, s
        edges.append(row)
    yield edges


@lru_cache(maxsize=2)
def matchings(length):
    return np.array([bits for bits in product((0, 1), repeat=length)
                     if not any(bits[i-1] and bits[i] for i in range(length))],
                    dtype=np.int32)


def populations(rows, sizes):
    return np.prod(sizes[np.arange(4), rows], axis=-1)


def products(a, b, tables):
    return sum(tables[j][a[:, j, None], b[None, :, j]] for j in range(4))


def compatible(rows, target, tables):
    allowed = []
    for i in range(0, len(rows), 256):
        gram = products(rows[i:i+256], target, tables)
        allowed.append(gram.max(axis=1) <= 16)
    return np.concatenate(allowed)


def construct():
    full = alphabet()
    short = section(full)
    groups = [full]*3 + [short]
    sizes = np.array([[len(g) for g in line] for line in groups], dtype=np.int32)
    tables = [maxima(full, np.ones(8, np.int16))]*3 + [
        maxima(short, np.array([1]*6 + [2], dtype=np.int16))]
    four = np.array([list(bytes.fromhex(t)) for t in
                     (HERE/'four.txt').read_text(encoding='ascii').splitlines()], dtype=np.int16)
    require(four.ndim == 2 and four.shape[1] == 4, 'Word shape')
    require(np.all(populations(four, sizes) == 16), 'Four-root product size')
    require(all(weight(int(i)) == 1 for i in np.unique(four)), 'Expected four roots')

    fixed = np.array(list(fixed_words()), dtype=np.int16)
    fixed = fixed[populations(fixed, sizes) != 0]
    groups_of_edges = list(cycles())
    edges = np.vstack(groups_of_edges).astype(np.int16)
    size = populations(edges, sizes)
    good = compatible(edges, four, tables)
    chosen = []
    start = 0
    omitted = []
    for ring in groups_of_edges:
        stop = start + len(ring)
        score = size[start:stop]
        options = matchings(len(ring))
        candidate = options @ (score * good[start:stop])
        if candidate.max() < (options @ score).max():
            omitted.extend(r for r, size in zip(ring, score) if size)
            require(candidate.max() == 0, 'Unexpected partial matching')
        pick = options[candidate.argmax()].astype(bool) & good[start:stop] & (score > 0)
        chosen.extend(edges[start:stop][pick])
        start = stop
    require(omitted == [[10, 154, 154, 0]], 'Unexpected cost of the four-root products')
    words = np.vstack((fixed, chosen, four)).astype(np.int16)
    return words, sizes, groups, tables


def expand(words, groups):
    points = []
    for row in words:
        factors = [alphabet_[label] for alphabet_, label in zip(groups, row)]
        indices = np.indices([len(v) for v in factors]).reshape(4, -1)
        points.append(np.column_stack([v[i] for v, i in zip(factors, indices)]))
    rows = np.vstack(points)
    require(rows.shape[1] == 31 and np.abs(rows).max() <= 8, 'Export range')
    return rows.astype(np.int8)
