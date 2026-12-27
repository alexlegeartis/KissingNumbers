#!/usr/bin/env python3
"""Check that the 32D configuration covers its entire squared-norm-32 lattice shell."""

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def local_bounds(groups):
    v = np.concatenate(groups)
    cuts = np.cumsum([0] + list(map(len, groups)))[:-1]
    # The candidate is a single fixed lift. The blocking product can choose
    # its best lift in each block separately. Minimize over the candidate last.
    maxima = np.maximum.reduceat(v @ v.T, cuts, axis=1)
    bounds = np.minimum.reduceat(maxima, cuts, axis=0)
    require(bounds.min() >= 0, 'negative local bound')
    return bounds


def long_blocks(groups, axial):
    rows = np.array([v for p in (0, 1) for v in long_vectors((), p, 32)], dtype=np.int16)
    norms = (rows*rows).sum(axis=1)
    require(set(norms) == {24, 32}, 'unexpected squared norm above 16')
    require((rows @ axial.T).max(axis=1).min() > 16, 'long block escaped the axes')
    return [int((norms == n).sum()) for n in (24, 32)]


def long_vectors(prefix, parity, remaining):
    if len(prefix) == 8:
        if remaining < 16 and sum(prefix) % 4 == 0:
            yield prefix
        return
    for v in range(-4-parity, 6, 2):
        if v*v <= remaining:
            yield from long_vectors(prefix + (v,), parity, remaining - v*v)


def heavy_blocks(m, body, w, roots):
    heavy = np.flatnonzero(w == 2)
    flat = np.arange(16, 256, 16)
    for i in range(4):
        for j in range(i+1, 4):
            for t in flat:
                require(tuple(t if k in (i, j) else 0 for k in range(4)) in body,
                        'missing two-block product')
    h = m[np.ix_(heavy, flat)]
    r = m[np.ix_(roots, flat)]
    require(((h[:, None, :] + h[None, :, :]).max(axis=2) > 16).all(), 'two heavy blocks')
    # A heavy and a light block that survive all two-block products.
    possible = np.zeros_like(m, dtype=bool)
    possible[np.ix_(heavy, roots)] = (h[:, None, :] + r[None, :, :]).max(axis=2) <= 16
    used = np.zeros((4, len(w), 4, len(w)), dtype=bool)
    triples = []
    for row in body:
        pattern = [w[z] for z in row]
        if sorted(pattern) != [0, 1, 1, 2]:
            continue
        triples.append(row)
        i = pattern.index(2)
        for j in range(4):
            if pattern[j] == 1:
                used[i, row[i], j, row[j]] = True
    # Matching the heavy block and one root gives 16 + 8, even if the
    # other root contributes zero. At most one root position can remain.
    for i in range(4):
        for t in heavy:
            slots = [j for j in range(4) if j != i and (possible[t] & ~used[i, t, j]).any()]
            require(len(slots) < 2, 'two available root positions')
    return triples


def root_candidates(m, w, roots, triples):
    # Forbid triples of root labels that meet a 2110 product too closely.
    # A sum above 16 needs an exact root match, since 4+4+8 = 16.
    a = m[roots]
    r = len(roots)
    index = {x: i for i, x in enumerate(roots)}
    require(a[:, w == 2].max() <= 8 and
            (a[:, roots] - 8*np.eye(r, dtype=int)).max() <= 4, 'local maxima')
    allowed = np.ones((4, r, r, r), dtype=bool)
    for row in triples:
        sub = [v for v in row if v]
        table = allowed[row.index(0)]
        for i, z in enumerate(sub):
            if w[z] == 1:
                x, y = [v for k, v in enumerate(sub) if k != i]
                best = a[index[z], z] + a[:, x, None] + a[None, :, y]
                np.moveaxis(table, i, 0)[index[z]] &= (best <= 16)

    # Intersect the four projections without storing a 120^4 array.
    survivors = []
    for i in range(r):
        mask = (allowed[0] & allowed[1, i, None, :, :]
                & allowed[2, i, :, None, :] & allowed[3, i, :, :, None])
        j, k, l = np.nonzero(mask)
        survivors.append(roots[np.column_stack((np.full_like(j, i), j, k, l))])
    return np.concatenate(survivors)


def four_roots(m, body, w, roots, triples, populations):
    survivors = root_candidates(m, w, roots, triples)
    selected = np.array([row for row in body if all(w[x] == 1 for x in row)])
    require((len(survivors), len(selected)) == populations, 'four-root populations')
    for lo in range(0, len(survivors), 256):
        x = survivors[lo:lo+256]
        score = sum(m[x[:, j, None], selected[None, :, j]] for j in range(4))
        require((score.max(axis=1) > 16).all(), 'an uncovered four-root product')
    return len(survivors)


def check_shell(groups, body, weights, axis, populations=(42000, 3200)):
    m = local_bounds(groups)
    roots = np.flatnonzero(weights == 1)
    require(all(tuple(axis if j == i else 0 for j in range(4)) in body
                for i in range(4)), 'missing axial product')
    n24, n32 = long_blocks(groups, groups[axis])
    triples = heavy_blocks(m, body, weights, roots)
    n = four_roots(m, body, weights, roots, triples, populations)
    n8 = sum(len(groups[z]) for z in roots)
    n16 = sum(len(groups[z]) for z in np.flatnonzero(weights == 2))
    total = 4*n32 + 12*n24*n8 + 6*n16**2 + 12*n16*n8**2 + n8**4
    require(total == 4858169280, 'shell size')
    print(f'{len(roots)**4:,} four-root words, {n:,} after the triangle test, none uncovered')
    print(f'PASS  No further point among the {total:,} vectors in this 32D lattice shell.')


if __name__ == '__main__':
    from verify import AXIS, block, core, weight
    alphabet = block['alphabet']()
    check_shell(alphabet, set(core()), np.array(list(map(weight, range(len(alphabet))))), AXIS)
