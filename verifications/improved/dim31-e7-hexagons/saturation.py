"""Rule out adding even a single vector from the same norm-32 lattice shell."""
from itertools import combinations

import numpy as np

from construct import AXIS, NORMAL, alphabet, construct, lattice, products, require, weight


def bounds(groups):
    # For each possible candidate lift, a retained product can use its best
    # local lift. Minimize over the candidate lift to obtain a lower bound.
    used = np.array([i for i, g in enumerate(groups) if len(g)])
    starts = np.cumsum([0] + [len(groups[i]) for i in used])[:-1]
    a = np.vstack(groups)
    maxima = np.maximum.reduceat(a @ a.T, starts, axis=1)
    result = np.zeros((257, 257), dtype=np.int16)
    result[np.ix_(used, used)] = np.minimum.reduceat(maxima, starts, axis=0)
    return result


def blocked(candidates, words, tables):
    for k in range(0, len(candidates), 128):
        scores = products(candidates[k:k+128], words, tables)
        require(np.all(scores.max(axis=1) > 16), 'Possible insertion')


def long_blocks(full, short, roots, words, tables):
    a = np.array([row for p in (0, 1) for row in lattice((), p, 32)], dtype=np.int16)
    b = a[a @ NORMAL == 0]
    counts = []
    for group, rows in ((full, a), (short, b)):
        norms = (rows*rows).sum(axis=1)
        require(np.all(norms % 8 == 0), 'Norm multiples')
        counts.append(np.bincount(norms // 8).astype(np.int64))
        long = rows[norms > 16]
        remaining = long[(long @ group[AXIS].T).max(axis=1) <= 16]
        if group is full:
            require(len(remaining) == 0, 'Long E8 block')
    # Only the fourth block can have squared norm above 16. Each surviving
    # length-24 vector has to be paired with one root in a different block.
    require(len(remaining) == 56 and np.all((remaining*remaining).sum(axis=1) == 24),
            'Long E7 block')
    m = np.zeros((len(remaining), 257), dtype=np.int16)
    for i, g in enumerate(short):
        if len(g):
            m[:, i] = (remaining @ g.T).max(axis=1)
    for j in range(3):
        body = tables[j][roots[j][:, None], words[:, j]]
        for v in m[:, words[:, 3]]:
            require(np.all((body + v).max(axis=1) > 16), 'Long block plus root')
    shell = counts[1]
    for _ in range(3):
        shell = np.convolve(shell, counts[0])
    return int(shell[4])


def heavy_blocks(roots, heavy, words, triples, tables, groups):
    pairs = words[(words != 0).sum(axis=1) == 2]
    for i, j in combinations(range(4), 2):
        a = np.zeros((len(heavy[i])*len(heavy[j]), 4), dtype=np.int16)
        a[:, i] = np.repeat(heavy[i], len(heavy[j]))
        a[:, j] = np.tile(heavy[j], len(heavy[i]))
        blocked(a, pairs, tables)
    for h in range(4):
        # A retained product with this same heavy label can match the
        # candidate's heavy lift. This uses all 16 units of scalar product.
        # Each candidate root must therefore be orthogonal to every root
        # already paired with this heavy label in its position.
        allowed = {}
        for j in range(4):
            if j == h:
                continue
            ok = np.zeros((257, 257), dtype=bool)
            for f in heavy[h]:
                used = triples[triples[:, h] == f, j]
                ok[f, roots[j]] = ~(tables[j][roots[j][:, None], used] > 0).any(axis=1)
            allowed[j] = ok
        for i, j in combinations(allowed, 2):
            f, r, s = np.where(allowed[i][:, :, None] & allowed[j][:, None, :])
            a = np.zeros((len(f), 4), dtype=np.int16)
            a[:, h], a[:, i], a[:, j] = f, r, s
            good = products(a, pairs, tables).max(axis=1) <= 16
            candidates = a[good]
            for k in range(0, len(candidates), 128):
                batch = candidates[k:k+128]
                scores = products(batch, words, tables)
                # Several different products may jointly cover a heavy group.
                # Test any unresolved label separately for every heavy lift.
                for row in batch[scores.max(axis=1) <= 16]:
                    rest = sum(tables[p][row[p], words[:, p]] for p in (i, j))
                    lifts = groups[h][row[h]]
                    exact = np.zeros((len(lifts), 257), dtype=np.int16)
                    for z, g in enumerate(groups[h]):
                        if len(g):
                            exact[:, z] = (lifts @ g.T).max(axis=1)
                    require(np.all((rest + exact[:, words[:, h]]).max(axis=1) > 16),
                            'Heavy lift plus two roots')


def four_roots(roots, words, triples, tables):
    # Record incompatible triples of root labels on each projection.
    # Testing cases with one matching root suffices to prune the list.
    allowed = [np.ones([len(roots[j]) for j in range(4) if j != k], dtype=bool)
               for k in range(4)]
    for row in triples:
        nz = np.flatnonzero(row)
        tab = allowed[int(np.argmin(row))]
        for pos, j in enumerate(nz):
            # Labels above AXIS denote subsets of heavy groups in the line construction.
            if row[j] < AXIS and weight(int(row[j])) == 1:
                k, l = [i for i in nz if i != j]
                a = tables[k][roots[k], row[k]]
                b = tables[l][roots[l], row[l]]
                index = np.searchsorted(roots[j], row[j])
                np.moveaxis(tab, pos, 0)[index] &= 8 + a[:, None] + b <= 16
    four = words[(words != 0).all(axis=1)]
    count = 0
    for i, a in enumerate(roots[0]):
        j, k, l = np.where(allowed[0] & allowed[1][i, None, :, :]
                           & allowed[2][i, :, None, :] & allowed[3][i, :, :, None])
        count += len(j)
        blocked(np.column_stack((np.full_like(j, a), roots[1][j], roots[2][k],
                                 roots[3][l])), four, tables)
    return count


def check(words, sizes):
    full = alphabet()
    short = [g[g @ NORMAL == 0] for g in full]
    tables = [bounds(full)]*3 + [bounds(short)]
    w = np.array([weight(i) for i in range(257)])
    roots = [np.flatnonzero((w == 1) & (v > 0)) for v in sizes]
    heavy = [np.flatnonzero((w == 2) & (v > 0)) for v in sizes]
    require(np.array_equal(words[:4], AXIS*np.eye(4)), 'Missing axial product')
    triples = words[(words != 0).sum(axis=1) == 3]
    total = long_blocks(full, short, roots, words, tables)
    heavy_blocks(roots, heavy, words, triples, tables, [full]*3 + [short])
    count = four_roots(roots, words, triples, tables)
    require(total == 2670280398 and count == 20752, 'Shell counts')
    print(f'{count:,} four-root words after screening against triples')
    print(f'PASS  No further point among the {total:,} vectors of the 31D lattice shell.')


if __name__ == '__main__':
    body, sizes, _, _ = construct()
    check(body, sizes)
