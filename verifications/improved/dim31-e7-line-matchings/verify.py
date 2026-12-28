"""Reconstruct a 31D spherical code with a separate matching on every heavy line."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'dim31-e7-hexagons'))
from saturation import AXIS, NORMAL, blocked, bounds, four_roots, long_blocks
from construct import (alphabet, compatible, cycles, expand, fixed_words, matchings,
                       populations, products, require, section, weight)

METRICS = [[1]*8]*3 + [[1]*6 + [2]]


def lift_table(groups, metric):
    """Check separations within each lift set and tabulate pairwise maxima."""
    sizes = np.array([len(g) for g in groups])
    used = np.flatnonzero(sizes)
    offsets = np.cumsum([0, *sizes[used]])
    a = np.vstack(groups)
    gram = (a * np.asarray(metric, dtype=np.int16)) @ a.T
    result = np.zeros((len(groups), len(groups)), dtype=np.int16)
    row_max = np.maximum.reduceat(gram, offsets[:-1], axis=0)
    result[np.ix_(used, used)] = np.maximum.reduceat(row_max, offsets[:-1], axis=1)
    for i, j, k in zip(used, offsets, offsets[1:]):
        norm = 8*weight(int(i)) if i < 257 else 16
        block = gram[j:k, j:k].copy()
        require(np.all(block.diagonal() == norm), 'Local norm')
        np.fill_diagonal(block, -100)
        require(block.max() <= norm - 16, 'Two lifts from one group are too close')
    return result


def line_tables(block, metric):
    """Give each pair of opposite heavy lifts a separate local index."""
    extended = list(block)
    lines = {}
    for h, lifts in enumerate(block):
        if weight(h) != 2 or not len(lifts):
            continue
        require(np.array_equal(lifts, -lifts[::-1]), 'Opposite lift order')
        lines[h] = []
        for i in range(len(lifts)//2):
            lines[h].append(len(extended))
            extended.append(lifts[[i, -1-i]])
    return lines, lift_table(extended, metric)


def rematch(four, blocks):
    full, last = (line_tables(blocks[i], METRICS[i]) for i in (0, 3))
    local = [full]*3 + [last]
    instructions, rows = [], []
    for ring in cycles():
        pos = next(i for i, h in enumerate(ring[0]) if weight(h) == 2)
        h = ring[0][pos]
        for j, index in enumerate(local[pos][0].get(h, [])):
            part = np.array(ring, dtype=np.int16)
            part[:, pos] = index
            instructions.append((len(rows), len(ring), pos, h, j))
            rows.extend(part)
    rows = np.array(rows, dtype=np.int16)
    tables = [t for _, t in local]
    # Only the fourth block has empty groups. Its zero group contains the origin.
    nonempty = (tables[3].diagonal()[rows[:, 3]] > 0) | (rows[:, 3] == 0)
    allowed = nonempty & compatible(rows, four, tables)
    chosen = {}
    losses = Counter()
    for start, n, pos, h, j in instructions:
        sl = slice(start, start+n)
        options = matchings(n)
        scores = options @ allowed[sl]
        best = int(scores.argmax())
        losses[int((options @ nonempty[sl]).max() - scores[best])] += 1
        for offset in np.flatnonzero(options[best] & allowed[sl]):
            row = rows[start+offset].copy()
            row[pos] = h
            chosen.setdefault(tuple(row), []).append(j)
    return chosen, losses


def rebuild(four_path=HERE/'four.txt'):
    full = alphabet()
    blocks = [full]*3 + [section(full)]
    sizes = np.array([[len(g) for g in block] for block in blocks], dtype=np.int32)
    four = np.array([list(bytes.fromhex(t)) for t in
                     four_path.read_text(encoding='ascii').splitlines()], dtype=np.int16)
    require(four.ndim == 2 and four.shape[1] == 4, 'Word format')
    require(all(weight(int(i)) == 1 for i in np.unique(four)) and
            np.all(populations(four, sizes) == 16), 'Invalid four-root product')
    chosen, losses = rematch(four, blocks)
    fixed = np.array(list(fixed_words()), dtype=np.int16)
    fixed = fixed[populations(fixed, sizes) > 0]
    groups = [list(b) for b in blocks]
    index = [{} for _ in blocks]
    triangles = []
    # Combine selected lines on each edge into one lift set for the pair test.
    for word, lines in chosen.items():
        row = list(word)
        p = next(i for i, h in enumerate(row) if weight(h) == 2)
        h = int(row[p])
        if 2*len(lines) != sizes[p, h]:
            key = h, tuple(lines)
            if key not in index[p]:
                index[p][key] = len(groups[p])
                indices = lines + [-1-j for j in reversed(lines)]
                groups[p].append(blocks[p][h][indices])
            row[p] = index[p][key]
        triangles.append(row)
    words = np.vstack([fixed, triangles, four]).astype(np.int16)
    return words, groups, losses, sum(map(len, chosen.values())), len(four)


def check_shell(words, groups, tables, expected_remaining):
    """Exclude single vectors of norm squared 32 in the same product lattice."""
    full = groups[0][:257]
    short = [g[g @ NORMAL == 0] for g in full]
    lower = [bounds(full)]*3 + [bounds(short)]
    fixed = words[(words != 0).sum(axis=1) <= 2]
    triples = words[(words != 0).sum(axis=1) == 3]
    require(np.array_equal(fixed[:4], AXIS*np.eye(4)), 'Missing axial product')
    w = np.array([weight(i) for i in range(257)])
    sizes = [np.array([len(g) for g in block[:257]]) for block in groups]
    roots = [np.flatnonzero((w == 1) & (v > 0)) for v in sizes]
    heavy = [np.flatnonzero((w == 2) & (v > 0)) for v in sizes]
    total = long_blocks(full, short, roots, fixed, lower)
    for i, j in combinations(range(4), 2):
        a = np.zeros((len(heavy[i])*len(heavy[j]), 4), dtype=np.int16)
        a[:, i] = np.repeat(heavy[i], len(heavy[j]))
        a[:, j] = np.tile(heavy[j], len(heavy[i]))
        blocked(a, fixed, lower)

    # A proposed heavy lift need not occur in every retained subset of its
    # group. Check each line against the actual subsets stored in groups.
    for h, block in enumerate(groups):
        lifts = np.vstack([block[i][:len(block[i])//2] for i in heavy[h]])
        scaled = lifts * np.asarray(METRICS[h], dtype=np.int16)
        local = np.zeros((len(lifts), len(block)), dtype=np.int16)
        for j, g in enumerate(block):
            if len(g):
                local[:, j] = (scaled @ g.T).max(axis=1)
        mixed = tables.copy()
        mixed[h] = local
        allowed = {}
        for j in range(4):
            if j == h:
                continue
            ok = np.zeros((len(lifts), 257), dtype=bool)
            for i, scores in enumerate(local):
                # If a product can match the heavy lift, any positive
                # contribution at another position already exceeds 16.
                used = triples[scores[triples[:, h]] == 16, j]
                ok[i, roots[j]] = ~(tables[j][roots[j][:, None], used] > 0).any(axis=1)
            for row in fixed[(fixed[:, h] > 0) & (fixed[:, j] > 0)]:
                ok &= local[:, row[h], None] + tables[j][:257, row[j]] <= 16
            allowed[j] = ok
        for i, j in combinations(allowed, 2):
            f, r, s = np.where(allowed[i][:, :, None] & allowed[j][:, None, :])
            a = np.zeros((len(f), 4), dtype=np.int16)
            a[:, h], a[:, i], a[:, j] = f, r, s
            blocked(a, words, mixed)

    remaining = four_roots(roots, words, triples, tables)
    require(total == 2670280398 and remaining == expected_remaining, 'Shell counts')
    print(f'PASS  No further point among {total:,} vectors in the product lattice shell')


def check_products(words, groups):
    tables = [lift_table(g, m) for g, m in zip(groups, METRICS)]
    largest = 0
    for start in range(0, len(words), 256):
        gram = products(words[start:start+256], words[start:], tables)
        np.fill_diagonal(gram, 0)
        largest = max(largest, int(gram.max()))
    require(largest == 16, 'Separation of different products')
    return tables


def verify(words, groups, expected_remaining=10220):
    tables = check_products(words, groups)
    check_shell(words, groups, tables, expected_remaining)
    return expand(words, groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='Write 31 signed bytes per point')
    args = parser.parse_args()
    words, groups, losses, edges, four = rebuild()
    points = verify(words, groups)
    count = len(points)
    require(points.shape == (count, 31) and
            np.all((points.astype(np.int32)**2) @ np.array([1]*30 + [2]) == 32),
            'Squared norm')
    digest = sha256(points.tobytes()).hexdigest()
    results = dict(dimension=31, comparison=275726, lower_bound=count, gain=count-275726,
                   four=four, edges=edges, losses={str(k): v for k, v in losses.items()},
                   products=len(words), pairs=count*(count-1)//2, sha256=digest)
    require(count == 16398 + 8*edges + 16*four, 'Count')
    require(results == json.loads((HERE/'claims.json').read_text(encoding='ascii')), 'Ledger')
    print(f'PASS 31D  {count} points in {len(words)} products  '
          f'{count*(count-1)//2} pairs  maximum dot 16')
    print(f'SHA256 {digest}')
    if args.export:
        points.tofile(args.export)


if __name__ == '__main__':
    main()
