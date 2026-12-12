"""Reconstruct the witnesses, including both choices of central frames in 27D."""
from hashlib import sha256

import numpy as np

from planes import c, check, HERE, REPO, B, FRAMES
# Use the independent all-pairs checker in the quaternary frame package.
from verify import geometry

OLD = REPO / 'research/25-31-quaternary-frames-20261212/data'
TAILS = np.array([[4, 4, 0], [4, -4, 0], [4, 0, 4], [4, 0, -4],
                  [0, 4, 4], [0, 4, -4]], dtype=np.int16)


def packets(assignment):
    """Expand rows (frame, root, tail coordinates) and collect the paid endpoints."""
    _, root, frames = c.geometry()
    removed, added = [], []
    for f in np.unique(assignment[:, 0]):
        axes, b = frames[f]
        rows = assignment[assignment[:, 0] == f]
        r = np.stack([root[j] for j in rows[:, 1]])
        tails = rows[:, 2:]
        check(len(r) in (2, 8), 'Wrong number of root lines')
        for matrix in (r, tails):
            check(np.array_equal(matrix @ matrix.T, 32*np.eye(len(r))), 'Frame angles')
        used = (axes @ r.T != 0).any(1)
        check(used.sum() == len(r), 'Wrong number of axes')
        bank = np.tile(b, (len(r), 1))
        removed.append(c.signed(axes[used].repeat(16, 0), bank))
        added.append(c.signed(r.repeat(16, 0), bank, tails.repeat(16, 0)))
    return removed, added


def packed(parts):
    rows = c.sorted_rows(np.vstack(parts))
    check(abs(rows).max() <= 16, 'Coefficient overflow')
    return rows.astype('i1')


def assignments27(design, balanced):
    orders = design['orders']
    if balanced:
        # Keep the 96 other frames, switch to one central frame per plane.
        orders = np.vstack([orders[orders[:, 0] > 3],
                            [[1, 72, 0], [3, 76, 1], [2, 132, 2]]])
    check(len(np.unique(orders[:, 0])) == len(orders) == 99, 'Repeated frame')
    sizes = [33]*3 if balanced else [34, 33, 32]
    check(np.bincount(orders[:, 2]).tolist() == sizes, 'Tail plane sizes')
    rows = [[f, r ^ (s*f), *TAILS[2*k+s]] for f, r, k in orders for s in range(2)]
    return np.array(rows, dtype=np.int16)


def build27(balanced=False):
    shell, _, frames = c.geometry()
    with np.load(HERE / 'design27.npz') as data:
        design = {k: data[k].astype(np.int16) for k in data.files}
    rows = assignments27(design, balanced)
    removed, added = packets(rows)
    added.append(c.signed(np.pad(2*TAILS, ((0, 0), (24, 0)))))
    if not balanced:
        for i, key, prefix, pad in [(0, 'octad', 'i', (0, 16)),
                                    (1, 'complement', 'j', (8, 0))]:
            for f, t in zip(design[key], 8*np.eye(3, dtype=np.int16)):
                bank = frames[f][i]
                added.append(c.signed(np.pad(bank, ((0, 0), pad)), np.tile(t, (len(bank), 1))))
            mid = np.pad(design[prefix+'mids'], ((0, 0), pad))
            pure = shell[(c.norm2(shell[:, :8]) == (128 if i == 0 else 0))]
            hits = mid @ pure.T == 96
            check((hits.sum(1) == 2).all() and np.array_equal(hits.astype('i2') @ pure, 2*mid),
                  'Midpoint endpoints')
            deleted = c.signed(c.lines(pure[hits.any(0)]))
            check(len(deleted) == (92 if i == 0 else 256), 'Endpoint bill')
            removed.append(deleted)
            added.append(c.signed(mid, design[prefix+'tails']))
    added.append(np.pad(c.without(shell, removed), ((0, 0), (0, 3))))
    return packed(added)


def midpoint_test():
    """Check every balanced triple, including both assignments of central frames."""
    shell, _, frames = c.geometry()
    p = c.lines(shell[c.norm2(shell[:, 8:]) == 128, 8:] // 2)
    gram = p @ p.T
    i, j = np.where(np.triu(abs(gram) == 16, 1))
    mid = p[i] + p[j]*np.sign(gram[i, j, None])
    check(len(mid) == 302400 and (c.norm2(mid) == 96).all(), 'J midpoint census')
    bank = np.vstack([frames[z][1] for z in FRAMES])
    values = np.empty((len(mid), 135), dtype='i1')
    for start in range(0, len(mid), 2048):
        x = mid[start:start+2048]
        dots = abs(x @ bank.T).reshape(len(x), 135, 16)
        values[start:start+len(x)] = dots.max(2)
    check(np.isin(values, [32, 48, 64]).all(), 'Frame product')
    packed_values = np.packbits(np.column_stack([values == 64, values == 48]), axis=1)
    _, indices, counts = np.unique(packed_values, axis=0, return_index=True, return_counts=True)
    profiles = values[indices]
    check(len(profiles) == 4725 and (counts == 64).all(), 'Midpoint profiles')

    # Do not assume the full isometry group of the binary labels acts on
    # these J profiles. Test every line of three labels and both orientations.
    types = np.array([[32, 48, 64], [32, 64, 64], [48, 48, 48],
                      [48, 48, 64], [64, 64, 64]])
    counts = np.array([3456, 9216, 18432, 172800, 98496])

    def histogram(triples):
        indices = (triples // 16 - 2) @ [9, 3, 1]
        return np.bincount(indices, minlength=27)

    expected = histogram(np.repeat(types, counts // 64, axis=0))
    polar = B[np.ix_(FRAMES, FRAMES)]
    tested = 0
    for i, j in zip(*np.where(np.triu(polar == 0, 1))):
        u = FRAMES[i] ^ FRAMES[j]
        if FRAMES[j] > u:
            continue
        k = np.searchsorted(FRAMES, u)
        check(FRAMES[k] == u, 'Singular line')
        fixed = []
        for l, r in [(i, j), (i, k), (j, k)]:
            mask = (polar[l] & polar[r]).astype(bool)
            check(mask.sum() == 32, 'Frame core')
            fixed.append(profiles[:, mask].max(1))
        for centres in [[i, k, j], [j, i, k]]:
            products = np.maximum(np.column_stack(fixed), profiles[:, centres])
            check(np.array_equal(histogram(np.sort(products, axis=1)), expected),
                  'Different midpoint distribution')
            tested += 1
    check(tested == 3150, 'Balanced triples')
    return [dict(maxima=t.tolist(), lines=int(n)) for t, n in zip(types, counts)]


def full_design():
    """Use all four z choices in each family, then match the remaining 15 frames."""
    _, root, _ = c.geometry()

    def matching(y, left, right):
        if y == 16:
            return []
        for j in sorted(left):
            if c.dot(j, y) >> 1 == 0:
                continue
            for k in sorted(right):
                if c.dot(k, y) != 1 or k in (c.scale(j, 2), c.scale(j, 3)):
                    continue
                rest = matching(y+1, left-{j}, right-{k})
                if rest is not None:
                    return [(y, j, k)] + rest
        return None

    def tails(x):
        return [r for label, r in root.items() if label % 16 == x]

    families, singles = [], []
    for x in range(1, 16):
        t = tails(x)
        zs = [z for z in range(16) if c.dot(x, z) == 1]
        for i, z in enumerate(zs):
            families.append([x, z, *t[2*i], *t[2*i+1]])
    for y, j, k in matching(1, set(range(1, 16)), set(range(1, 16))):
        t = tails(j)
        roots = [r for r in root if r % 16 == k and r < (r ^ (y*16))]
        for i, r in enumerate(roots):
            singles.append([y*16, r, *t[2*i], *t[2*i+1]])
    return c.assignments(dict(families=families, singles=singles))


def direct():
    """Build 32D, 40D and 48D. Each new block reuses only the 64+64 grid."""
    shell = c.geometry()[0]
    removed, added = packets(full_design())
    exterior = c.without(shell, removed)
    grid = shell[c.norm2(shell[:, 8:]) == 64]
    check(len(grid) == 69120 and not (c.norm2(exterior[:, 8:]) == 64).any(), 'Grid')
    x = packed([np.pad(exterior, ((0, 0), (0, 8))), *added])
    yield x
    for _ in range(2):
        layer = np.zeros((len(grid), x.shape[1]+8), dtype=np.int16)
        layer[:, 8:24] = grid[:, 8:]
        layer[:, -8:] = grid[:, :8]
        x = packed([np.pad(x, ((0, 0), (0, 8))), layer])
        yield x


def verify_points(workers, precision, export=None):
    def record(label, x, total):
        d = x.shape[1]
        check(len(x) == total, 'Point count')
        if label == 'filled48':
            receipt = all_pairs(x, precision, workers)
        else:
            receipt = geometry(d, x, np.empty((0, d), dtype='i1'), precision, workers)
        receipt.update(name=label, coefficient_sha256=sha256(x.tobytes()).hexdigest())
        if export:
            np.savez_compressed(export / (label+'.npz'), points=x)
        print(label, total, 'passed', flush=True)
        return receipt

    results = []
    with np.load(OLD / 'design26.npz') as design:
        rows = c.assignments(design)
        check(len(rows) == 68 and (rows[:, 4:] == 0).all() and
              (abs(rows[:, 2:4]) == 4).all(), '26D tail lines')
    removed, added = packets(rows[:, :4])
    x = packed([np.pad(c.without(c.geometry()[0], removed), ((0, 0), (0, 2))), *added])
    results.append(record('plane26', x, 200912))
    results.append(record('balanced27', build27(True), 209244))
    results.append(record('extended27', build27(), 209864))
    for x in direct():
        d = x.shape[1]
        results.append(record(f'direct{d}', x, 127440 + 8640*(d-16)))
        results.append(record(f'filled{d}', fill(x), {32: 269760, 40: 531120, 48: 756672}[d]))
    return results


def signed32(replacement=None):
    """Put the repository's nonantipodal 32D configuration in the free subspace."""
    import itertools
    import json
    folder = REPO / 'verifications/improved/dim32-35-signed-layers/nonantipodal32'
    cert = json.loads((folder / 'certificate32_352992_fixed_body_explicit.json').read_text())
    words = np.zeros(1, dtype='u4')
    for mask in cert['dense_generator']:
        words = np.r_[words, words ^ mask]
    dense = 2 - 4*((words[:, None] >> np.arange(32)) & 1).astype('i2')
    roots = np.zeros((1984, 32), dtype='i2')
    for k, (i, j) in enumerate(itertools.combinations(range(32), 2)):
        roots[4*k:4*k+4, i] = [-8, -8, 8, 8]
        roots[4*k:4*k+4, j] = [-8, 8, -8, 8]
    patterns = np.array([s for s in itertools.product((-4, 4), repeat=8)
                         if s.count(-4) % 2 == 0])
    full = np.zeros((len(cert['full_even_supports']), 128, 32), dtype='i2')
    for bank, mask in zip(full, cert['full_even_supports']):
        bank[:, [j for j in range(32) if mask >> j & 1]] = patterns
    if replacement is not None:
        cert['exceptional_signed_points'] = replacement.tolist()
    signs = np.array([[0 if not (mask >> j & 1) else -4 if minus >> j & 1 else 4
                       for j in range(32)] for mask, minus in cert['exceptional_signed_points']])
    if replacement is not None:
        return np.vstack([dense, roots, full.reshape(-1, 32), signs])
    # Keep two full octads on the split block and swap two coordinate pairs on the remaining blocks.
    order = np.r_[0:22, 24:26, 22:24, 26:32]
    return np.vstack([dense, roots, full.reshape(-1, 32), signs])[:, order]


def fill(x):
    """Replace the old 240 pure octad points by a complete zero-projection layer."""
    shell = c.geometry()[0]
    d = x.shape[1]
    # The first block and these two disjoint octads partition the 24 coordinates.
    octad = [0, 1, 2, 3, 5, 6, 8, 11]
    perm = octad + sorted(set(range(16)) - set(octad))
    if d == 32:
        y = shell[c.norm2(shell[:, :8]) == 0, 8:][:, perm]
    elif d == 40:
        y = shell[:, [*range(8), *[8+j for j in perm]]]
    else:
        check(d == 48, 'Unexpected dimension')
        y = signed32()
    pure = np.column_stack([y[:, :8], np.zeros((len(y), 16), dtype='i2'), y[:, 8:]])
    outside = x[(x[:, 8:24] != 0).any(1)]
    check(len(outside) == 127200 + 8640*(d-16), 'Nonzero projections')
    return packed([outside, pure])


def all_pairs(x, precision, workers):
    """The 48D union need not have antipodes. Check the entire upper triangle."""
    from concurrent.futures import ThreadPoolExecutor
    values = x.astype({32: np.float32, 64: np.float64}[precision])
    check(abs(values).max() <= 16 and (c.norm2(values) == 128).all(), 'Norm')
    block = 2048

    def batch(i):
        lhs = values[i:i+block]
        for j in range(0, i+1, block):
            gram = lhs @ values[j:j+block].T
            if j == i:
                np.fill_diagonal(gram, 0)
            check(gram.max() <= 64, f'Nonantipodal product at {i}, {j}')

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(batch, range(0, len(x), block)))
    n = len(x)
    return dict(dimension=x.shape[1], points=n, squared_norm=128, product_limit=64,
                unordered_pairs_covered=n*(n-1)//2, status='PASS')
