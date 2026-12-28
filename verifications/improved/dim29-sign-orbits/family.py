"""Verify the independent choices, distinguish their rows and decode an index."""
import math

from verify import HERE, cross, keys, np, require, sort_rows, validate


def components(g):
    labels = np.full(len(g), -1, dtype=int)
    for i in range(len(g)):
        if labels[i] >= 0:
            continue
        labels[i] = i
        queue = [i]
        while queue:
            row = queue.pop()
            for j in np.flatnonzero(g[row] & (labels < 0)):
                labels[j] = i
                queue.append(j)
    return np.bincount(labels)[labels]


def full_rank(a):
    rows = a.astype(np.int64) % 101
    for j in range(29):
        pivots = np.flatnonzero(rows[j:, j])
        if not len(pivots):
            return False
        i = j + int(pivots[0])
        rows[[j, i]] = rows[[i, j]]
        rows[j] = rows[j] * pow(int(rows[j, j]), -1, 101) % 101
        rows[j+1:] = (rows[j+1:] - rows[j+1:, j, None]*rows[j]) % 101
    return True


def distinguish(a):
    # Every color is an isometry invariant within this fixed subset.
    g = a @ a.T
    colors = np.zeros(len(a), dtype=np.int64)
    while True:
        signature = np.column_stack((colors, np.sort(512*colors + g, axis=1)))
        classes, new = np.unique(signature, axis=0, return_inverse=True)
        if len(classes) == len(a):
            return
        require(len(classes) > colors.max()+1, 'Indistinguishable reference rows')
        colors = new.ravel()


def rigidity(pinned, vectors, sizes):
    p = pinned.astype(np.int16)
    q = np.vstack((vectors, -vectors)).astype(np.int16)
    big = np.tile(sizes >= 12, 2)
    # The unpaired rows are partitioned by edges with inner product below -64.
    # A variable component lies in one block with at most 2*24 rows.
    lengths = components(p @ p.T < -64)
    ref = p[lengths == 64]
    require(len(ref) == 64, 'Reference component')
    for step in range(5):
        if step >= 3:
            distinguish(ref)
        # Sorted products require only setwise invariance. After refinement
        # makes every reference point fixed, use the products in row order.
        def signatures(a):
            scores = a @ ref.T
            return list(map(bytes, np.sort(scores, axis=1) if step < 3 else scores))

        pool = signatures(q)
        all_signatures = set(pool)
        large_signatures = {s for s, ok in zip(pool, big) if ok}
        fixed = [s not in (large_signatures if size >= 24 else all_signatures)
                 for s, size in zip(signatures(p), lengths)]
        ref = p[fixed]
    require(len(ref) == len(p) == 292 and full_rank(ref), 'Reference span')
    distinguish(ref)


def decode_tables(data):
    vectors = data['vectors']
    indices, shapes = data['options'], data['shapes']
    owner = np.full(len(vectors), -1, dtype=int)
    require(indices.dtype == np.uint16 and int(indices.max()) < len(vectors) and
            shapes.shape == (133, 2), 'Block data')
    start = 0
    tables = []
    for i, (n, k) in enumerate(shapes.tolist()):
        require(n >= 2 and 0 < k <= 24, 'Block size')
        stop = start + n*k
        t = np.sort(indices[start:stop].reshape(n, k), axis=1)
        require(np.all(t[:, 1:] > t[:, :-1]) and len(np.unique(t, axis=0)) == n,
                'Repeated choice or repeated row within a choice')
        require(np.all(owner[t] == -1), 'Shared option across blocks')
        owner[t] = i
        tables.append(t)
        start = stop
    require(start == len(indices) and np.all(owner >= 0), 'Incomplete block data')

    # Different blocks can choose either sign. Within a block we may select
    # one positive menu item and the negative of any menu item independently.
    a = vectors.astype(np.float32)
    g = a @ a.T
    require(g.min() >= -64, 'Conflicting opposite choices')
    np.fill_diagonal(g, 0)
    i, j = np.nonzero(g > 64)
    require(np.all(owner[i] == owner[j]), 'Cross-block conflict')
    for t in tables:
        require(g[t[:, :, None], t[:, None, :]].max() <= 64, 'Conflict in a menu item')
    return tables, shapes[owner, 1]


def verify_family(points, claims, index):
    with np.load(HERE/'family.npz', allow_pickle=False) as source:
        data = dict(source)
    p, old, pair, v = (data[k] for k in ('pinned', 'replaced', 'double', 'vectors'))
    require(pair.shape == (2, 128, 29) and p.shape == (292, 29) and old.shape == (146, 29),
            'Family sizes')
    validate(np.vstack((p, pair[0], pair[1], v, -v)))
    tables, sizes = decode_tables(data)
    total = 2*math.prod(len(t)**2 for t in tables)
    require(total == claims['family_size'] and 2**411 <= total < 2**412, 'Family count')
    require(0 <= index < total, 'Index outside the family')

    first = v[np.concatenate([table[0] for table in tables])]
    removed = np.vstack((old, -old, pair[0], first, -first))
    validate(removed)
    common = points[~np.isin(keys(points), keys(removed))]
    require(len(common) == 230600 and len(common)+len(removed) == len(points),
            'Starting exchange does not fit')
    for branch in pair:
        a = sort_rows(branch)
        require(np.array_equal(a, -a[::-1]), 'Unpaired row in the binary choice')
        cross(branch, p)
        cross(branch, v, absolute=True)
    for a in (p, *pair):
        g = a.astype(np.int16) @ a.astype(np.int16).T
        np.fill_diagonal(g, 0)
        require(g.max() <= 64, 'Conflict in the fixed rows')
    cross(p, v, absolute=True)
    require(np.array_equal(common, -common[::-1]), 'Common part lacks opposites')
    cross(np.vstack((p, pair[1], v)), common, absolute=True)
    require(not np.isin(keys(-p), keys(p)).any(), 'Opposite reference points')
    rigidity(p, v, sizes)

    index, bit = divmod(index, 2)
    rows = [common, p, pair[bit]]
    for t in tables:
        index, left = divmod(index, len(t))
        index, right = divmod(index, len(t))
        rows.extend((v[t[left]], -v[t[right]]))
    member = sort_rows(np.vstack(rows))
    require(index == 0 and len(member) == len(points), 'Index decoding')
    print(f'PASS 29D  {len(tables)} independent blocks  {total} inequivalent configurations')
    return member
