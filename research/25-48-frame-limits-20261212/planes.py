"""Finite upper bounds for whole-frame rotations and ordered pairs of root lines."""
from collections import Counter
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SOURCE = REPO / 'verifications/improved/dim28-31-quaternary-frames'
sys.path.insert(0, str(SOURCE))
import construct as c

check = c.require
LABELS = np.arange(256)
Q = np.array([c.dot(i % 16, i // 16) >> 1 for i in range(256)])
B = Q[:, None] ^ Q ^ Q[LABELS[:, None] ^ LABELS]
FRAMES = np.flatnonzero(Q == 0)[1:]
ROOTS = np.flatnonzero(Q == 1)


def search(blocked, seeds, workers):
    """Compile and run the complete deterministic enumeration in a private directory."""
    n = len(blocked)
    check(blocked.shape == (n, n) and blocked.diagonal().all() and
          np.array_equal(blocked, blocked.T), 'Invalid incompatibility graph')
    for s in seeds:
        check(len(set(s)) == len(s) and blocked[np.ix_(s, s)].sum() == len(s), 'Invalid seed')
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        blocked.astype('u1').tofile(tmp / 'graph')
        np.savetxt(tmp / 'seeds', seeds, fmt='%d', comments='',
                   header=f'{n} {len(seeds[0])} {len(seeds)}')
        subprocess.run(['g++', '-O3', '-std=c++17', '-march=native', '-fopenmp',
                        str(HERE / 'cliques.cpp'), '-o', 'check'], cwd=tmp, check=True)
        run = subprocess.run(['./check', 'graph', 'seeds', 'solutions'], cwd=tmp,
                             env={**os.environ, 'OMP_NUM_THREADS': str(workers)},
                             check=True, stdout=subprocess.PIPE, text=True)
        logs = np.fromstring(run.stdout, sep=' ', dtype=int).reshape(-1, 2)
        check(len(logs) == len(seeds), 'Incomplete enumeration')
        solutions = np.fromfile(tmp / 'solutions', sep=' ', dtype=int).reshape(-1, 34)
        check(len(solutions) == logs[:, 1].sum(), 'Missing extensions')
    return int(logs[:, 0].sum()), solutions


def rotation(workers):
    _, roots, frames = c.geometry()
    p = np.vstack([v for v, _ in frames.values()])
    r = np.stack(list(roots.values()))
    names = c.label(p)
    gram = abs(p @ p.T)
    blocked = (gram > 16) | (names[:, None] == names)
    # After the shared tail contributes 32, the maximum product on
    # complementary axes is 32 (polar form 0) or 16 (polar form 1).
    maxima = 32 - 16*B[names[:, None], names]
    check(np.array_equal(blocked, (names[:, None] == names) | (gram + 2*maxima > 64)),
          'Rotation graph')
    # The 120 root reflections are explicit permutations of the 1,080 lines.
    products = p @ r.T
    check((products % 16 == 0).all(), 'Root pairing')
    images = (p[None] - (products.T // 16)[:, :, None] * r[:, None]).reshape(-1, 8)
    images[images[np.arange(len(images)), (images != 0).argmax(1)] < 0] *= -1
    index = {tuple(v): i for i, v in enumerate(p)}
    generators = np.array([index[tuple(v)] for v in images]).reshape(120, -1)
    for g in generators:
        check(np.array_equal(np.sort(g), np.arange(len(p))) and
              np.array_equal(blocked[g[:, None], g], blocked), 'Rotation automorphism')

    def orbits(fixed, candidates):
        maps = generators[(generators[:, fixed] == fixed).all(1)]
        left = set(np.flatnonzero(candidates))
        while left:
            start = min(left)
            yield start
            queue = [start]
            left.remove(start)
            for i in queue:
                for j in maps[:, i]:
                    if j in left:
                        queue.append(j)
                        left.remove(j)

    first, = orbits([], np.ones(len(p), bool))
    second, = orbits([first], gram[first] == 16)
    seeds = [[first, second, i] for i in orbits([first, second],
                                             ~(blocked[first] | blocked[second]))]
    leaves, extensions = search(blocked, seeds, workers)
    check(len(seeds) == 14 and not leaves and not len(extensions), 'Rotation exclusion')
    with np.load(REPO / 'research/25-31-quaternary-frames-20261212/data/design25.npz') as data:
        points = [index[tuple(v if v[np.argmax(v != 0)] > 0 else -v)] for v in data['rotation']]
    check(len(points) == 10 and blocked[np.ix_(points, points)].sum() == 10, 'Rotation witness')
    return dict(lines=len(p), triple_seeds=len(seeds), maximum_axes=10)


def pair_graph():
    """Check all geometry used to reduce the whole-frame problem to a graph."""
    _, roots, frames = c.geometry()
    check(set(frames) == set(FRAMES) and set(roots) == set(ROOTS), 'Quadratic form')
    check(np.array_equal(B, B.T), 'Polar symmetry')
    check(all(np.array_equal(B[i] ^ B[j], B[i ^ j])
              for i in (1, 2, 4, 8, 16, 32, 64, 128) for j in LABELS), 'Bilinearity')
    check(len(np.unique(B, axis=0)) == 256, 'Degenerate polar form')
    p = np.stack([frames[i][0] for i in FRAMES])
    w = np.stack([frames[i][1] for i in FRAMES])
    r = np.stack([roots[i] for i in ROOTS])
    rp = abs(r @ r.T)
    check(np.array_equal(rp, 16*B[np.ix_(ROOTS, ROOTS)] + 32*np.eye(120)), 'Root products')
    for vectors, size in ((w, 16), (p, 8)):
        gram = abs(vectors.reshape(-1, size) @ vectors.reshape(-1, size).T)
        maxima = gram.reshape(135, size, 135, size).max((1, 3))
        expected = 32 + (-16 if size == 16 else 16)*B[np.ix_(FRAMES, FRAMES)]
        check(np.array_equal(maxima, expected + 32*np.eye(135)), 'Frame products')
    f, a = np.where((Q[:, None] == 0) & (LABELS[:, None] != 0) & (Q == 1) & (B == 0))
    check(len(f) == 7560, 'Vertex count')
    b = f ^ a
    # In each frame the 56 ordered options correspond to 28 axis pairs and two orders.
    for i, axes in zip(FRAMES, p):
        pairs = set()
        for u, v in zip(a[f == i], b[f == i]):
            x, y = roots[u], roots[v]
            active = tuple(np.flatnonzero(axes @ x))
            check(len(active) == 2 and
                  np.array_equal(abs(axes @ np.stack([x+y, x-y]).T).max(1),
                                 64*np.isin(np.arange(8), active)), 'Midpoint pair')
            pairs.add(active)
        check(len(pairs) == 28, 'Incomplete axis pairs')
    both = (B[f[:, None], f] == 0)
    blocked = ((f[:, None] == f) | (a[:, None] == a) | (b[:, None] == b) |
               (both & ((B[a[:, None], a] == 1) | (B[b[:, None], b] == 1))))
    return f, a, blocked


def seed_orbits(f, a, blocked):
    """Extend unordered seeds up to isometry, retaining all dependence relations."""
    def signature(seq):
        s = list(seq)
        h = B[f[s, None], a[s]]
        span = np.zeros(1, dtype=int)
        for v in [*f[s], *a[s]]:
            span = np.r_[span, span ^ v]
        return tuple(h[np.tril_indices(len(s), -1)]), tuple(np.flatnonzero(span == 0))

    seeds = [[0]]
    counts = []
    for length in (2, 3, 4):
        seen = set()
        new = []
        for s in seeds:
            ok = ~blocked[s].any(0) & ~B[f[s, None], f].any(0)
            for j in np.flatnonzero(ok):
                seq = s + [int(j)]
                if signature(seq) in seen:
                    continue
                new.append(seq)
                seen.update(signature(order) for order in itertools.permutations(seq))
        seeds = new
        counts.append(len(seeds))
    check(counts == [3, 11, 35], 'Unexpected seed census')
    return seeds


def transports():
    """Find one isometry from each unordered orthogonal singular pair to {1,2}."""
    # Reflection in a nonsingular vector r, x -> x + B(x,r)r.
    generators = np.where(B[ROOTS], LABELS ^ ROOTS[:, None], LABELS)
    source = (1, 2)
    result = {source: LABELS}
    queue = [source]
    for s, t in queue:
        for g in generators:
            pair = tuple(sorted((g[s], g[t])))
            if pair not in result:
                result[pair] = result[s, t][g]  # g is an involution
                queue.append(pair)
    check(len(result) == 4725, 'Pair orbit')
    return result


def stabilizer():
    """Enumerate all linear isometries preserving the unordered pair {1,2}."""
    maps = np.array([[0, 1, 2, 3], [0, 2, 1, 3]], dtype=np.uint8)
    for k in range(2, 8):
        i = 1 << k
        possible = np.flatnonzero(Q == Q[i])
        ok = B[possible[None, :], maps[:, 1, None]] == B[i, 1]
        for j in range(1, k):
            ok &= B[possible[None, :], maps[:, 1 << j, None]] == B[i, 1 << j]
        r, col = np.where(ok)
        z = possible[col].astype('u1')
        old = maps[r]
        independent = ~(old == z[:, None]).any(1)
        maps = np.column_stack([old, old ^ z[:, None]])[independent]
    check(len(maps) == 73728, 'Pair stabilizer')
    return maps


def classify(f, a, blocked, solutions):
    """Classify all 34-sets. Then compare a full plane with a second large plane."""
    lookup = np.full((256, 256), -1, dtype=int)
    lookup[f, a] = np.arange(len(f))
    trans = transports()

    def move(rows, g):
        indices = lookup[g[..., f[rows]], g[..., a[rows]]]
        check((indices >= 0).all(), 'Invalid isometry image')
        return np.sort(indices, axis=-1)

    def support(s, t):
        return (FRAMES == s) | (FRAMES == t) | ((B[FRAMES, s] & B[FRAMES, t]) != 0)

    seen = set()
    for chunk in np.array_split(solutions, 100):
        names = f[chunk]
        check((blocked[chunk[:, :, None], chunk[:, None, :]].sum((1, 2)) == 34).all(),
              'Invalid completion')
        central = B[names[:, :, None], names[:, None, :]].sum(2) == 32
        check((central.sum(1) == 2).all(), 'Missing centres')
        for row, mask in zip(chunk, central):
            s, t = sorted(f[row[mask]])
            check(np.array_equal(np.sort(f[row]), FRAMES[support(s, t)]), 'Frame set')
            seen.add(tuple(move(row[~mask], trans[s, t])))

    fixed = np.array(min(seen))
    orbit = np.unique(move(fixed, stabilizer()), axis=0)
    check(len(orbit) == 128 and seen <= set(map(tuple, orbit)), 'More than one core orbit')
    # Both planes have at least 33 operations, so each can omit at
    # most one core option. Ignore central options for a necessary test.
    b = f ^ a
    x = fixed[:, None]
    common = ((a[x] == a) | (a[x] == b) | (b[x] == a) | (b[x] == b))
    forbidden = (f[x] == f) | (common & (B[f[x], f] == 0))
    baseline = support(1, 2)
    hist = Counter()
    survivors = set()
    for (s, t), g in trans.items():
        overlap = int((baseline & support(s, t)).sum())
        if overlap > 2:
            continue
        hist[overlap] += 1
        other = move(orbit, np.argsort(g))
        conflicts = forbidden[:, other]
        # For each possible deletion from the first core, count the
        # options in the second core that would still be blocked.
        after = conflicts.sum(0)[None, :, :] - conflicts
        if ((after > 0).sum(2) <= 1).any():
            survivors.add((int(s), int(t)))
    check(hist == {0: 72, 1: 66} and survivors == {(1, 3), (2, 3)}, 'Plane overlap')
    return dict(central_pairs=len(trans), cores_per_pair=len(orbit),
                disjoint_frame_sets=hist[0], one_common_frame=hist[1],
                possible_second_pairs=sorted(map(list, survivors)))


def prove(workers):
    rot = rotation(workers)
    f, a, blocked = pair_graph()
    seeds = seed_orbits(f, a, blocked)
    count, solutions = search(blocked, seeds, workers)
    check(count == 794304 and len(solutions) == 28224, 'Clique census')
    detail = classify(f, a, blocked, solutions)
    return dict(rotation=rot, vertices=len(f), quadruple_seeds=len(seeds),
                seeded_33=count, seeded_34=len(solutions), maximum_single_plane=34,
                maximum_three_planes=99, **detail)
