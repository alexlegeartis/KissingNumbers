"""Generate and check three-block K12 codes and a restricted orbit maximum."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "verifications" / "improved" / "dim36-37-ct-cell-rebuild"
POWERS = 3 ** np.arange(6)
X = np.arange(729)[:, None] // POWERS % 3
R = np.array([
    [1, 1, 0, 0, 0, 0], [1, 2, 0, 0, 0, 0], [1, 1, 2, 1, 0, 0],
    [2, 1, 1, 1, 0, 0], [2, 1, 0, 2, 1, 1], [0, 2, 1, 2, 1, 2],
])
GENERATORS = np.array([
    [[1, 1, 1, 2, 0, 0], [0, 2, 0, 1, 0, 0], [1, 1, 1, 0, 1, 0],
     [2, 0, 2, 0, 2, 1], [1, 2, 0, 1, 2, 0], [2, 2, 1, 2, 2, 0]],
    [[0, 2, 2, 1, 2, 0], [1, 1, 0, 0, 0, 2], [2, 1, 1, 1, 1, 2],
     [0, 0, 1, 2, 2, 2], [2, 2, 2, 1, 0, 0], [2, 2, 0, 2, 1, 0]],
])
SEEDS = [(1, 6, 6), (1, 113, 561), (3, 110, 223), (27, 35, 638)]
EXPECTED = [508194, 511866, 518766, 527588, 541932]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def encode(x):
    return x % 3 @ POWERS


def alphabet():
    old = run_path(str(BASE / "verify.py"))
    data = json.loads((BASE / "certificate.json").read_text())
    g, m = data["gram_12"], data["sublattice_matrix"]
    first, second = data["label_first"], data["label_second"]
    require(len(first) == len(second) == 6 and sorted(first + second) == list(range(12)),
            "basis partition")
    require(all(type(x) is int for row in g + m for x in row), "integral matrices")
    require(g == old["transpose"](g) and abs(old["determinant"](m)) == 729, "lattice")
    mul = old["multiply"]
    require(mul(mul(m, g), old["transpose"](m)) == [[3*x for x in row] for row in g],
            "similarity")
    g, m = np.array(g, dtype=np.int64), np.array(m, dtype=np.int64)

    def label(v):
        return encode(v[:, first] + v[:, second])

    require(np.all(label(m) == 0), "kernel")
    short, norms = zip(*old["enumerate_short"](g.tolist()))
    require(Counter(norms) == {4: 756, 6: 4032, 8: 20412}, "local shells")
    v, norms = np.array(short), np.array(norms)
    require(np.array_equal(((v @ g) * v).sum(axis=1), norms), "local norms")
    axial = v[norms == 4] @ m
    labels = label(v)
    weight = np.full(729, 100, dtype=np.int16)
    weight[0] = 0
    np.minimum.at(weight, labels, norms)
    groups = [[] for _ in range(729)]
    groups[0].append((0,) * 12)
    for row, i, n in zip(short, labels, norms):
        if n == weight[i]:
            groups[i].append(row)
    sizes = np.array(list(map(len, groups)))
    require(Counter(zip(weight, sizes)) == {(0, 1): 1, (4, 3): 252, (6, 18): 224, (8, 81): 252},
            "local minima and multiplicities")
    dist = weight[encode(X[:, None] - X[None, :])]
    return g, groups, sizes, axial, weight, dist


def orbit(seed, maps):
    queue = [seed]
    seen = {seed}
    for a, b, c in queue:
        for t in [(b, c, a)] + [(p[a], p[b], p[c]) for p in maps]:
            if t not in seen:
                queue.append(t)
                seen.add(t)
    return queue


def core(weight, sizes):
    r = encode(X @ R)
    maps = [encode(X @ m).tolist() for m in GENERATORS]
    for p in maps:
        require(sorted(p) == list(range(729)) and np.array_equal(weight[p], weight),
                "quotient isometry")
        require(np.array_equal(r[p], np.array(p)[r]), "commutation")
    base = [(0, 0, 0)]
    for x in np.flatnonzero((weight == 4) | (weight == 6)):
        a, b = int(r[x]), int(x)
        base.extend([(a, b, 0), (b, 0, a), (0, a, b)])
    require(len(base) == 1429 and 3*756 + sizes[base[1:]].prod(axis=1).sum() == 403704,
            "two-block population")
    parts = [orbit(seed, maps) for seed in SEEDS]
    require(list(map(len, parts)) == [270, 2160, 720, 720], "orbit sizes")
    triples = np.array([t for part in parts for t in part])
    require(np.all(weight[triples] == 4), "three-block weights")
    return np.vstack([base, triples]), triples, maps


def restricted_maximum(weight, dist, maps, triples):
    light = np.flatnonzero(weight == 4)
    pair = dist[light[:, None], encode(X[light] @ R)] == 8
    a, b = np.where(pair)
    ij, c = np.where(pair[b, :] & pair[:, a].T)
    words = light[np.column_stack((a[ij], b[ij], c))]
    require(len(words) == 729000, "candidate count")
    seen = set()
    allowed = []
    count = 0

    def compatible(t, rows):
        return np.all(dist[t, rows].sum(axis=1) >= 12)

    for t in map(tuple, words.tolist()):
        if t in seen:
            continue
        block = orbit(t, maps)
        seen.update(block)
        count += 1
        block = np.array(block)
        # Coverage by an invariant union also propagates to the entire orbit.
        require(not compatible(block[0], triples), "uncovered three-block word")
        if compatible(block[0], block[1:]):
            allowed.append(block)
    require(len(seen) == len(words) and count == 346 and len(allowed) == 24, "orbit census")
    neighbors = [{j for j in range(i) if compatible(o[0], allowed[j])}
                 for i, o in enumerate(allowed)]

    def best(ids):
        # Branch on the largest index in a nonempty compatible subset.
        return max((len(allowed[i]) + best(ids & neighbors[i]) for i in ids), default=0)

    maximum = best(set(range(len(allowed))))
    require(maximum == 3870, "restricted optimum")
    print(f"PASS  {len(words):,} candidates  {count} orbits  {len(allowed)} legal  "
          f"maximum {maximum:,} triples under the prescribed symmetries")


def check_shell(g, groups, axial, weight, dist):
    # All local shells of squared norms 4, 6, 8 occur in the minimal groups.
    light, mid, heavy = [np.flatnonzero(weight == n) for n in (4, 6, 8)]
    r = encode(X @ R)
    require(set(r[light]) == set(heavy) and set(r[mid]) == set(mid), "partner labels")
    require(all(not np.any(np.sum(group, axis=0)) for group in groups), "local centroids")

    def worst_best(left, right):
        # Fix any incoming vector. The blocker can choose its best lift.
        a = np.array([groups[i] for i in left])
        b = np.array([groups[i] for i in right])
        dots = a.reshape(-1, 12) @ g @ b.reshape(-1, 12).T
        return dots.reshape(len(a), a.shape[1], len(b), b.shape[1]).max(axis=3).min(axis=1)

    # A (6,6) pair can match one 6 exactly. The other contributes at least 2.
    # An 8 can match exactly with a nonnegative contribution elsewhere.
    require(worst_best(mid, mid).min() >= 2, "two-block coverage")
    # This proves that the quotient tests used above also exclude individual
    # incoming lifts in all three-block words, even outside the invariant class.
    for right in (light, heavy):
        bound = 4 + weight[right] - dist[np.ix_(light, right)]
        require(np.array_equal(2 * worst_best(light, right), bound), "sharp local products")

    old = run_path(str(BASE / "verify.py"))
    shell = np.array([v for v, n in old["enumerate_short"](g.tolist(), 12) if n == 12])
    maxima = np.concatenate([(v @ g @ axial.T).max(axis=1) for v in np.array_split(shell, 128)])
    require(Counter(maxima) == {9: 139104, 12: 756}, "axial coverage")
    total = 3*len(shell) + 6*756*20412 + 3*4032**2 + 756**3
    print(f"PASS  All {total:,} points of the 36D K12 lattice shell covered.")


# Each row gives three signed offsets, followed by the exceptions to insert.
D_LINES = [
    ((4, 134, -692), [(0, 400, 518), (400, 0, 94)]),
    ((149, -698, 10), [(394, 479, 0), (0, 277, 394)]),
    ((-705, -53, 120), [(708, 705, 0)]),
    ((-549, 216, -400), [(692, 0, 122), (400, 0, 523)]),
    ((-577, 437, -533), []),
    ((494, 680, -1), [(0, 87, 101)]),
    ((71, 202, -571), [(0, 651, 467)]),
    ((581, -705, -243), [(0, 446, 357)]),
    ((-645, -27, 383), [(343, 645, 0)]),
    ((-557, -577, 589), [(309, 557, 0), (0, 54, 577), (124, 0, 543)]),
    ((236, -162, 270), [(708, 51, 0), (329, 0, 587)]),
    ((62, 627, 560), [(80, 436, 0), (0, 557, 99)]),
]
A_LINES = [
    D_LINES[0],
    ((8, 229, -400), [(0, 692, 412), (692, 0, 302)]),
    ((-400, 4, -1), [(703, 400, 0)]),
]


def geometry(k):
    if k == 1:
        return np.array([[4]]), np.array([[1]]), np.empty((0, 1), dtype=int)
    if k == 2:
        u = np.array([[1, 0], [0, 1], [1, -1]])
        poles = np.array([[1, 1], [1, -2], [2, -1]])
        return np.array([[4, 2], [2, 4]]), u, np.vstack([poles, -poles])
    u = np.array([[(t == j) + s * (t == i) for t in range(k)]
                  for i in range(1, k) for j in range(i) for s in (1, -1)])
    if k == 3:
        poles = np.array([[-2, -1, -1], [-1, -2, 1], [-1, 1, -2], [-1, 2, 1],
                          [1, -1, 2], [1, 2, -1], [2, -1, -1], [2, 1, 1]])
    else:
        q = np.array([[1, 1, 1, 0], [-1, 1, 0, 1], [-1, 0, 1, -1], [0, -1, 1, 1]])
        poles = np.vstack([u, -u]) @ q
    return 2 * np.eye(k, dtype=int), u, poles


def place(p, a, b):
    row = (a, b, 0)
    return row[3-p:] + row[:3-p]


def assemble(k, triples, weight, dist):
    gram, lines, poles = geometry(k)
    light = np.flatnonzero(weight == 4)
    gram_lines = lines @ gram @ lines.T
    valid = np.zeros_like(dist, dtype=bool)
    valid[np.ix_(light, light)] = dist[light[:, None], encode(X[light] @ R)] == 8
    for p in range(3):
        valid[triples[:, p], triples[:, (p+1) % 3]] = False
    layers = []
    output = []
    for i, (offsets, extra) in enumerate((A_LINES if k == 2 else D_LINES)[:len(lines)]):
        candidates = []
        for p, h in enumerate(offsets):
            y = encode(np.sign(h) * (X[light] @ R) + X[abs(h)])
            keep = valid[light, y]
            for j, layer in enumerate(layers):
                # If supports differ, the two nonshared entries already cost 8.
                for t in layer:
                    if t[(p+2) % 3] == 0:
                        gap = dist[light, t[p]] + dist[y, t[(p+1) % 3]]
                        keep &= gap >= 4 + 2 * abs(gram_lines[i, j])
            candidates.extend((p, int(a), int(b)) for a, b in zip(light[keep], y[keep]))
        # Different supports on one line conflict only at shared equal labels.
        # Remove a word involved in two such conflicts first, then break ties.
        live = set(candidates)
        for double in (True, False):
            for p, a, b in candidates:
                if (p, a, b) not in live:
                    continue
                if double and not any(t == (p+2) % 3 and d == a for t, c, d in live):
                    continue
                if any(t == (p+1) % 3 and c == b for t, c, d in live):
                    live.remove((p, a, b))
        layer = [place(*t) for t in sorted(live)] + extra
        layers.append(layer)
        for s in (-1, 1):
            output.extend(t + tuple(s * lines[i]) for t in layer)
    output.extend((0, 0, 0) + tuple(v) for v in poles)
    return gram, np.array(output)


def check(rows, gram, weight, dist, sizes):
    # The first row stands for the entire axial family in the kernel.
    body, tail = rows[:, :3], rows[:, 3:]
    require(np.all(rows[0] == 0) and np.all((0 <= body) & (body < 729)), "label range")
    tail_norms = ((tail @ gram) * tail).sum(axis=1)
    require(np.all(weight[body[1:]].sum(axis=1) + tail_norms[1:] == 12), "norm")
    for start in range(0, len(rows), 128):
        end = min(start + 128, len(rows))
        gap = tail_norms[start:end, None] + tail_norms[None, :end]
        gap -= 2 * (tail[start:end] @ gram @ tail[:end].T)
        for c in body.T:
            gap += dist[c[start:end, None], c[None, :end]]
        gap[np.arange(end - start), np.arange(start, end)] = 12
        if gap.min() < 12:
            i, j = np.argwhere(gap < 12)[0]
            raise ValueError(f"short distance between rows {start+i} and {j}")
    return int(3*756 + sizes[body[1:]].prod(axis=1).sum())


def export(path, rows, g, gram, groups, axial):
    d = 33 + rows.shape[1]
    path.mkdir(parents=True, exist_ok=True)
    if d == 36:
        with (path / "gram12.txt").open("x") as f:
            np.savetxt(f, g, fmt="%d")
    else:
        with (path / f"tail{d}.txt").open("x") as f:
            np.savetxt(f, gram, fmt="%d")
    with (path / f"ct{d}.bin").open("xb") as f:
        def write(array):
            require(np.all((-128 <= array) & (array <= 127)), "byte range")
            f.write(array.astype(np.int8).tobytes())

        for p in range(3):
            block = np.zeros((len(axial), d), dtype=int)
            block[:, 12*p:12*p+12] = axial
            write(block)
        for a, b, c, *tail in rows[1:]:
            stock = list(product(groups[a], groups[b], groups[c]))
            block = np.empty((len(stock), d), dtype=int)
            block[:, :36] = np.array(stock).reshape(-1, 36)
            block[:, 36:] = tail
            write(block)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="directory for signed bytes and Gram matrices")
    parser.add_argument("--saturation", action="store_true", help="also check the 36D shell")
    parser.add_argument("--maximum", action="store_true", help="also prove the orbit maximum")
    args = parser.parse_args()
    require(__debug__, "use Python without -O for the exact lattice enumeration")
    g, groups, sizes, axial, weight, dist = alphabet()
    base, triples, maps = core(weight, sizes)
    if args.maximum or args.saturation:
        restricted_maximum(weight, dist, maps, triples)
    if args.saturation:
        check_shell(g, groups, axial, weight, dist)
    for k, expected in enumerate(EXPECTED):
        gram = np.empty((0, 0), dtype=int)
        rows = base
        if k:
            gram, extra = assemble(k, triples, weight, dist)
            rows = np.vstack([np.pad(base, ((0, 0), (0, k))), extra])
        n = check(rows, gram, weight, dist, sizes)
        require(n == expected, f"{36+k}D population {n}")
        print(f"PASS  {36+k}D  K12  {n:,} points  {len(rows):,} rows  norm^2 12  dot <= 6")
        if args.export:
            export(args.export, rows, g, gram, groups, axial)


if __name__ == "__main__":
    main()
