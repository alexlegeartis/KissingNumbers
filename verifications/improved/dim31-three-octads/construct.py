"""Generate the three-octad witness in dimension 31 using integer coordinates."""
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if (HERE.parents[2] / "common" / "leech.py").exists():
    sys.path.insert(0, str(HERE.parents[2] / "common"))
from leech import build

ORDER = [0, 2, 4, 5, 6, 10, 11, 23, 1, 3, 7, 8, 12, 13, 15, 18, 9, 14, 16, 17, 19, 20, 21, 22]
BASIS = np.array([
    [4, 4, 0, 0, 0, 0, 0, 0],
    [4, -4, 0, 0, 0, 0, 0, 0],
    [4, 0, 4, 0, 0, 0, 0, 0],
    [4, 0, 0, 4, 0, 0, 0, 0],
    [4, 0, 0, 0, 4, 0, 0, 0],
    [4, 0, 0, 0, 0, 4, 0, 0],
    [4, 0, 0, 0, 0, 0, 4, 0],
    [2, 2, 2, 2, 2, 2, 2, 2],
], dtype=np.int16)
LABELS = np.array([
    [123, 242, 45, 76, 196, 101, 168, 16],
    [151, 58, 197, 136, 97, 76, 228, 16],
    [95, 247, 133, 108, 205, 73, 33, 16],
])


def require(ok, message):
    if not ok:
        raise ValueError(message)


def design():
    records = defaultdict(list)
    for line in (HERE / "design.txt").read_text(encoding="ascii").splitlines():
        key, *args = line.split()
        records[key].append(tuple(map(int, args)))
    require({k: len(v) for k, v in records.items()} ==
            dict(group=49, edge=57, axes=3, bases=3, colors=1), "Design structure")
    return records


def mul(a, b):
    return ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))[a][b]


def scale(x, a):
    return mul(x & 3, a) + 4 * mul(x >> 2, a)


def dot(x, y):
    return mul(x & 3, y & 3) ^ mul(x >> 2, y >> 2)


def label(x, r):
    p = x @ BASIS.T
    require(not (p % 16).any(), "Nonintegral root pairing")
    return np.bitwise_xor.reduce(((p // 16) % 2) * LABELS[r], axis=1)


def lines(x):
    a = np.unique(x, axis=0)
    return a[a[np.arange(len(a)), np.argmax(a != 0, axis=1)] > 0]


def octad(shell, r):
    v = np.roll(shell, -8*r, axis=1)
    n = (v[:, :8]**2).sum(axis=1)
    roots = lines(v[n == 128, :8] // 2)
    root = dict(zip(label(roots, r), roots))
    frames = {}
    grid = v[n == 64]
    names = label(grid[:, :8], r)
    for f in np.unique(names):
        block = grid[names == f]
        a, b = lines(block[:, :8]), lines(block[:, 8:])
        require(len(block) == 512 and len(a) == 8 and len(b) == 16, "Frame size")
        frames[f] = a, b
    require(len(root) == 120 and len(frames) == 135, "Incomplete octad")
    return frames, root


def tails():
    e = 4 * np.eye(7, dtype=np.int16)
    d = [e[i] + sign*e[j] for i, j in combinations(range(7), 2) for sign in (1, -1)]
    w = list(2*e)
    for support in combinations(range(7), 4):
        if np.bitwise_xor.reduce(np.array(support) + 1):
            continue
        for signs in product((-1, 1), repeat=3):
            w.append(np.array([1, *signs], dtype=np.int16) @ e[list(support)])
    return np.array(d), np.array(w)


def place(a, r):
    return np.roll(np.pad(a, ((0, 0), (0, 24-a.shape[1]))), 8*r, axis=1)


def signed(*parts):
    return np.vstack([np.column_stack([x*s for x, s in zip(parts, signs)])
                      for signs in product((-1, 1), repeat=len(parts))])


def generate():
    data = design()
    shell = 2 * build().astype(np.int16)[:, ORDER]
    roles = [octad(shell, r) for r in range(3)]
    d, w = tails()
    removed, added = [], []

    def exchange(r, f, u, i, j, fixed, s):
        frames, roots = roles[r]
        a = frames[f][0]
        c = np.stack((roots[u], roots[u ^ f]))
        used = a[(a @ c.T != 0).any(axis=1)]
        require(len(used) == 2, "Wrong number of endpoints")
        require(np.array_equal(c @ c.T, 32*np.eye(2)), "Root pair")
        require(d[i] @ d[j] == 0, "Tail pair")
        n = len(fixed)
        b = np.tile(place(fixed, s), (2, 1))
        old = np.repeat(place(used, r), n, axis=0)
        new = np.repeat(place(c, r), n, axis=0)
        tail = np.repeat(d[[i, j]], n, axis=0)
        removed.extend(x*old + y*b for x, y in product((-1, 1), repeat=2))
        added.extend(signed(new + y*b, tail) for y in (-1, 1))

    for r, x, z, i, j in data["group"]:
        require(dot(x, z) == 1, "Group seed")
        for y in range(16):
            if dot(x, y) >= 2:
                continue
            f = x + 16*y
            u = scale(x, 2) + 16*(scale(y, 3) ^ z)
            exchange(r, f, u, i, j, roles[r][0][f][1], (r+1) % 3)

    for s, y, h, p in data["edge"]:
        f = 16*y
        exchange((s+1) % 3, f, p, 2*h, 2*h+1, roles[s][0][f][0], s)

    colors, = data["colors"]
    require(len(colors) == 56 and len(w) == 63, "Auxiliary lines")
    for color in range(1, 9):
        basis = w[7:][np.asarray(colors) == color]
        require(np.array_equal(basis @ basis.T, 64*np.eye(7)), "Auxiliary basis")
    for s in range(3):
        axes = next(t[1:] for t in data["axes"] if t[0] == s)
        bases = next(t[1:] for t in data["bases"] if t[0] == s)
        require(len(axes) == 7 and len(bases) == 8, "Missing frame assignment")
        names = axes + tuple(bases[c-1] for c in colors)
        for y, t in zip(names, w):
            a = roles[s][0][16*y][0]
            added.append(signed(place(a, s), np.tile(t, (8, 1))))

    added.append(np.pad(signed(2*d), ((0, 0), (24, 0))))

    def keys(a):
        return np.ascontiguousarray(a, dtype=np.int16).view("V48").ravel()

    discard = keys(np.vstack(removed))
    mask = np.isin(keys(shell), discard)
    require(mask.sum() == len(discard) == 49*1024 + 57*64, "Repeated or missing endpoint")
    points = np.vstack([np.pad(shell[~mask], ((0, 0), (0, 7))), *added])
    require(points.shape == (256516, 31) and np.abs(points).max() <= 16, "Output range")
    return points.astype(np.int8)
