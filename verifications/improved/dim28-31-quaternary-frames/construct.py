"""Reconstruct the signed orbits from the Golay code and a small design."""
import argparse
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "common"))
from leech import build

I = [0, 2, 4, 5, 6, 10, 11, 23]
J = sorted(set(range(24)) - set(I))
# Coordinates of the binary quadratic space, in the dual of an E8 basis.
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
LABELS = np.array([255, 103, 210, 196, 76, 30, 138, 1])


def require(test, message):
    if not test:
        raise ValueError(message)


def label(x):
    products = x @ BASIS.T
    require(not (products % 16).any(), "Nonintegral E8 pairing")
    return np.bitwise_xor.reduce(((products // 16) % 2) * LABELS, axis=-1)


def multiply(a, b):
    """GF(4) in the basis (1, omega), with omega^2 = omega + 1."""
    return ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))[a][b]


def scale(x, a):
    return multiply(x & 3, a) + 4 * multiply(x >> 2, a)


def dot(x, y):
    return multiply(x & 3, y & 3) ^ multiply(x >> 2, y >> 2)


def assignments(design):
    """One row of families prescribes eight simultaneous replacements."""
    rows = []
    for entry in design["families"]:
        x, z = map(int, entry[:2])
        require(0 < x < 16 and 0 <= z < 16 and dot(x, z) == 1, "GF(4) seed")
        for y in range(16):
            if dot(x, y) >> 1:  # trace to GF(2)
                continue
            f = x + 16 * y
            c = scale(x, 2) + 16 * (scale(y, 3) ^ z)
            rows.extend([[f, c, *entry[2:10]], [f, c ^ f, *entry[10:]]])
    for entry in design["singles"]:
        f, c = entry[:2]
        require(f != 0 and f % 16 == 0, "Residual frame")
        rows.extend([[f, c, *entry[2:10]], [f, c ^ f, *entry[10:]]])
    return np.array(rows, dtype=np.int16)


def lines(x):
    a = np.unique(x, axis=0)
    return a[a[np.arange(len(a)), np.argmax(a != 0, axis=1)] > 0]


def norm2(x):
    return (x * x).sum(axis=-1)


def sorted_rows(a):
    return a[np.lexsort(a.T[::-1])]


@lru_cache(maxsize=1)
def geometry():
    shell = 2 * build().astype(np.int16)[:, I + J]
    size = norm2(shell[:, :8])
    roots = lines(shell[size == 128, :8] // 2)
    root = dict(zip(label(roots), roots))
    frames = {}
    grid = shell[size == 64]
    names = label(grid[:, :8])
    for f in np.unique(names):
        block = grid[names == f]
        a, b = lines(block[:, :8]), lines(block[:, 8:])
        require(len(block) == 512 and len(a) == 8 and len(b) == 16, "Frame size")
        for basis in (a, b):
            require(np.array_equal(basis @ basis.T, 64 * np.eye(len(basis))), "Frame")
        frames[f] = (a, b)
    require(len(root) == 120 and len(frames) == 135, "Quadratic space")
    require(set(frames) | set(root) == set(range(1, 256)), "Overlapping labels")
    return shell, root, frames


def signed(*parts):
    """Expand independent signs on the nonzero blocks of each row."""
    options = [(1, -1) if p.any() else (1,) for p in parts]
    return np.vstack([np.column_stack([p * sign for p, sign in zip(parts, signs)])
                      for signs in product(*options)])


def without(shell, removed):
    # Some endpoints pay for several new rows. Omit each endpoint once.
    def key(a):
        return np.ascontiguousarray(a, dtype=np.int16).view("V48").ravel()
    if not removed:
        return shell
    keys = np.unique(key(np.vstack(removed)))
    mask = np.isin(key(shell), keys)
    require(mask.sum() == len(keys), "Deleted endpoint outside the Leech shell")
    return shell[~mask]


def axial(design, shell, frames):
    removed = []
    radical = []
    for axis in design["rotation"]:
        _, b = frames[label(axis)]
        a = np.tile(axis, (16, 1))
        require(not (a % 2).any(), "Half axis")
        removed.append(signed(a, b))
        radical.append(signed(a // 2, b, np.full((16, 1), 4)))
    poles = np.zeros((2, 25), dtype=np.int16)
    poles[:, -1] = [8, -8]
    regular = np.pad(without(shell, removed), ((0, 0), (0, 1)))
    return regular, np.vstack(radical + [poles])


def reconstruct(dimension, design_path):
    shell, root, frames = geometry()
    with np.load(design_path, allow_pickle=False) as archive:
        design = {k: archive[k].astype(np.int16) for k in archive.files}
    if dimension == 25:
        x, y = axial(design, shell, frames)
        return sorted_rows(x).astype(np.int8), sorted_rows(y).astype(np.int8)
    removed, added, radical = [], [], []
    assignment = assignments(design)
    for f in np.unique(assignment[:, 0]):
        a, b = frames[f]
        rows = assignment[assignment[:, 0] == f]
        c = np.stack([root[j] for j in rows[:, 1]])
        tails = rows[:, 2:]
        target = 32 * np.eye(len(c))
        require(np.array_equal(c @ c.T, target), "Root axes")
        require(np.array_equal(tails @ tails.T, target), "Tail axes")
        used = (a @ c.T != 0).any(axis=1)
        require(used.sum() == len(c), "Incorrect number of axes replaced")
        removed.append(signed(np.repeat(a[used], 16, axis=0), np.tile(b, (len(c), 1))))
        added.append(signed(np.repeat(c, 16, axis=0), np.tile(b, (len(c), 1)),
                            np.repeat(tails, 16, axis=0)))
    for f, *tail in design["octad"]:
        a, _ = frames[f]
        added.append(signed(np.pad(a, ((0, 0), (0, 16))), np.tile(tail, (8, 1))))
    for f, *tail in design["complement"]:
        _, b = frames[f]
        bank = radical if dimension == 31 else added
        bank.append(signed(np.pad(b, ((0, 0), (8, 0))), np.tile(tail, (16, 1))))
    for pair in design["reverse"]:
        a, b, t = np.split(pair, [8, 24], axis=1)
        require(np.array_equal(a[0], a[1]), "Unshared reverse axis")
        removed.append(signed(a, np.stack([b[0]+b[1], b[0]-b[1]])))
        added.append(signed(a, b, t))
    if len(design["caps"]):
        p, q, t = np.split(design["caps"], [24, 48], axis=1)
        removed.append(signed(2 * np.vstack([p, q])))
        added.append(signed(p + q, t))
    if len(design["mixed"]):
        added.append(signed(*np.split(design["mixed"], [8, 24], axis=1)))
    added.append(signed(np.pad(2 * design["poles"], ((0, 0), (24, 0)))))
    added.append(np.pad(without(shell, removed), ((0, 0), (0, 8))))

    def pack(rows):
        if not rows:
            return np.empty((0, dimension), dtype=np.int8)
        x = np.vstack(rows)
        if dimension == 31:
            require(np.array_equal(x[:, 30], -x[:, 31]), "Outside E7 hyperplane")
        else:
            require(not x[:, dimension:].any(), "Truncated nonzero coordinate")
        require(abs(x).max() <= 16, "Coordinate range")
        return sorted_rows(x[:, :dimension]).astype(np.int8)

    return pack(added), pack(radical)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int, choices=range(25, 32))
    parser.add_argument("output", type=Path)
    parser.add_argument("--design", type=Path)
    args = parser.parse_args()
    d = args.dimension
    x, y = reconstruct(d, args.design or HERE / "data" / f"design{d}.npz")
    np.savez_compressed(args.output, points=x, extra=y)
    print(d, len(x) + len(y))
