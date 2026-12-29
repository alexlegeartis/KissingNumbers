from functools import lru_cache
import numpy as np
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


I, J = np.array(I), np.array(J)
ids = np.arange(256)
Q = np.array([dot(i % 16, i // 16) >> 1 for i in ids])
B = Q[:, None] ^ Q ^ Q[ids[:, None] ^ ids]
singular = ids[(Q == 0) & (ids != 0)]
roots = ids[Q == 1]


def domain(h, k):
    return singular[(B[singular, h] == 0) & (B[singular, k] == 1)]


def signed_axes(rows):
    x = np.unique(rows, axis=0)
    return x[x[np.arange(len(x)), np.argmax(abs(x), axis=1)] > 0]


def check_space():
    require(len(roots) == 120 and len(singular) == 135, "Quadratic form")
    for j in 1 << np.arange(8):
        require((B[ids ^ j] == (B ^ B[j])).all(), "Bilinearity")
    require((B[1:].max(1) == 1).all(), "Nondegenerate form")


@lru_cache(None)
def geometry():
    check_space()
    shell = 2 * build().astype(np.int16)
    n = (shell[:, I] ** 2).sum(1)
    r = signed_axes(shell[n == 128][:, I] // 2)
    require(np.array_equal(np.sort(label(r)), roots), "Root labels")
    V = np.zeros((256, 8), dtype=np.int16)
    V[label(r)] = r
    gram = 16 * B[np.ix_(roots, roots)] + 32 * np.eye(120)
    require((abs(V[roots] @ V[roots].T) == gram).all(), "Root products")
    W = np.zeros((256, 32, 16), dtype=np.int16)
    U = np.zeros((256, 8, 8), dtype=np.int16)
    grid = shell[n == 64]
    names = label(grid[:, I])
    require(np.array_equal(np.unique(names), singular), "All frames")
    for f in singular:
        rows = grid[names == f]
        u = signed_axes(rows[:, I])
        w = signed_axes(rows[:, J])
        require(len(rows) == 512 and len(u) == 8 and len(w) == 16, "Cartesian grid")
        for basis in [u, w]:
            require((basis @ basis.T == 64 * np.eye(len(basis))).all(), "Frame")
        W[f] = np.vstack([w, -w])
        U[f] = u
        # A choice of two axes maps bijectively to an unordered pair of lines.
        p = roots[(B[roots, f] == 0) & (roots < (roots ^ f))]
        require(len(p) == 28 and (Q[p ^ f] == 1).all(), "Pairs")
        ends = np.stack([V[p] + V[p ^ f], V[p] - V[p ^ f]], axis=1)
        hit = (abs(ends @ u.T) == 64).any(1)
        require((hit.sum(1) == 2).all() and len(np.unique(hit, axis=0)) == 28,
                "Bijection with axis pairs")
    flat = W[singular].reshape(-1, 16)
    require(len(np.unique(flat, axis=0)) == 4320, "Distinct sites")
    g = (flat @ flat.T).reshape(135, 32, 135, 32)
    upper = 32 - 16 * B[np.ix_(singular, singular)] + 32 * np.eye(135)
    require((g.max(axis=3) == upper[:, None, :]).all(), "Every site meets every frame")
    return shell, U, W, V
