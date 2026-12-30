"""Reconstruct the two 36D configurations and prepare a finite upper-bound check."""

import sys
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
X = np.array(
    [
        [(k == j) + s * (k == i) for k in range(4)]
        for i in range(1, 4)
        for j in range(i)
        for s in (1, -1)
    ],
    dtype=int,
)


def check_rays(R, F):
    # All lines of squared norm 8 or 16 in 2 E8.
    found = set()

    def visit(a, m):
        if len(a) == 8:
            if m in (8, 0) and sum(a) % 4 == 0 and a < tuple(-x for x in a):
                found.add(a)
            return
        for x in range(-4, 5):
            if x * x <= m and (not a or (x - a[0]) % 2 == 0):
                visit(a + (x,), m - x * x)

    visit((), 16)
    assert R.shape == (1201, 8) and not R[0].any()
    assert len(found) == 1200 and found == {min(tuple(x), tuple(-x)) for x in R[1:]}
    M = abs(R @ R.T)
    assert (M.diagonal()[1:121] == 8).all() and (M.diagonal()[121:] == 16).all()
    assert F.shape == (15, 8) and F.min() >= 121 and F.max() <= 1200
    assert all(np.array_equal(M[f][:, f], 16 * np.eye(8)) for f in F)
    assert M[1:121, 1:121][~np.eye(120, dtype=bool)].max() == 4
    assert M[1:121].max() == 8
    return M


def patterns():
    """Enumerate simultaneous equalities exactly. Solve via integer adjugates."""
    rhs = 2 * np.array(list(product(range(-2, 3), repeat=4)), dtype=int)
    verts = set()
    perms = list(permutations(range(4)))
    signs = np.array(
        [(-1) ** sum(p[i] > p[j] for i, j in combinations(range(4), 2)) for p in perms]
    )
    for ii in combinations(range(12), 4):
        a = X[list(ii)]
        # Entry adj[j,i] is the derivative of det(a) by a[i,j].
        det = 0
        adj = np.zeros((4, 4), int)
        for p, s in zip(perms, signs):
            x, y, z, t = (a[k, p[k]] for k in range(4))
            det += s * x * y * z * t
            for i, w in enumerate((y * z * t, x * z * t, x * y * t, x * y * z)):
                adj[p[i], i] += s * w
        if not det:
            continue
        pos = rhs @ adj.T
        assert (pos % det == 0).all()
        pos //= det
        assert np.array_equal(pos @ a.T, rhs)
        verts.update(
            map(tuple, pos[(abs(pos @ X.T).max(1) <= 4) & ((pos * pos).sum(1) >= 8)])
        )
    z = abs(np.array(sorted(verts)) @ X.T)
    pat = np.unique((z + 1) // 2, axis=0)
    out = np.array([r for r in pat if not np.any((r >= pat).all(1) & (r > pat).any(1))])
    assert len(verts) == 288 and out.shape == (72, 12)
    return out


def expand(R, F, T, Q, Y, UM):
    def terms(labels, tail=None):
        labels = np.array(labels, dtype=int)
        n = len(labels)
        mask = labels != 0
        b = int(mask[0].sum())
        assert (mask.sum(1) == b).all()
        width = b + int(tail is not None)
        v = np.zeros((n, 36), dtype=np.int8)
        v[:, :32] = R[labels].reshape(n, 32)
        if tail is not None:
            v[:, 32:] = tail
        for s in product((-1, 1), repeat=width):
            z = np.zeros((n, 4), dtype=np.int8)
            z[mask] = np.tile(s[:b], n)
            yield v * np.column_stack(
                (np.repeat(z, 8, 1), np.full((n, 4), s[-1], np.int8))
            )

    def pair(i, a, j, b):
        w = [0] * 4
        w[i] = a
        w[j] = b
        return w

    axial = np.zeros((4, 2, 120, 36), np.int8)
    for i in range(4):
        axial[i, :, :, 8 * i : 8 * i + 8] = np.array([2 * R[1:121], -2 * R[1:121]])
    yield axial.reshape(-1, 36)
    yield from terms(
        [
            pair(i, a, j, b)
            for i, j in combinations(range(4), 2)
            for f in F
            for a, b in product(f, repeat=2)
        ]
    )
    yield from terms(T)
    yield from terms(Q)
    yield from terms(Y, 2 * X[UM])
    frames = [4 * np.eye(4, dtype=int)] + [
        np.array(
            [
                v
                for v in product((-2, 2), repeat=4)
                if v[0] == 2 and v.count(-2) % 2 == k
            ]
        )
        for k in (0, 1)
    ]
    for f, t in zip(F, frames):
        # The four columns of blocks may carry any one of the chosen eight lines.
        labels = [pair(i, a, (i + 1) % 4, 0) for i in range(4) for a in f for _ in t]
        yield from terms(labels, np.tile(t, (32, 1)))
    yield from terms([[0] * 4] * 12, 4 * X)


def canon(p):
    return np.sort(np.ascontiguousarray(p).view("V36").ravel())


def verify(name, tmp):
    best = name == "best"
    with np.load(HERE / (name + ".npz"), allow_pickle=False) as data:
        R, F, T, Q, Y, UM = [
            data[k].astype(int) for k in ("R", "F", "T", "Q", "Y", "UM")
        ]
        if best:
            ft, fy = data["fixedT"], data["fixedY"]
    M = check_rays(R, F)
    assert (len(T), len(Q), len(Y)) == (
        (44128, 2971, 7600) if best else (44160, 2960, 7584)
    )
    assert T.shape == (len(T), 4) and T.min() == 0 and T.max() <= 1200
    assert ((T > 120).sum(1) == 1).all() and ((T == 0).sum(1) == 1).all()
    assert Q.shape == (len(Q), 4) and Q.min() == 1 and Q.max() == 120
    assert (
        Y.shape == (len(Y), 4)
        and Y.min() == 0
        and Y.max() == 120
        and ((Y == 0).sum(1) == 1).all()
    )
    assert UM.shape == (len(Y),) and 0 <= UM.min() <= UM.max() < 12
    pts = np.vstack(list(expand(R, F, T, Q, Y, UM)))
    n = 547720 if best else 547544
    assert pts.dtype == np.int8 and pts.shape == (n, 36)
    assert ((pts.astype(int) ** 2).sum(1) == 32).all()
    print(name, n, "points. Products T, Q, Y", len(T), len(Q), len(Y))
    print("Y by line", np.bincount(UM).tolist())
    out = tmp / ("d36.bin" if best else "d36-whole.bin")
    if best:
        assert np.array_equal(canon(pts), canon(np.fromfile(out, np.int8)))
    else:
        pts.tofile(out)
        return
    assert len(set(ft)) == len(ft) == 5496 and 0 <= ft.min() <= ft.max() < len(T)
    assert len(set(fy)) == len(fy) == 2595 and 0 <= fy.min() <= fy.max() < len(Y)
    hit = Counter((0, w[0], w[2]) if w[0] and w[2] else (1, w[1], w[3]) for w in Y)
    assert len(hit) == 1900 and set(hit.values()) == {4}
    anchor_count = 24000 + 24 + 16 * len(Q) + 8 * len(ft) + 16 * len(fy)
    print("Fixed", anchor_count, "replaceable", n - anchor_count)
    assert anchor_count == 157048
    with (tmp / "tables.bin").open("wb") as f:
        for a in (M, M[:, F].max(2), patterns()):
            a.astype(np.uint8).tofile(f)
        for a in (T, Q, Y, UM, ft, fy):
            a.astype(np.int32).tofile(f)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for s in ("best", "whole"):
        verify(s, Path(sys.argv[1]))
