"""Rebuild the changed layers, with coordinates of squared norm 128."""
from pathlib import Path
from functools import lru_cache
import numpy as np
from geometry import B, I, J, Q, ids, domain, geometry, label, require
from rigidity import catalog

HERE = Path(__file__).resolve().parent
CHAINS = {
    (248, 145): (19, 107, 251),
    (145, 105): (18, 104, 251),
    (105, 145): (18, 107, 251),
    (144, 250): (18, 146, 251),
    (250, 106): (18, 107, 147),
    (106, 144): (18, 104, 249),
}


@lru_cache(None)
def bank(h, k):
    tags, codes = catalog()
    perm = ids.copy()
    for r in CHAINS[h, k]:
        perm ^= r * B[r, perm]
    require(perm[16] == h and perm[1] == k and np.array_equal(Q[perm], Q)
            and (perm[ids[:, None] ^ ids] == (perm[:, None] ^ perm)).all(), "Transport")
    y = np.where(B[codes, 1] == 0, codes, codes ^ tags)
    idx = np.argsort(perm[tags])
    u = perm[tags][idx]
    require(np.array_equal(u, domain(h, k)), "Transported frames")
    v = perm[y][:, idx]
    return u, np.stack([v, v ^ u], axis=1)


def layers(d):
    z = np.load(HERE / f"background{d}.npz")
    base = z["base"].astype(np.int16)
    groups = []
    for h, k, *t in z["plane"]:
        u, y = bank(h, k)
        groups.append((u, y, np.array(t, dtype=np.int16).reshape(2, d-24)))
    return base, groups, z["prior"], z["moving"] if d == 26 else None


def compatible(one, two):
    f, p, left = one
    g, q, right = two
    # Maximal products over the 32 sites and over independent signs.
    u = 32 - 16 * B[np.ix_(f, g)] + 32 * (f[:, None] == g)
    ans = np.ones((len(p), len(q)), dtype=bool)
    for i, t in enumerate(left):
        for j, s in enumerate(right):
            x = p[:, i, None, :, None]
            y = q[None, :, j, None, :]
            dot = 16 * B[x, y] + 32 * (x == y)
            ans &= (dot + u + abs(t @ s) <= 64).all((2, 3))
    return ans


def main_rows(d, u, v, tails):
    _, _, W, V = geometry()
    out = []
    for t, p in zip(tails, v):
        m = np.zeros((len(u), 32, 2, 2, d), dtype=np.int16)
        m[:, :, :, :, J] = W[u][:, :, None, None, :]
        m[:, :, :, :, I] = V[p][:, None, None, None, :] * np.array([1, -1])[None, None, :, None, None]
        m[:, :, :, :, 24:] = t * np.array([1, -1])[:, None]
        out.append(m.reshape(-1, d))
    return np.vstack(out)


def selected(d, choices):
    base, groups, prior, moving = layers(d)
    require(len(choices) == len(groups), "Parameters")
    return base, [(u, v[i], t) for (u, v, t), i in zip(groups, choices)], (
        moving[choices[0]] if moving is not None else np.empty((0, d), dtype=np.int32))


def changed(d, parts, whole=False):
    shell, _, _, V = geometry()
    tags = np.unique(np.concatenate([f for f, v, t in parts]))
    frames = np.full(len(shell), -1)
    grid = (shell[:, I] ** 2).sum(1) == 64
    frames[grid] = label(shell[grid][:, I])
    gone = np.zeros(len(shell), bool)
    lifts = []
    for f, v, t in parts:
        require((v[0] ^ v[1] == f).all(), "Flag")
        require((t @ t.T == 32 * np.eye(2)).all(), "Tail")
        use = np.isin(frames, f)
        u = np.searchsorted(f, frames[use])
        x = V[v[0, u]]
        d0 = abs((shell[use][:, I] * x).sum(1))
        require(np.isin(d0, [0, 32]).all(), "Owners")
        hit = d0 == 32
        require(hit.sum() == 128 * len(f) and not (gone[use] & hit).any(), "Owner count")
        gone[use] |= hit
        lifts.append(main_rows(d, f, v, t))
    keep = ~gone if whole else ~gone & np.isin(frames, tags)
    return np.vstack(lifts + [np.pad(shell[keep], ((0, 0), (0, d - 24)))])


def key(x):
    v = np.ascontiguousarray(x, dtype=np.int16)
    return v.view(f"V{v.shape[1]*2}").ravel()


def make(d, choices):
    base, parts, rays = selected(d, choices)
    fixed = np.vstack([base, changed(d, parts)])
    require((abs(fixed) <= 11).all(), "Coordinate bounds")
    return fixed.astype(np.int8), rays


def extra_parts(d):
    if d == 28:
        _, groups, _, _ = layers(d)
        choices = [41, 45, 4, 19, 9, 30]
        extra = [(106, 22), (106, 27), (144, 33), (250, 55), (144, 38), (250, 61)]
        out = []
        for (f, y, t), i, (g, a) in zip(groups, choices, extra):
            names = np.r_[f, g]
            line = np.r_[y[i, 0], a]
            perm = np.argsort(names)
            out.append((names[perm], np.stack([line, line ^ names])[:, perm], t))
        return out
    z = np.loadtxt(HERE / ("extended26.txt" if d == 26 else "extended27.txt"), dtype=int)
    parts = []
    for i, g in enumerate(np.split(z, 1 if d == 26 else 3)):
        f, p = g[np.argsort(g[:, 0])].T
        a, b = (i + 1) % 3, (i + 2) % 3
        if d == 26:
            a, b = 0, 1
        t = np.zeros((2, d - 24), dtype=np.int16)
        t[:, a] = 4
        t[:, b] = [4, -4]
        parts.append((f, np.stack([p, p ^ f]), t))
    return parts


def extension(d):
    return changed(d, extra_parts(d), whole=True)
