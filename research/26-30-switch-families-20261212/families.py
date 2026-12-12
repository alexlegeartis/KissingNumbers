"""Exact exchanges, isometry certificates and contact counts on pinned inputs."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "26-30-midpoint-obstruction-20261212"))
import verify as midpoint

SIZES = {26: 201236, 27: 210108, 29: 232392, 30: 249300}


def load(d, folder):
    x, rays = midpoint.load(d, folder)
    r = np.asarray(rays, dtype=np.int64).reshape(-1, d)
    assert len(x) + len(r) == SIZES[d]
    assert np.all(np.abs(x.astype(np.int64)) <= 11)
    assert np.all(np.abs(r) < 10**15)  # Integral point times a ray fits int64.
    # An integral replacement cannot coincide with a normalized general ray.
    for row in r.tolist():
        m = 128*sum(a*a for a in row)
        assert isqrt(m)**2 != m
    return x, r


def exchange(d, name):
    with np.load(HERE / "data" / f"{name}{d}.npz", allow_pickle=False) as data:
        add, drop = data["add"], data["drop"]
        ends = data["offsets"] if name == "family" else np.array([0, 0, len(add)])
    assert add.dtype == np.int16 and drop.dtype == np.int32
    assert add.shape == (len(drop), d) and drop.ndim == 1
    assert np.all((add.astype(np.int64)**2).sum(1) == 128)
    assert np.all((drop >= 0) & (drop < SIZES[d]))
    assert len(np.unique(drop)) == len(drop)
    assert ends.ndim == 1 and ends.dtype.kind == "i" and len(ends) >= 3
    assert ends[0] == 0 <= ends[1] and np.all(np.diff(ends[1:]) > 0)
    assert ends[-1] == len(add)
    return add, drop, ends


def parts(x, rays, trade):
    """The first interval is mandatory. Each later interval is one binary choice."""
    add, drop, ends = trade
    fixed = np.ones(len(x) + len(rays), dtype=bool)
    fixed[drop] = False
    common = np.vstack([x[fixed[:len(x)]], add[:ends[1]]])
    guards = rays[fixed[len(x):]]
    blocks = []
    for lo, hi in zip(ends[1:-1], ends[2:]):
        p = drop[lo:hi]
        old = x[p[p < len(x)]], rays[p[p >= len(x)] - len(x)]
        blocks.append((old, (add[lo:hi], rays[:0])))
    return (common, guards), blocks


def assemble(common, blocks, mask):
    if not 0 <= mask < 1 << len(blocks):
        raise ValueError("Mask outside this family")
    selected = [common] + [pair[(mask >> i) & 1] for i, pair in enumerate(blocks)]
    return tuple(np.vstack(group) for group in zip(*selected))


def products(x, y, same=False, cuda=False):
    """Check all indicated pairs. Return the number of unordered contacts."""
    if cuda:
        import cupy as xp
    else:
        xp = np
    # Unit of work is an integer dot product. Cauchy bounds the absolute
    # sum by 128, so these binary32 products and sums are exact.
    a = xp.asarray(x, dtype=xp.float32)
    b = a if same else xp.asarray(y, dtype=xp.float32)
    hits = 0
    size = 1024 if cuda else 128
    for i in range(0, len(a), size):
        stop = min(i + size, len(a))
        if same:
            self_gram = xp.triu(a[i:stop] @ b[i:stop].T, k=1)
            assert int(self_gram.max()) <= 64
            hits += int((self_gram == 64).sum())
        if same and stop == len(b):
            continue
        g = a[i:stop] @ b[stop if same else 0:].T
        assert int(g.max()) <= 64
        hits += int((g == 64).sum())
    return hits


def guard_check(x, rays):
    """All pairs involving a general ray must be strictly below contact."""
    if not len(rays):
        return
    z = rays.astype(object)
    g = z @ z.T
    lengths = [int(g[i, i]) for i in range(len(z))]
    for i, u in enumerate(lengths):
        assert u > 0
        for j in range(i):
            p = int(g[i, j])
            assert p <= 0 or 4*p*p < u*lengths[j]
    bounds = np.array([isqrt(32*u - 1) for u in lengths], dtype=np.int64)
    for i in range(0, len(x), 1024):
        assert np.all(x[i:i+1024].astype(np.int64) @ rays.T <= bounds)


def spanning(rows, d):
    """A nonzero minor modulo 1009 supplies a lower bound over the reals."""
    basis = {}
    for row in rows:
        v = row.astype(np.int64) % 1009
        for j in range(d):
            if not v[j]:
                continue
            if j in basis:
                v = (v - v[j] * basis[j]) % 1009
            else:
                basis[j] = v * pow(int(v[j]), -1, 1009) % 1009
                break
        if len(basis) == d:
            return True
    return False


def ray_anchors(rays, fixed):
    """Identify fixed directions by intersecting unique unordered pairs."""
    g = rays.astype(object) @ rays.astype(object).T
    norms = list(map(int, np.diag(g)))
    score = {}
    for i, u in enumerate(norms):
        for j in range(i):
            if g[i, j]:
                score[i, j] = Fraction(int(g[i, j])**2, u*norms[j])
    freq = Counter(score.values())
    live = set(map(tuple, fixed.tolist()))
    degree = Counter()
    for (i, j), value in score.items():
        if freq[value] != 1 or tuple(rays[i]) not in live or tuple(rays[j]) not in live:
            continue
        # A match with an integral-integral or integral-ray pair would make
        # the product of the two squared norm products a perfect square.
        m = norms[i] * norms[j]
        if isqrt(m)**2 == m or any(isqrt(m*128*n)**2 == m*128*n for n in norms):
            continue
        degree[i] += 1
        degree[j] += 1
        if degree[i] == 2 or degree[j] == 2:
            ids = [k for k, count in degree.items() if count >= 2]
            if spanning(rays[ids], 26):
                return len(ids)
    raise AssertionError("Insufficient uniquely marked rays")


def integral_anchors(d, common, blocks):
    """Recover an invariant set and individualize a spanning subset by Gram data."""
    x = common[0]
    movable = np.vstack([side[0] for pair in blocks for side in pair])
    if d == 27:
        for pair in blocks:
            for rows, _ in pair:
                assert np.isin(midpoint.keys(rows), midpoint.keys(-rows)).all()
    unpaired = x[~np.isin(midpoint.keys(x), midpoint.keys(-x))]
    if d == 27:
        assert not np.isin(midpoint.keys(-unpaired), midpoint.keys(movable)).any()
        markers = unpaired
    else:
        # Only unpaired points can have a product of -80 in a valid code.
        for start in range(0, len(movable), 128):
            assert not np.any(movable[start:start+128].astype('f') @ x.astype('f').T == -80)
        for i, pair in enumerate(blocks):
            for choice in pair:
                a = choice[0]
                assert not np.any(a @ a.T == -80)
                for other in blocks[:i]:
                    for b, _ in other:
                        assert not np.any(a @ b.T == -80)
        markers = unpaired[(unpaired @ unpaired.T == -80).any(1)]
    gram = markers.astype(np.int32) @ markers.astype(np.int32).T
    color = np.zeros(len(markers), dtype=np.int32)
    while True:
        profile = np.sort(gram + 1024*color[None, :], axis=1)
        _, nxt, counts = np.unique(np.column_stack([color, profile]), axis=0,
                                   return_inverse=True, return_counts=True)
        nxt = nxt.ravel()
        unique = markers[counts[nxt] == 1]
        if spanning(unique, d):
            return len(unique)
        assert nxt.max() > color.max()
        color = nxt.astype(np.int32)


def validate(x, rays, trade):
    """The source is valid. Test every new pair that can coexist in any choice."""
    add, drop, ends = trade
    fixed = np.ones(len(x) + len(rays), dtype=bool)
    fixed[drop] = False
    unchanged = x[fixed[:len(x)]]
    guards = rays[fixed[len(x):]]
    new_hits = products(add, unchanged) + products(add, add, same=True)
    guard_check(add, guards)
    # The all-new code and the pinned code together leave only the mixed pairs.
    owner = np.repeat(np.arange(len(ends)-1), np.diff(ends))
    old_int = (drop < len(x)) & (owner != 0)
    q = add @ x[drop[old_int]].T
    cross = owner[:, None] != owner[old_int][None, :]
    assert np.all(q[cross] <= 64)
    for j in np.flatnonzero((drop >= len(x)) & (owner != 0)):
        guard_check(add[owner != owner[j]], rays[[drop[j]-len(x)]])
    for k in range(1, len(ends)-1):
        ids = owner == k
        orig = drop[ids & (drop < len(x))]
        assert not np.isin(midpoint.keys(add[ids]), midpoint.keys(x[orig])).all()
    old = x[drop[drop < len(x)]]
    old_hits = products(old, unchanged) + products(old, old, same=True)
    return int(new_hits - old_hits)


def check(d, folder, full=False, cuda=False, export=None, mask="0"):
    x, r = load(d, folder)
    trade = exchange(d, "family")
    common, blocks = parts(x, r, trade)
    delta = validate(x, r, trade)
    anchors = ray_anchors(r, common[1]) if d == 26 else integral_anchors(d, common, blocks)
    best = exchange(d, "contacts")
    change = validate(x, r, best)
    assert change < 0
    info = dict(dimension=d, points=SIZES[d], switches=len(blocks), anchors=anchors,
                mandatory=int(trade[2][1]), optional=int(len(trade[0])-trade[2][1]),
                all_on_contact_delta=delta, separate_changes=len(best[0]),
                separate_contact_delta=change)
    if full:
        guard_check(x, r)
        total = products(x, x, same=True, cuda=cuda)
        info.update(source_contacts=total, separate_contacts=total+change)
    if export:
        if mask == "contacts":
            a, b = parts(x, r, best)
            rows, rays = assemble(a, b, 1)
        else:
            rows, rays = assemble(common, blocks, int(mask, 0))
        assert len(rows) + len(rays) == SIZES[d]
        if d == 26:
            np.savez_compressed(export, fixed_integer=rows, integer_rays=rays)
        else:
            assert not len(rays)
            np.savez_compressed(export, points=rows)
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int, choices=tuple(SIZES))
    parser.add_argument("--data", type=Path, default=Path("."))
    parser.add_argument("--full", action="store_true", help="Recheck the source too")
    parser.add_argument("--cuda", action="store_true", help="Run the source Gram scan on CUDA")
    parser.add_argument("--export", type=Path)
    parser.add_argument("--mask", default="0")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use a Python interpreter with assertions enabled")
    if args.export and len(args.dimensions) != 1:
        parser.error("--export needs exactly one dimension")
    print(json.dumps([check(d, args.data, args.full, args.cuda, args.export, args.mask)
                      for d in args.dimensions or SIZES], indent=2))
