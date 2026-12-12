"""Look for a new point projecting anywhere on a Leech contact segment."""
import argparse
import ctypes
from itertools import combinations_with_replacement, product
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from families import SIZES, exchange, load, midpoint, parts, validate

SCALE = 2**20
ERROR = 64
keys = midpoint.keys


def rounded(rays):
    """Truncate normalized coordinates toward zero. Each error is less than one."""
    out = np.empty_like(rays, dtype=np.int64)
    for i, row in enumerate(rays.tolist()):
        n = sum(x*x for x in row)
        for j, x in enumerate(row):
            a = isqrt(128 * (SCALE*x)**2 // n)
            out[i, j] = -a if x < 0 else a
    return out


def guards_cover(u, vs, rays):
    """Try one or two rays as a separating functional on the closed half."""
    ok = np.zeros(len(vs), dtype=bool)
    near = rays[rays[:, :24] @ u > 64*SCALE + ERROR]
    for x, y in combinations_with_replacement(near, 2):
        a = x + y
        # The worst tail can subtract at most sqrt(32)*||a_tail||.
        penalty = isqrt(32*int(a[24:] @ a[24:])) + 1
        limit = 2*(64*SCALE + ERROR) + penalty
        left = int(u @ a[:24])
        if left > limit:
            ok |= left + vs @ a[:24] > 2*limit
    return ok


def halfway(u, vs, common, mobile):
    """Enumerate only switches containing a row projecting past 64 at u."""
    def relevant(rows):
        x, rays = rows
        return (x[x[:, :24] @ u > 64],
                rays[rays[:, :24] @ u > 64*SCALE + ERROR])

    base = relevant(common)
    choices = []
    for pair in mobile:
        sides = tuple(map(relevant, pair))
        if any(len(x) or len(r) for x, r in sides):
            choices.append(sides)
    for state in product(*choices):
        z, rays = (np.vstack(g) for g in zip(base, *state))
        covered = guards_cover(u, vs, rays)
        for a, b in combinations_with_replacement(z, 2):
            if np.any(a[24:] + b[24:]):
                continue
            body = a[:24] + b[:24]
            # The average is strictly over 64 at u, and at least 64
            # at the midpoint. The two tails cancel in the average.
            covered |= vs @ body + u @ body >= 256
        if not covered.all():
            raise RuntimeError(f"Open half from {u.tolist()} to {vs[~covered][0].tolist()}")


def half_segments(deleted, common, switches):
    # For 0 < s <= 1 let p = ((1+s)u+(1-s)v)/2. A paired body m
    # excludes this whole half if <m,u> > 64 and <m,u+v> >= 128.
    fixed, rays = common
    guards = rounded(rays)
    off = fixed[fixed[:, 24:].any(1)]
    opposite = off.copy()
    opposite[:, 24:] *= -1
    m = np.unique(off[np.isin(keys(opposite), keys(off)), :24], axis=0)
    mobile = [[(x, rounded(r)) for x, r in pair] for pair in switches]
    z = deleted.astype(np.float32)
    bodies = m.astype(np.float32).T
    tested = dependent = 0
    for start in range(0, len(z), 256):
        a = z[start:start+256]
        i, j = np.nonzero(a @ bodies > 64)
        edge = np.zeros((len(a), len(z)), dtype=bool)
        # Compare with every possible second endpoint, and also test u itself.
        near = a @ z.T == 64
        near[np.arange(len(a)), start+np.arange(len(a))] = True
        tested += int(near.sum()) - len(a)
        # When a common midpoint has product 96 with u, it suffices to
        # check its product with v against 32.
        if len(i):
            assert np.all(np.einsum("ij,ij->i", a[i], m[j]) == 96)
            counts = np.bincount(i, minlength=len(a))
            offsets = np.cumsum(counts)-counts
            for k in range(counts.max()):
                q = np.flatnonzero(counts > k)
                h = m[j[offsets[q]+k]].astype(np.float32)
                edge[q] |= h @ z.T >= 32
        remaining = near & ~edge
        for local in np.flatnonzero(remaining.any(1)):
            u = deleted[start+local]
            vs = deleted[remaining[local]]
            halfway(u, vs, (off, guards), mobile)
            dependent += len(vs)
    return tested, dependent


def inputs(d, folder):
    x, rays = load(d, folder)
    trade = exchange(d, "family")
    validate(x, rays, trade)
    common, switches = parts(x, rays, trade)
    shell = 2*midpoint.build().astype(np.int16)
    assert len(np.unique(keys(shell))) == 196560
    eq = common[0][~common[0][:, 24:].any(1), :24]
    deleted = shell[~np.isin(keys(shell), keys(eq))]
    assert len(deleted)+len(eq) == len(shell)
    return deleted, common, switches


def switch_rows(common, switches):
    # Group zero is mandatory. Groups 1,2 then 3,4 etc are alternatives.
    points, levels, labels = [], [], []
    for group, (x, rays) in enumerate([(common[0][:0], common[1]),
                                       *(side for pair in switches for side in pair)]):
        points.extend([x.astype(np.int64)*SCALE, rounded(rays)])
        levels.extend([64*SCALE]*len(x) + [64*SCALE+ERROR]*len(rays))
        labels.extend([group]*(len(x)+len(rays)))
    return np.vstack(points), np.array(levels), np.array(labels)


def box_test(body, normals, rhs, options, count):
    """Test the disjunction for each switch without expanding its Cartesian product."""
    x, limit, labels = options
    t = np.vstack([normals.astype(np.int64)*SCALE, x[:, 24:]])
    b = np.concatenate([rhs.astype(np.int64)*SCALE, limit-x[:, :24] @ body])
    group = np.concatenate([np.zeros(len(normals), dtype=np.int64), labels])
    active = (b < 0) | (b*b < 32*np.sum(t*t, axis=1))
    t, b, group = t[active], b[active], group[active]
    scale = 4096
    target = 32*scale**2
    b *= scale
    positive, negative = np.maximum(0, t), np.minimum(0, t)
    start = np.full(t.shape[1], 6*scale, dtype=np.int64)
    stack = [(-start, start)]
    visits = 0
    while stack:
        lo, hi = stack.pop()
        visits += 1
        near = np.maximum(lo, np.maximum(-hi, 0))
        far = np.maximum(hi, -lo)
        if near @ near > target or far @ far < target:
            continue
        bad = positive @ lo + negative @ hi > b
        if bad.any():
            blocked = np.bincount(group[bad], minlength=2*count+1)
            if blocked[0] or np.any((blocked[1::2] > 0) & (blocked[2::2] > 0)):
                continue
        axis = np.argmax(hi-lo)
        if hi[axis]-lo[axis] <= 1:
            raise RuntimeError(f"Unresolved midpoint {body.tolist()} in {lo} .. {hi}")
        mid = (lo[axis]+hi[axis])//2
        upper, lower = hi.copy(), lo.copy()
        upper[axis] = lower[axis] = mid
        stack.extend([(lo, upper), (lower, hi)])
    return visits


def centers(deleted, common, switches, exclude, cuda):
    x = common[0]
    tails, bounds = midpoint.planes(x[x[:, 24:].any(1)], cuda)
    opposite = np.full(len(tails), -1, dtype=np.int32)
    _, i, j = np.intersect1d(keys(tails), keys(-tails), return_indices=True)
    opposite[i] = j
    options = switch_rows(common, switches)
    counts = np.zeros(4, dtype=np.int64)
    boxes = 0
    step = 4096 if cuda else 512
    for group in midpoint.midpoints(deleted):
        for start in range(0, len(group), step):
            body = group[start:start+step]
            assert np.all((body*body).sum(1) == 96)
            h = np.ascontiguousarray(bounds(body))
            work = np.zeros(len(body), dtype=np.int64)
            kind = np.zeros(len(body), dtype=np.int32)
            opened = exclude(tails.shape[1], len(tails), len(body),
                             tails.ctypes.data, h.ctypes.data, opposite.ctypes.data,
                             work.ctypes.data, kind.ctypes.data)
            assert opened == np.count_nonzero(kind == 0)
            for k in np.flatnonzero(kind == 0):
                boxes += box_test(body[k], tails, h[k], options, len(switches))
            counts += np.bincount(kind, minlength=4)
    return dict(pairs=int(counts.sum()), opposite=int(counts[1]), rank=int(counts[2]),
                common_boxes=int(counts[3]), conditional=int(counts[0]), boxes=boxes)


def check(d, folder, exclude, cuda):
    args = inputs(d, folder)
    print(f"{d}D checking {len(args[0])} possible deletions", file=sys.stderr, flush=True)
    oriented, extra = half_segments(*args)
    result = centers(*args, exclude, cuda)
    assert oriented == 2*result["pairs"]
    return dict(dimension=d, switches=len(args[2]), deletions=len(args[0]),
                conditional_halves_and_endpoints=extra, **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int, choices=tuple(SIZES))
    parser.add_argument("--data", type=Path, default=Path("."))
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use a Python interpreter with assertions enabled")
    with tempfile.TemporaryDirectory() as work:
        lib = Path(work) / "boxes.so"
        subprocess.run([args.compiler, "-O3", "-std=c++17", "-shared", "-fPIC",
                        str(midpoint.HERE / "boxes.cpp"), "-o", str(lib)], check=True)
        exclude = ctypes.CDLL(str(lib)).exclude
        exclude.argtypes = [ctypes.c_int]*3 + [ctypes.c_void_p]*5
        print(json.dumps([check(d, args.data, exclude, args.cuda)
                          for d in args.dimensions or SIZES], indent=2))
