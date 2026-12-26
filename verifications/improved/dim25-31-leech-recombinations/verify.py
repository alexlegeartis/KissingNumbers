"""Reconstruct seven configurations and check the signed cosine test on all pairs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import isqrt
import os
from pathlib import Path
import sys

# Parallelism is across row blocks. Each BLAS call uses one CPU.
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "common"))
from leech import build

TARGETS = [197600, 201236, 210108, 225072, 232932, 249856, 255152]
SCALE = 1 << 23


def require(condition, label):
    if not condition:
        raise ValueError(label)


def norm(x):
    return np.einsum("ij,ij->i", x.astype(np.int64), x.astype(np.int64))


def primitive(x):
    g = np.gcd.reduce(abs(x), axis=1)
    require((g > 0).all(), "zero direction")
    return x // g[:, None]


def unpaired(x):
    keys = set(map(bytes, x))
    return sum(bytes(-v) not in keys for v in x)


def decode(row, shell):
    d = row["dimension"]
    path = HERE / "data" / f"d{d}.npz"
    require(sha256(path.read_bytes()).hexdigest() == row["sha256"], "design digest")
    with np.load(path, allow_pickle=False) as data:
        omit, lift = data["omit"], data["lift"]
        require(omit.dtype == np.int32 and omit.shape == (row["omitted"],)
                and 0 <= omit[0] and omit[-1] < len(shell)
                and (np.diff(omit) > 0).all(), "omitted rows")
        base = np.delete(shell, omit, axis=0).astype(np.int16)
        base *= 1 if d == 25 else 2
        base = np.pad(base, ((0, 0), (0, d - 24)))
        require(len(base) == row["equator"] and lift.dtype == np.int8
                and lift.shape == (row["lifts"], d)
                and lift[:, 24:].any(axis=1).all(), "layer shape")
        points = np.vstack((base, lift))
        wide = np.empty((0, d), object)
        if row["rays"]:
            magnitude = data["magnitude"]
            require(magnitude.shape[:2] == (row["rays"], d)
                    and magnitude.dtype == np.uint8 and magnitude.ndim == 3,
                    "magnitude layout")
            wide = np.zeros(magnitude.shape[:2], object)
            for block in magnitude.T[::-1]:
                wide = 256 * wide + block.T.astype(object)
            negative = np.unpackbits(data["negative"], count=wide.size).reshape(wide.shape)
            wide[negative == 1] *= -1
            require((primitive(wide) == wide).all(), "nonprimitive ray")
        move = np.empty(0, np.int32)
        height = np.empty((0, d - 24), np.int8)
        colour = np.empty(0, np.int16)
        if row["moved"]:
            move, height, colour = data["move"], data["height"], data["colour"]
            require(move.dtype == np.int32 and move.shape == (row["moved"],)
                    and len(np.unique(move)) == len(move) and move.min() >= 0
                    and move.max() < len(base), "moving sites")
            require(colour.dtype == np.int16 and colour.shape == move.shape
                    and np.array_equal(np.unique(colour), np.arange(row["colours"])),
                    "colouring")
            require(height.dtype == np.int8 and height.shape == (len(move), d-24)
                    and (norm(height) <= 4).all()
                    and (height[np.arange(len(move)), (height != 0).argmax(1)] > 0).all(),
                    "height vectors")
    return points, wide, move, height, colour


def powers(d, colour):
    return (6 if d == 25 else 5) + 4 * colour


def directions(design):
    """Yield the exact integer rays for the lower endpoints of all height intervals."""
    points, wide, move, height, colour = design
    which = {int(i): j for j, i in enumerate(move)}
    for index, v in enumerate(points):
        if index in which:
            j = which[index]
            power = powers(points.shape[1], int(colour[j]))
            yield tuple(int(t) << power for t in v[:24]) + tuple(map(int, height[j]))
        else:
            yield tuple(map(int, v))
    for ray in wide:
        yield tuple(ray)


def check_pairs(points, move, limit, pool, dtype):
    """Check all small integral pairs and count contacts incident to moving rows."""
    n = len(move)
    fixed = np.delete(points, move, axis=0)
    a = np.ascontiguousarray(np.vstack((points[move], fixed)), dtype=dtype)

    def test(i):
        # Split at n so the earlier row of a pair determines if it is affected.
        stop = min(i+512, n if i < n else len(a))
        gram = a[i:stop] @ a[i:stop].T
        np.fill_diagonal(gram, 0)
        require(gram.max() <= limit, "within-block conflict")
        contacts = np.count_nonzero(gram == limit)//2 if i < n else 0
        for j in range(stop, len(a), 2048):
            gram = a[i:stop] @ a[j:j+2048].T
            require(gram.max() <= limit, "cross-block conflict")
            if i < n:
                contacts += np.count_nonzero(gram == limit)
        return contacts

    starts = [*range(0, n, 512), *range(n, len(a), 512)]
    return sum(pool.map(test, starts))


def check_span(fixed, wide):
    """A nonsingular second moment modulo 1009 proves full real rank."""
    d = fixed.shape[1]
    if d == 25:
        require(wide[0, 24] != 0, "missing transverse direction")
        fixed = fixed[:, :24]
    x = fixed.astype(np.float64)
    # Even the sum of absolute products is at most 128 times the population.
    g = (x.T @ x).astype(np.int64) % 1009
    for i in range(len(g)):
        pivots = np.flatnonzero(g[i:, i])
        require(len(pivots), "stationary directions do not certify full rank")
        g[[i, i+pivots[0]]] = g[[i+pivots[0], i]]
        g[i+1:] = (g[i, i]*g[i+1:] - g[i+1:, i:i+1]*g[i]) % 1009


def truncate(wide, norms):
    """Round SCALE times each unit vector towards zero, using integer arithmetic."""
    return np.array([[(-1 if v < 0 else 1) * isqrt((SCALE*v)**2 // s)
                      for v in ray] for ray, s in zip(wide.tolist(), norms.tolist())],
                    dtype=np.float64)


def check_wide(points, wide, move, height, colour, squared, pool):
    if not len(wide):
        return 0
    d = points.shape[1]
    sq = (wide*wide).sum(1)
    require(wide[:, 24:].any(axis=1).all(), "zero ray tail")
    k = powers(d, colour.astype(int))
    # Check possible antipodes on exactly parallel 24-coordinate projections.
    heads = {tuple(v): i for i, v in enumerate(primitive(points[move, :24]).tolist())}
    require(len(heads) == len(move), "duplicate moving projection")
    for ray, opposite in zip(wide, primitive(-wide[:, :24]).tolist()):
        i = heads.get(tuple(opposite))
        if i is not None:
            base = points[move[i], :24]
            j = int(np.flatnonzero(base)[0])
            # For an antipode all ratios must be the same and lie in [1, 5/4].
            def outside(b, h):
                z = (int(base[j]) * b) << int(k[i])
                t = ray[j] * int(h)
                return abs(z) < abs(t) or 4*abs(z) > 5*abs(t) or z*t < 0

            require(any(outside(b, h) for b, h in zip(ray[24:], height[i])),
                    "opposite moving ray")
    extra = np.zeros(len(points), np.float64)
    # Round up the required margin to a whole scaled dot product unit.
    extra[move[k < 60]] = np.ldexp(1.0, np.maximum(46 - k[k < 60], 0))
    if d == 26:
        require(all(isqrt(squared*s)**2 != squared*s for s in sq),
                "rational ray could coincide with a normalized integral direction")
    small = np.arange(-12, 13)
    require((abs(points) <= 12).all(), "integer projection range")
    table = truncate(small[:, None].astype(object), np.full(len(small), squared, object))
    fixed = np.ascontiguousarray(table[:, 0][points + 12])
    approx = truncate(wide, sq)
    moving = np.zeros(len(points), bool)
    moving[move] = True
    # Each truncated row has length <= SCALE and error < sqrt(d).
    # All products and partial sums have magnitude at most 2^46.
    cutoff = SCALE**2 // 2 - 13*SCALE

    def near(i):
        v = approx[i:i+96]
        p, q = np.where(v @ approx.T >= cutoff)
        p += i
        take = p < q
        p, q = p[take], q[take]
        dot = (wide[p] * wide[q]).sum(1)
        require(((dot <= 0) | (4*dot*dot <= sq[p]*sq[q])).all(), "ray pair")
        wide_pairs = len(p)
        mixed_pairs = 0
        for start in range(0, len(points), 8192):
            block = slice(start, start+8192)
            gram = v @ fixed[block].T
            short = extra[block] > 0
            if short.any():
                require((gram[:, short] <= cutoff - extra[block][short]).all(),
                        "insufficient margin for a large height")
            u, j = np.where(gram >= cutoff)
            if not len(u):
                continue
            u += i
            j += start
            dot = (wide[u] * points[j]).sum(1)
            den = sq[u]*squared
            gap = den - 4*dot*dot
            require(((dot <= 0) | (gap >= 0)).all(), "mixed pair")
            sel = moving[j] & (dot > 0)
            require(((gap[sel] << 48) >= den[sel]).all(), "insufficient movement margin")
            mixed_pairs += len(j)
        return wide_pairs + mixed_pairs

    return sum(pool.map(near, range(0, len(wide), 96)))


def check_heights(points, move, height, colour, squared, dtype):
    if not len(move):
        return
    lifts = points[points[:, 24:].any(1)]
    for h in np.unique(height, axis=0):
        sites = points[move[(height == h).all(1)]]
        danger = lifts[lifts[:, 24:] @ h.astype(np.int16) > 0]
        if len(danger):
            v = danger.astype(dtype)
            for i in range(0, len(sites), 256):
                require((sites[i:i+256].astype(dtype) @ v.T).max() < squared // 2,
                        "positive first variation at contact")
    for c in np.unique(colour):
        ids = move[colour == c]
        v = points[ids].astype(dtype)
        gram = v @ v.T
        np.fill_diagonal(gram, 0)
        require(gram.max() < squared // 2, "same-colour contact")


def switches(points, dtype):
    """Count distinguishable choices by comparison to fixed unpaired components."""
    from collections import Counter

    d = points.shape[1]
    keys = set(map(bytes, points))
    ids = [i for i, v in enumerate(points) if bytes(-v) not in keys]
    u = points[ids].astype(dtype)
    gram = (u @ u.T).astype(np.int16)
    edges = gram < -64
    side = np.zeros(len(u), np.int8)
    anchor_sizes = {27: {16}, 29: {64, 80}, 30: {16}, 31: set()}[d]
    anchors, parts = [], []
    for i in range(len(u)):
        if side[i]:
            continue
        queue = [i]
        side[i] = 1
        bipartite = True
        for v in queue:
            for w in np.flatnonzero(edges[v]):
                if not side[w]:
                    side[w] = -side[v]
                    queue.append(w)
                elif side[w] == side[v]:
                    bipartite = False
        if not bipartite or len(queue) in anchor_sizes:
            anchors.extend(queue)
        else:
            require(side[queue].sum() == 0, "unequal parts give a strict gain")
            parts.append(queue)

    # Anchor labels depend only on the Gram matrix within the invariant anchor set.
    aa = gram[np.ix_(anchors, anchors)]
    labels = np.unique(np.sort(aa, axis=1), axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(labels)
    cuts = np.bincount(labels).cumsum()[:-1]

    def signature(part, sign):
        rows = sign * gram[np.ix_(part, anchors)][:, order]
        grouped = np.hstack([np.sort(a, axis=1) for a in np.split(rows, cuts, axis=1)])
        return tuple(sorted(map(bytes, grouped)))

    types = Counter()
    for part in parts:
        local = np.sort(gram[np.ix_(part, part)], axis=1)
        signs = sorted([signature(part, 1), signature(part, -1)])
        types[(tuple(sorted(map(bytes, local))), *signs)] += 1
    classes = 1
    for (_, plus, minus), n in types.items():
        # A component can vanish into antipodal pairs or keep one of its two signs.
        classes *= n + 1 if plus == minus else (n+1)*(n+2)//2
    return dict(anchors=len(anchors), switchable=len(parts), types=len(types),
                distinct=str(classes))


def check(row, shell, pool, dtype):
    d = row["dimension"]
    points, wide, move, height, colour = decode(row, shell)
    squared = 32 if d == 25 else 128
    require((norm(points) == squared).all(), "integer norm")
    n = len(points) + len(wide)
    require(n == row["lower_bound"] == row["published"] == TARGETS[d-25]
            and n - row["comparison"] == row["gain"] > 0, "population")
    freed = check_pairs(points, move, squared // 2, pool, dtype)
    if len(move):
        require(row["freed_integral_contacts"] == freed, "affected contacts")
        require(row["parameters"] == len(move)*(d-1), "number of local parameters")
        check_span(np.delete(points, move, axis=0), wide)
        print(f"{d}D  {freed:,} integral contacts removed by lifting", flush=True)
    near = check_wide(points, wide, move, height, colour, squared, pool)
    check_heights(points, move, height, colour, squared, dtype)
    wide_set = set(map(tuple, wide.tolist()))
    missing = (unpaired(np.delete(points, move, axis=0)) + len(move)
               + sum(tuple(-v) not in wide_set for v in wide))
    require(missing == row["final_unpaired"] != row["initial_unpaired"], "antipode count")
    if not len(move):
        require(not len(wide) and switches(points, dtype) == row["family"], "family count")
        print(f"{d}D  at least {row['family']['distinct']} isometry classes", flush=True)
    print(f"{d}D  {n:,} points  {n*(n-1)//2:,} pairs  {missing:,} unpaired  "
          f"{near:,} wide comparisons by integer fallback", flush=True)
    return points, wide, move, height, colour


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--precision", choices=(32, 64), type=int, default=32)
    parser.add_argument("--dimension", type=int, choices=range(25, 32))
    parser.add_argument("--export", type=Path, help="directory for exact integer ray text files")
    args = parser.parse_args()
    records = json.loads((HERE / "claims.json").read_text())
    require([r["dimension"] for r in records] == list(range(25, 32)), "dimension list")
    shell = build()
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for record in records:
            d = record["dimension"]
            if args.dimension is not None and d != args.dimension:
                continue
            design = check(record, shell, pool, np.float32 if args.precision == 32 else np.float64)
            if args.export:
                with (args.export / f"d{d}.txt").open("w") as out:
                    for v in directions(design):
                        print(*v, file=out)


if __name__ == "__main__":
    main()
