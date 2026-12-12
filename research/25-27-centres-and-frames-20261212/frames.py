"""Verify and export members of two finite families of kissing configurations."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "26-30-switch-families-20261212"))
import families as old

I = [0, 2, 4, 5, 6, 10, 11, 23]
J = sorted(set(range(24)) - set(I))


def split(raw):
    """Keep integral norm-128 points and unnormalized source rays separate."""
    assert raw.dtype in (np.int16, np.int64)
    small = ((raw >= -11) & (raw <= 11)).all(1)
    assert np.all((raw[small]**2).sum(1) == 128)
    return raw[small].astype(np.int16), raw[~small].astype(np.int64)


def read(d, folder):
    x, r = old.load(d, folder)
    source = np.vstack([x, r])
    with np.load(HERE / "data" / f"class{d}.npz", allow_pickle=False) as data:
        drop, add, points, ranges, ids = (data[key] for key in
                                         ("drop", "add", "points", "rows", "choice"))
    assert drop.ndim == 1 and drop.dtype.kind == "i" and len(np.unique(drop)) == len(drop)
    assert np.all((drop >= 0) & (drop < len(source)))
    assert add.shape[1] == points.shape[1] == d and add.dtype == np.int64
    assert ids.ndim == ranges.ndim == 1 and ids.dtype.kind == ranges.dtype.kind == "i"
    assert ids[0] == ranges[0] == 0 and ids[-1] == len(ranges)-1 and ranges[-1] == len(points)
    assert np.all(np.diff(ids) >= 2) and np.all(np.diff(ranges) > 0)

    common = split(np.vstack([np.delete(source, drop, axis=0), add]))
    groups = []
    for lo, hi in zip(ids, ids[1:]):
        options = [points[ranges[k]:ranges[k+1]] for k in range(lo, hi)]
        assert len(set(map(len, options))) == 1
        assert len({frozenset(map(tuple, opt)) for opt in options}) == len(options)
        groups.append([split(opt) for opt in options])
    assert sum(map(len, common)) + sum(sum(map(len, g[0])) for g in groups) == len(source)
    return (x, r), common, groups


def assemble(common, groups, index):
    if index < 0:
        raise ValueError("Negative configuration index")
    chosen = [common]
    for group in groups:
        index, digit = divmod(index, len(group))
        chosen.append(group[digit])
    if index:
        raise ValueError("Configuration index too large")
    return tuple(np.vstack(xs) for xs in zip(*chosen))


def check_pairs(source, common, groups, cuda):
    # The common integral rows are checked in full, including any restored roots.
    fixed, guards = common
    old.products(fixed, fixed, same=True, cuda=cuda)
    old.guard_check(fixed, guards)
    blocks = [pair for group in groups for pair in group]
    rows = np.vstack([x for x, _ in blocks])
    old.products(rows, fixed, cuda=cuda)
    old.guard_check(rows, guards)

    # Source rays in optional blocks have already been checked against one
    # another if they coexist. Verify the whole source ray set explicitly.
    rays = source[1]
    pool = np.vstack([guards, *(r for _, r in blocks)])
    assert Counter(map(tuple, pool)) == Counter(map(tuple, rays))
    old.guard_check(fixed, rays)

    # Within one option and between distinct groups the rows can coexist.
    labels = np.repeat(np.arange(len(groups)), list(map(len, groups)))
    option = np.repeat(np.arange(len(blocks)), [len(x) for x, _ in blocks])
    for start in range(0, len(rows), 256):
        a = np.arange(start, min(start + 256, len(rows)))
        b = np.arange(start, len(rows))
        test = (a[:, None] < b) & ((labels[option[a], None] != labels[option[b]]) |
                                   (option[a, None] == option[b]))
        gram = rows[a].astype("f") @ rows[b].T.astype("f")
        assert int(gram[test].max(initial=0)) <= 64
    for i, (_, r) in enumerate(blocks):
        if len(r):
            old.guard_check(rows[(labels[option] != labels[i]) | (option == i)], r)


def symmetry_bound(common, groups):
    """Bound the number of images of any one member under orthogonal maps."""
    fixed, rays = common
    assert not len(rays)
    total = fixed.astype(np.int64).T @ fixed
    for group in groups:
        ref = group[0][0].astype(np.int64)
        moment = ref.T @ ref
        for x, r in group:
            assert not len(r)
            assert np.array_equal(x.astype(np.int64).T @ x, moment)
            assert ((x[:, I]**2).sum(1) > 0).all() and ((x[:, J]**2).sum(1) > 0).all()
        total += moment
    spectrum = np.full(27, 289280, np.int64)
    spectrum[I], spectrum[J] = 1050624, 1101312
    assert np.array_equal(total, np.diag(spectrum))

    # These three eigenspaces and this set of rows are intrinsic in every member.
    i, j, t = [(fixed[:, a]**2).sum(1) for a in (I, J, slice(24, None))]
    mask = (t > 0) & ((i == 0) | (j == 0))
    markers = fixed[mask]
    colour = np.unique(np.c_[i[mask], j[mask], t[mask]], axis=0, return_inverse=True)[1].ravel()
    gram = markers.astype(np.int32) @ markers.astype(np.int32).T

    def refine(colour):
        # The encoded pairs (neighbour colour, product) have disjoint ranges.
        key = np.sort(gram + 1024*colour[None], axis=1)
        return np.unique(np.c_[colour, key], axis=0, return_inverse=True)[1].ravel()

    while True:
        new = refine(colour)
        stable = new.max() == colour.max()
        colour = new
        if stable:
            break

    factors = []
    while True:
        counts = np.bincount(colour)
        singles = markers[counts[colour] == 1]
        if old.spanning(singles, 27):
            return factors, len(singles)
        # Stabilize one point of a smallest nonsingleton class. Its orbit
        # under the remaining group has size at most the class size.
        size = int(counts[counts > 1].min())
        index = np.flatnonzero(counts[colour] == size)[0]
        factors.append(size)
        colour = np.unique(colour*1024 + gram[index], return_inverse=True)[1].ravel()
        colour = refine(colour)


def verify(d, folder, cuda=False, index=0, export=None):
    source, common, groups = read(d, folder)
    check_pairs(source, common, groups, cuda)
    quantity = math.prod(map(len, groups))
    if d == 26:
        anchors = old.ray_anchors(source[1], common[1])
        factors = []
    else:
        factors, anchors = symmetry_bound(common, groups)
    classes = (quantity + math.prod(factors) - 1) // math.prod(factors)
    x, r = assemble(common, groups, index)
    assert len(x) + len(r) == old.SIZES[d]
    if export:
        if d == 26:
            np.savez_compressed(export, fixed_integer=x, integer_rays=r)
        else:
            np.savez_compressed(export, points=x)
    return dict(dimension=d, points=len(x)+len(r), common=sum(map(len, common)),
                groups=len(groups), options_by_size=dict(sorted(Counter(map(len, groups)).items())),
                configurations=quantity, symmetry_factors=factors, fixed_markers=anchors,
                isometry_classes_at_least=classes, exponent_floor=classes.bit_length()-1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int, choices=[26, 27])
    parser.add_argument("--data", type=Path, default=Path.cwd())
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--index", type=int, default=0)
    parser.add_argument("--export", type=Path)
    if not __debug__:
        parser.error("Use Python without -O")
    args = parser.parse_args()
    print(json.dumps(verify(args.dimension, args.data, args.cuda, args.index, args.export), indent=2))
