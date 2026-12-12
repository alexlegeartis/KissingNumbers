"""Check all Leech chord projections against every choice in the two families."""
import argparse
import ctypes
import json
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from frames import old, read
import noncontacts
import segments

midpoint = old.midpoint
keys = midpoint.keys


def exclude(exact, tails, opposite, h):
    n = len(h)
    assert h.flags.c_contiguous and h.dtype == np.int16
    assert tails.flags.c_contiguous and tails.dtype == np.int16
    work = np.zeros(n, np.int64)
    kind = np.zeros(n, np.int32)
    opened = exact(tails.shape[1], len(tails), n, tails.ctypes.data, h.ctypes.data,
                   opposite.ctypes.data, work.ctypes.data, kind.ctypes.data)
    assert opened == np.count_nonzero(kind == 0)
    return kind


def reject_rays(m, rays):
    if not len(rays):
        return np.zeros(len(m), bool)
    guards = rays.astype(object)
    return np.array([midpoint.blocked(row, guards) for row in m], dtype=bool)


def tighten(m, h, tails, rows, rays):
    """Bounds for one option, conditional on the constraints already imposed."""
    bounds = h.copy()
    has_tail = rows[:, 24:].any(1)
    if not has_tail.all():
        bad = (m.astype("f") @ rows[~has_tail, :24].T.astype("f") > 64).any(1)
        bounds[bad] = -128
    if has_tail.any():
        w, dot_bounds = midpoint.planes(rows[has_tail], False)
        result = dot_bounds(m)
        for i, t in enumerate(w):
            j, = np.flatnonzero((tails == t).all(1))
            bounds[:, j] = np.minimum(bounds[:, j], result[:, i])
    bounds[reject_rays(m, rays)] = -128
    return bounds


def midpoints(deleted, common, groups, exact, cuda):
    x, guards = common
    tails, calc = midpoint.planes(x[x[:, 24:].any(1)], cuda)
    opposite = np.full(len(tails), -1, np.int32)
    _, i, j = np.intersect1d(keys(tails), keys(-tails), return_indices=True)
    opposite[i] = j
    counts = np.zeros(4, np.int64)
    undecided, bounds = [], []
    block = 4096 if cuda else 512
    for part in midpoint.midpoints(deleted):
        for start in range(0, len(part), block):
            m = part[start:start+block]
            assert ((m*m).sum(1) == 96).all()
            h = np.ascontiguousarray(calc(m))
            kind = exclude(exact, tails, opposite, h)
            counts += np.bincount(kind, minlength=4)
            undecided.append(m[kind == 0])
            bounds.append(h[kind == 0])
    m, h = np.vstack(undecided), np.vstack(bounds)
    bad = reject_rays(m, guards)
    m, h = m[~bad], h[~bad]
    for group in groups:
        if not len(m):
            break
        # A feasible tail obeys the bounds for its actual choice. The
        # coordinatewise maximum across choices is therefore necessary.
        h = np.maximum.reduce([tighten(m, h, tails, *pair) for pair in group])
        remaining = exclude(exact, tails, opposite, h) == 0
        m, h = m[remaining], h[remaining]
    if len(m):
        raise RuntimeError(f"Open midpoint {m[0].tolist()}")
    return dict(contact_midpoints=int(counts.sum()), common_integer_exclusions=int(counts[1:].sum()),
                common_ray_exclusions=int(bad.sum()), choice_exclusions=int(counts[0]-bad.sum()))


def multiway_cover(deleted, groups):
    """Which endpoints have an aligned witness in every option of a large group?"""
    k = groups[0][0][0].shape[1] - 24
    signs = np.array(list(product((-1, 1), repeat=k)), np.int16)
    supported = np.zeros(len(deleted), bool)
    keyset = set(keys(deleted).tolist())
    for group in groups:
        if len(group) == 2:
            continue
        required = np.ones(len(deleted), bool)
        for rows, rays in group:
            assert not len(rays)
            active = rows[:, 24:].any(1)
            lifts = rows[active]
            assert np.all((np.sort(np.abs(lifts[:, 24:]), axis=1) ==
                           [0]*(k-2) + [4, 4]))
            # A retained endpoint works in all signs. For a removed one
            # recover the other Leech endpoint of each witnessing lift.
            covered = np.isin(keys(deleted), keys(rows[~active, :24]))
            i, j = np.where(deleted @ lifts[:, :24].T == 96)
            for u in np.unique(i):
                w = lifts[j[i == u]]
                other = 2*w[:, :24] - deleted[u]
                assert set(keys(other).tolist()) <= keyset
                covered[u] = ((w[:, 24:] @ signs.T).max(0) == 8).all()
            required &= covered
        supported |= required
    return supported


def check(d, folder, shell, exact, cuda):
    _, common, groups = read(d, folder)
    x, _ = common
    equator = x[~x[:, 24:].any(1), :24]
    deleted = shell[~np.isin(keys(shell), keys(equator))]
    assert len(deleted) + len(equator) == len(shell)
    noncontacts.frames(x, d-24)
    noncontacts.intervals(d-24)
    covered = multiway_cover(deleted, groups)
    # The earlier checker handles binary options. Ignore all larger
    # groups for the remaining endpoints, which only relaxes constraints.
    binary = [group for group in groups if len(group) == 2]
    witnesses = noncontacts.endpoint_check(deleted[~covered], common, binary, shell)
    directed, dependent = segments.half_segments(deleted, common, groups)
    stats = midpoints(deleted, common, groups, exact, cuda)
    assert 2*stats["contact_midpoints"] == directed
    return dict(dimension=d, potential_endpoints=len(deleted), multiway_covered=int(covered.sum()),
                guard_tests=witnesses, directed_halves=directed, dependent_tests=dependent, **stats)


def run(data, cuda):
    shell = 2*midpoint.build().astype(np.int16)
    assert len(np.unique(keys(shell))) == len(shell) == 196560
    noncontacts.shell_products(shell, cuda)
    with tempfile.TemporaryDirectory() as work:
        lib = Path(work) / "boxes.so"
        subprocess.run(["g++", "-O3", "-std=c++17", "-shared", "-fPIC",
                        str(midpoint.HERE / "boxes.cpp"), "-o", str(lib)], check=True)
        exact = ctypes.CDLL(str(lib)).exclude
        exact.argtypes = [ctypes.c_int]*3 + [ctypes.c_void_p]*5
        return [check(d, data, shell, exact, cuda) for d in (26, 27)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--cuda", action="store_true")
    if not __debug__:
        parser.error("Use Python without -O")
    args = parser.parse_args()
    print(json.dumps(run(args.data, args.cuda), indent=2))
