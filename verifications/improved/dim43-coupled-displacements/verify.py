"""Reconstruct and check a 43-dimensional code with 344,529 movable points."""
import argparse
import ctypes
import importlib.util
import json
import subprocess
import tempfile
from hashlib import sha256
from math import isqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim43-45-rebuilt-sections' / 'heads43.npz'
RECOVER = HERE.parent / 'dim41-45-tilted-exchanges' / 'verify.py'
spec = importlib.util.spec_from_file_location('recover', RECOVER)
recover = importlib.util.module_from_spec(spec)
spec.loader.exec_module(recover)

D = 300_000_000
ORIGINAL = 2_943_213
MOVED = 344_529
LIMIT = 500  # maximum chord 1/500 per moved point


def ptr(x):
    assert x.flags.c_contiguous
    return ctypes.c_void_p(x.ctypes.data)


def families():
    # Inherit the Gram matrix, shell populations and pair bounds in verify43.py.
    digest = 'da9e74983941d7a446cb50d2121af759235b8996edbbb1fd0f71b8a4c5dd1338'
    assert sha256(PARENT.read_bytes()).hexdigest() == digest
    with np.load(PARENT, allow_pickle=False) as data:
        g, c, r, h, w = [data[k] for k in ('gram', 'residues', 'radii', 'heads', 'populations')]
        assert int(data['denominator']) == D
    order = np.argsort(-r, kind='stable')
    moving = np.isin(abs(h.sum(axis=1)), [109035000, 412725000])
    assert moving.sum() == 99 and w[moving].sum() == MOVED
    order = np.r_[order[moving[order]], order[~moving[order]]]
    jobs = {j: (c[i], int(r[i]), int(w[i])) for j, i in enumerate(order)}
    heads = h[order].tolist()
    assert len(jobs) == 438 and w.sum() == ORIGINAL
    for line in (HERE/'additions.txt').read_text().splitlines():
        s, *z = line.split()
        assert len(s) == 40 and set(s) <= set('012')
        v = np.array(list(map(int, s)), np.int64)
        assert not (v @ g % 3).any()
        jobs[len(jobs)] = (v, 12, 495)
        heads.append(list(map(int, z)))
    assert len(jobs) == 448
    # Each remaining row gives a single body and a head, not an entire shell.
    refill = np.loadtxt(HERE/'refill.txt', dtype=np.int64)
    assert refill.shape == (104, 43)
    points = refill[:, :40].copy()
    assert points.min() >= -100 and points.max() <= 100
    assert not (points @ g % 3).any()
    assert np.all(((points @ g)*points).sum(axis=1) == 30)
    for row in refill:
        jobs[len(jobs)] = (row[:40] % 3, 10, 1)
        heads.append(row[40:].tolist())
    assert all(len(z) == 3 and max(map(abs, z)) < 10**9 for z in heads)
    return g, jobs, heads, points


def comparisons(g, jobs, heads, start):
    # The integer body product is u = x G y^T / 3. For each family pair
    # compute the last safe u before the moves. Use Python integers throughout.
    lengths = [r*D*D + sum(t*t for t in heads[i]) for i, (_, r, _) in jobs.items()]
    tests = []
    for i, (c, _, _) in jobs.items():
        for j in range(i, len(jobs)):
            moved = int(i < 99) + int(j < 99)
            if not moved and j < 438:
                continue
            z = sum(a*b for a, b in zip(heads[i], heads[j]))
            q = lengths[i] * lengths[j]
            safe = (isqrt(q*(LIMIT-2*moved)**2)//LIMIT - 2*z) // (2*D*D)
            if j < 438:
                # The parent inequality applies to distinct points. The
                # residue fixes u mod 3 even when the two families agree.
                top = (isqrt(q) - 2*z) // (2*D*D)
                rem = int(c @ g @ jobs[j][0]) // 3
                if top - (top-rem) % 3 <= safe:
                    continue
            assert -100 < safe < 100
            for lo in range(start[i], start[i+1], 4096):
                tests.append((lo, min(lo+4096, start[i+1]), start[j], start[j+1],
                              safe+1, int(i == j)))
    return np.array(tests, np.int32)


def contacts(args, lib, g, jobs, heads, singles):
    sizes = [w for c, r, w in jobs.values()]
    start = np.cumsum([0]+sizes).tolist()
    assert start[99] == MOVED and start[438] == ORIGINAL
    n = start[-1]
    tests = comparisons(g, jobs, heads, start)
    body = np.empty((n, 40), np.int16)
    forms = np.empty_like(body)
    shells = {j: jobs[j] for j in range(448)}
    for i, points in recover.shells(43, g, 3, 3, shells, args):
        # Recovery checks each population, norm, residue and distinctness.
        # Fix the order used in the numerical iteration for reproducibility.
        if i < 99:
            points = points[np.lexsort(points.T[::-1])]
        block = slice(start[i], start[i+1])
        body[block] = points
        f = points @ g
        assert not (f % 3).any() and np.abs(f).max() <= 3000
        forms[block] = f // 3
    body[start[448]:] = singles
    f = singles @ g
    assert np.abs(f).max() <= 3000
    forms[start[448]:] = f // 3
    assert body.min() >= -1000 and body.max() <= 1000
    print(f'Recovered {n:,} points in {len(jobs)} families', flush=True)
    keep = np.empty(n, np.int32)
    ids = np.empty_like(keep)
    k = lib.prepare(n, MOVED, ORIGINAL, len(tests), ptr(tests), ptr(forms), ptr(body),
                    ptr(keep), ptr(ids), args.workers)
    assert MOVED <= k <= n
    assert keep[:MOVED].all() and keep[ORIGINAL:].all()
    ids = ids[:k]
    assert np.array_equal(ids[:MOVED], np.arange(MOVED))
    assert np.all(np.diff(ids) > 0) and keep[ids].all()
    family = np.repeat(np.arange(len(sizes)), sizes)
    removed = np.flatnonzero(keep == 0)
    print(f'Removed {len(removed)} old fixed points, retained {keep.sum():,}', flush=True)
    assert len(removed) == 1037
    lengths = [jobs[i][1] for i in family[removed]]
    assert lengths.count(12) == 495 and lengths.count(10) == 542
    if args.save:
        np.save(Path(args.save)/'removed.npy', np.column_stack((family[removed], body[removed])))
    new = int(np.searchsorted(ids, ORIGINAL))
    z = np.asarray(heads, dtype=np.int64)[family[ids]]
    return body[ids].astype(np.int64), z, new, int(keep.sum())


def propose(lib, workers, x, h, g, first_new):
    # This search only produces an integer array. Exact checks follow below.
    chol = np.linalg.cholesky(g/3)
    y = np.zeros((len(x), 44))
    y[:, :40], y[:, 40:43] = x @ chol, h / D
    norm = np.linalg.norm(y, axis=1, keepdims=True)
    y /= norm
    delta = np.zeros_like(y)
    lib.project(MOVED, first_new, ptr(y), ptr(delta), workers)
    delta = delta[:MOVED]
    delta *= norm[:MOVED] * D
    delta[:, :40] = delta[:, :40] @ np.linalg.inv(chol)
    assert np.isfinite(delta).all() and np.abs(delta).max() < 10**8
    return np.rint(delta[:, :43]).astype(np.int64)


def certify(lib, workers, x, h, g, delta):
    # The integer metric diag(G,3I) differs from the original metric by 3.
    a = np.column_stack((D*x, h))
    b = a.copy()
    b[:MOVED] += delta
    metric = np.zeros((43, 43), np.int64)
    metric[:40, :40] = g
    metric[40:, 40:] = 3*np.eye(3, dtype=np.int64)
    assert np.abs(metric).max() <= 10 and np.abs(b).max() < 10**12
    forms = b @ metric
    assert np.abs(forms).max() < 10**15
    # Use arbitrary precision for norms and the normalized chord bound.
    roots = np.empty(len(b), np.int64)
    for i in range(0, len(b), 8192):
        chunk = slice(i, i+8192)
        u = a[chunk].astype(object)
        f = forms[chunk].astype(object)
        norm = (f*b[chunk]).sum(axis=1)
        assert min(norm) > 0
        roots[chunk] = [isqrt(t) for t in norm]
        if i < MOVED:
            old_norm = ((a[chunk] @ metric)*u).sum(axis=1)
            dot = (f*u).sum(axis=1)
            scale = 2*LIMIT**2
            assert min(dot) > 0
            assert np.all((scale*dot)**2 >= (scale-1)**2 * old_norm * norm)
    count = lib.check(ptr(forms), ptr(b), ptr(roots), workers)
    assert count > 0, f'{-count} failed contact inequalities'
    assert count == 36_055_008
    print(f'Certified {MOVED:,} displacement bounds and {count:,} contacts', flush=True)
    return b[:MOVED]


def verify(args, lib):
    g, jobs, heads, singles = families()
    x, h, first_new, total = contacts(args, lib, g, jobs, heads, singles)
    delta = propose(lib, args.workers, x, h, g, first_new)
    adjusted = certify(lib, args.workers, x, h, g, delta)
    print(f'{np.any(delta != 0, axis=1).sum():,} rows changed after rounding', flush=True)
    if args.save:
        np.save(Path(args.save)/'adjusted.npy', adjusted)
    assert total == 2_947_230
    assert json.loads((HERE/'claims.json').read_text()) == [
        dict(dimension=43, comparison=ORIGINAL, added=10*495+104, removed=1037, movable=MOVED,
             lower_bound=total, gain=total-ORIGINAL)]
    print(f'43D verified {total:,} points', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--cxx', default='g++')
    parser.add_argument('--cache')
    parser.add_argument('--save')
    args = parser.parse_args()
    assert args.workers > 0
    if args.save:
        Path(args.save).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/'replay.so'
        subprocess.run([args.cxx, '-O3', '-march=native', '-std=c++17', '-fopenmp',
                        '-fPIC', '-shared', str(HERE/'replay.cpp'), '-o', str(binary)], check=True)
        lib = ctypes.CDLL(str(binary))
        lib.project.restype = None
        verify(args, lib)
