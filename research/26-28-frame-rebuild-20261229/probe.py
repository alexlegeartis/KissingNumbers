"""Test all midpoint projections with arbitrary real tails for the three chosen files."""
import os
for var in ['OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[var] = '1'
import argparse
import ctypes
from ctypes import c_void_p
from itertools import combinations
from pathlib import Path
import tempfile
import subprocess
import numpy as np
from assemble import HERE, key, require, geometry


def paired(rows):
    tail = rows[:, 24:]
    g = np.unique(tail, axis=0)
    require(len(g) % 2 == 0, "Sign count")
    g = g[g[np.arange(len(g)), abs(g).argmax(1)] > 0]
    both = []
    for t in g:
        x = rows[(tail == t).all(1), :24]
        y = rows[(tail == -t).all(1), :24]
        u = x[np.isin(key(x), key(y))]
        # Padding the maximum with zero cannot change it.
        require(np.isin(key(-u), key(u)).any(), "Opposite pair")
        both.append(u)
    return g, both


def constraints(directions, sizes, d):
    require(len(directions) == len(sizes), "Direction count")
    for t, norm in zip(directions, sizes):
        require(((t @ t.T).diagonal() == norm).all()
                and (t.T @ t == norm * len(t) // d * np.eye(d)).all(), "Tight frame")
    return np.vstack(directions)


def test(d, lib, work):
    x = np.load(HERE / f'code{d+24}.npz')
    fixed = x['fixed'].astype(np.int16)
    eq = fixed[(fixed[:, 24:] == 0).all(1), :24]
    shell = geometry()[0]
    U = np.ascontiguousarray(shell[~np.isin(key(shell), key(eq))])
    energy = (fixed[:, 24:]**2).sum(1)
    t, lifts = paired(fixed[energy == 32])
    b, axes = paired(fixed[energy == 64])
    tt = constraints([b, t], [64, 32], d)
    require(len(t) == d*(d-1) and len(b) == (12 if d == 4 else d), "Sizes")
    peaks = fixed[energy == 128, 24:]
    require(set(map(tuple, peaks)) == set(map(tuple, np.vstack([2*t, -2*t]))), "Poles")
    require((np.sort(abs(t), axis=1) == [0]*(d-2) + [4, 4]).all(), "Pole type")
    for z, h in zip(b, axes):
        require(len(h) == 48 and (h.T @ h == 128*np.eye(24)).all()
                and np.isin(key(-h), key(h)).all(), "Axial orthoplex")
    require(all(np.any((abs(b) == r).all(1)) for r in 8*np.eye(d)), "Axis tails")
    if d == 4:
        require(len(set(map(tuple, abs(b).tolist()))) == 5 and (abs(b) == 4).all(1).sum() == 8,
                "Half cube tails")
    matrices = []
    offsets = [0]
    for h in axes + lifts:
        v = U.astype(np.float32) @ h.astype(np.float32).T
        a = (v/16).astype(np.int8)
        require((v == 16*a.astype(np.int16)).all() and abs(v).max() <= 96, "Head product")
        matrices.append(np.pad(a, ((0, 0), (0, -len(h) % 32))))
        offsets.append(offsets[-1] + matrices[-1].shape[1])
    table = np.ascontiguousarray(np.hstack(matrices))
    del matrices
    index = np.array(offsets, dtype=np.int32)
    path = work / 'left.bin'
    n = lib.screen(d, len(U), len(tt), c_void_p(index.ctypes.data),
                   c_void_p(table.ctypes.data), c_void_p(U.ctypes.data), 32, os.fsencode(path))
    require(n >= 0, "Pair pass")
    del table
    rows = np.fromfile(path, dtype=np.int32).reshape(n, len(tt)+2)
    a, b0 = U[rows[:, 0]], U[rows[:, 1]]
    caps = 8*rows[:, 2:]
    r2 = (128 - (a*b0).sum(1))//2
    print(d+24, "equatorial omissions", len(U), "remaining", n, flush=True)
    if d == 4:
        # All orthogonal subframes give necessary norm bounds.
        keep = np.ones(n, dtype=bool)
        for group, base, size in [(b, 0, 64), (t, len(b), 32)]:
            for j in combinations(range(len(group)), d):
                h = group[list(j)]
                if (h @ h.T == size*np.eye(d)).all():
                    keep &= (caps[:, np.array(j)+base]**2).sum(1) >= size*r2
        print("After orthogonal subframes", keep.sum())
        require(not keep.any(), "Unresolved four-dimensional tail")
    elif d == 3:
        require(n == 0, "Unresolved three-dimensional tail")
    else:
        require((r2 == 32).all() and (caps[:, :2] == 32).all(), "Two-dimensional tail")
        # |8*x_i| <= 32 and x_1^2+x_2^2=32 force both magnitudes to be 4.
        m = (a+b0)//2
        require(np.array_equal(2*m, a+b0), "Integral midpoint")
        y = np.vstack([np.column_stack([m, np.tile(t0, (len(m), 1))])
                       for t0 in np.vstack([t, -t])])
        y = y[(y.astype(np.float32) @ fixed[energy > 0].astype(np.float32).T).max(1) <= 64]
        z = x['rays'].astype(object)
        gram = y.astype(object) @ z.T
        lengths = (z*z).sum(1)
        require(((gram > 0) & (gram**2 > 32*lengths)).any(1).all(), "Long ray test")
        print("Blocked by long rows", len(y))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    os.environ['OMP_NUM_THREADS'] = str(args.threads)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        subprocess.run(['g++', '-O3', '-march=native', '-fopenmp', '-fPIC', '-shared',
                        HERE/'probe.cpp', '-o', folder/'probe.so'], check=True)
        lib = ctypes.CDLL(str(folder / 'probe.so'))
        lib.screen.restype = ctypes.c_int64
        for d in [2, 3, 4]:
            test(d, lib, folder)
