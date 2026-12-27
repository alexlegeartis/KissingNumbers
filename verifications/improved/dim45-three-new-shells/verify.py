"""Construct and check a 45-dimensional code from 59 families in a P48m section."""
import argparse
import ctypes
import importlib.util
import json
import subprocess
import tempfile
from itertools import product
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'dim41-45-tilted-exchanges'
spec = importlib.util.spec_from_file_location('tilted', PREVIOUS / 'verify.py')
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
SCALE = 10**6
UNIT = 8748
MOVED = (5, 16, 39)
LARGE = {25: 4815, 30: 4869, 41: 4842, 47: 4896}


def geometry():
    sec = np.load(old.SEC/'section.npz')
    b,n,g,res = (sec[k].astype(np.int64) for k in ('basis','normals','gram','residues'))
    assert not (b@g@n.T).any()
    metric = b@g@b.T
    adj = np.rint(324*np.linalg.inv(n@g@n.T)).astype(np.int64)
    assert np.array_equal(adj@n@g@n.T,324*np.eye(4,dtype=int))
    profiles = np.array(list(product(range(-4,5),repeat=4)),dtype=np.int64)
    labels, ids = np.unique((profiles@adj)%324,axis=0,return_inverse=True)
    index = {tuple(c):i for i,c in enumerate(labels)}
    assert len(labels)==324 and not ((res@b+labels@n)%324).any()
    cost = np.full(324,10000)
    np.minimum.at(cost,ids.ravel(),((profiles@adj)*profiles).sum(1))
    assert cost.max()==972 and not (cost%27).any()
    low = 72-cost//27
    opposite = [index[tuple(-x%324)] for x in labels]
    _,orbit = np.unique(np.minimum(opposite,np.arange(324)),return_inverse=True)
    # Inherit the P48m minimum and D4 affine counting identities.
    f = np.load(old.D4/'families.npz')
    v = sec['section_points']@g@n.T
    cal = [int(((v==(c if c[0]==3 else -c)).all(1)).sum()) for c in f['calibrations']]
    assert cal==[0,20,20,148]
    counts = f['affine_counts'].astype(object)@[1,*cal]

    def pop(i,r):
        delta = int(r-low[i])
        assert delta in (0,24)
        return int(counts[orbit[i]+(164 if delta else 0)])

    def difference(i,j):
        k = index[tuple((labels[i]-labels[j])%324)]
        d = int(low[k])
        return k, d if pop(k,d) else d+24

    families = json.loads((HERE/'families.json').read_text())
    assert len(families) == 59
    assert len({(i, r) for i, r, h in families}) == 59
    jobs, lengths, near = {}, {}, {i: {} for i in MOVED}
    for j, (i, r, h) in enumerate(families):
        assert 0 <= i < 324 and 0 < r <= 72 and type(h) is int
        lengths[j] = SCALE**2*r + h*h
        assert lengths[j] <= 72*SCALE**2 and pop(i, r) > 0
        jobs[j] = (res[i], r, pop(i, r))

    for j, (i, r, h) in enumerate(families):
        for k, (l, s, t) in enumerate(families):
            if k in MOVED and j not in MOVED:
                continue
            d = difference(i, l)[1] if j != k else 72
            # At d the cosine is <= a / sqrt(q). At d+24 reduce a by 12 D^2.
            assert (r+s-d) % 2 == 0
            peak = (r+s-d)//2
            a = peak*SCALE**2 + h*t
            q = lengths[j]*lengths[k]
            if j not in MOVED:
                assert old.le(2*a, q)
            elif k in MOVED:
                assert old.le(10000*a, 4668**2*q)
            elif not old.le(10000*a, 4760**2*q):
                assert old.le(10000*(a-12*SCALE**2), 4760**2*q)
                if k in LARGE:
                    assert old.le(10000*a, LARGE[k]**2*q)
                near[j][k] = peak
    assert sum(job[2] for job in jobs.values()) == 7668879
    return metric, jobs, [h for i, r, h in families], lengths, near


def ptr(a):
    assert a.flags.c_contiguous
    return ctypes.c_void_p(a.ctypes.data)


def edges(lib, forms, body, peak, workers):
    assert forms.dtype == body.dtype == np.int16
    assert forms.shape[1] == body.shape[1] == 44
    n = len(forms)
    width = 32
    degree = np.empty(n, np.int32)
    while True:
        entries = np.empty((n, width), np.int32)
        maximum = lib.contacts(n, len(body), ptr(forms), ptr(body), 27*peak,
                               width, ptr(entries), ptr(degree), workers)
        if maximum <= width:
            break
        width = maximum
    values = entries[np.arange(width) < degree[:, None]]
    return degree, values


def propose(lib, i, shells, heights, matrix, links, workers, small, near):
    # Join the separate contact lists into one compressed row table.
    chol = np.linalg.cholesky(matrix/UNIT)

    def normalized(j, subset=slice(None)):
        body = shells[j][subset]
        a = np.column_stack((body, np.full(len(body), heights[j]/SCALE)))
        v = a @ chol
        return np.ascontiguousarray(v / np.linalg.norm(v, axis=1, keepdims=True))

    anchors = normalized(i)
    order = sorted(links, key=lambda j: (len(shells[j]), j))
    points = np.vstack([normalized(j) for j in order])
    offsets = prefix(sum(links[j][0] for j in order))
    columns = np.empty(offsets[-1], dtype=np.int32)
    head, base = offsets[:-1].copy(), 0
    for j in order:
        counts, indices = links[j]
        loc = np.arange(len(indices)) + np.repeat(head-prefix(counts)[:-1], counts)
        columns[loc] = indices + base
        head += counts
        base += len(shells[j])
    result = np.empty_like(anchors)
    lib.project(len(anchors), ptr(anchors), ptr(points), ptr(result),
                ptr(offsets), ptr(columns), workers)
    # The longest moves can encounter contacts in the central shell
    # and its neighbors. Fit these few rows again with every list.
    for row in np.flatnonzero(np.linalg.norm(result-anchors, axis=1) > 0.022):
        neighbors = []
        for j, peak in near.items():
            _, indices = edges(lib, small[row:row+1], shells[j], peak, workers)
            neighbors.append(normalized(j, indices))
        neighbors = np.vstack(neighbors)
        row_offsets = np.array([0, len(neighbors)], dtype=np.int32)
        row_columns = np.arange(len(neighbors), dtype=np.int32)
        lib.project(1, ptr(anchors[row]), ptr(neighbors), ptr(result[row]),
                    ptr(row_offsets), ptr(row_columns), 1)
    # From here on only these integer proposals matter.
    raw = np.rint(10**9 * (result @ np.linalg.inv(chol)))
    assert np.abs(raw).max() < 10**12
    return raw.astype(np.int64)


def prefix(counts):
    assert counts.min() >= 0 and counts.sum() < 2**31
    return np.cumsum(np.r_[0, counts], dtype=np.int32)


def verify_group(lib, i, shells, matrix, heights, lengths, near, workers):
    x = shells[i]
    n = len(x)
    forms = x @ matrix[:44, :44]
    assert not (forms % 324).any() and np.abs(forms).max() <= 32400
    small = np.ascontiguousarray(forms//324, dtype=np.int16)
    links = {j: edges(lib, small, shells[j], peak, workers)
             for j, peak in near.items() if j not in LARGE}
    rays = propose(lib, i, shells, heights, matrix, links, workers, small, near)
    # Entries of matrix are bounded by 8748 and of rays by 10^12.
    g = rays @ matrix
    assert np.abs(g).max() <= 10**12
    norms = (g.astype(object)*rays).sum(axis=1)
    assert min(norms) > 0
    roots = np.array([isqrt(u) for u in norms], dtype=np.int64)
    dots = (g[:, :44]*x).sum(axis=1).astype(object)*SCALE + g[:, 44].astype(object)*heights[i]
    assert min(dots) > 0

    def close(p, q):
        # ||ray/|ray| - anchor/|anchor||| <= p/q, with positive inner product.
        return (2*q*q*dots)**2 >= (2*q*q-p*p)**2 * (UNIT*lengths[i]) * norms

    keep = close(265, 10000).astype(np.int32)
    print(f'Family {i} within displacement limit: {keep.sum()} / {n}', flush=True)
    for j, peak in near.items():
        if j in LARGE:
            # At these four large shells avoid a scan where the smaller
            # displacement already certifies every contact of this row.
            rows = np.flatnonzero(keep & ~close(5000-LARGE[j], 8800)).astype(np.int32)
            if not len(rows):
                continue
            counts, indices = edges(lib, small[rows], shells[j], peak, workers)
        else:
            rows = np.arange(n, dtype=np.int32)
            counts, indices = links.pop(j)
        offsets = prefix(counts)
        assert len(indices) == offsets[-1] and indices.dtype == np.int32
        lib.check(len(rows), ptr(g), ptr(roots), ptr(rows), ptr(offsets),
                  ptr(indices), ptr(shells[j]), ctypes.c_int64(heights[j]),
                  ctypes.c_int64(isqrt(UNIT*lengths[j])), ptr(keep), workers)
        print(f'  vs {j}: {len(indices)} products, {keep.sum()} retained', flush=True)
    assert np.all(keep), (i, int(keep.sum()), n)
    # The total chord bound of 0.0372 may fail for two moved rows
    # only if one is above 0.0186 and the other is above 0.0107.
    return rays, rays[~close(186, 10000)], rays[~close(107, 10000)]


def check_exceptions(exceptions, tail, matrix):
    x = np.vstack(exceptions).astype(object)
    y = np.vstack(tail).astype(object)
    xg, yg = x @ matrix, y @ matrix
    nx, ny = (xg*x).sum(1), (yg*y).sum(1)
    for row, form, size in zip(x, xg, nx):
        same = (y == row).all(axis=1)
        assert same.sum() == 1
        dots = 2*(y[~same] @ form)
        assert np.all((dots <= 0) | (dots*dots <= size*ny[~same]))
    print(f'Checked {len(x)} exceptional rays against {len(y)} large displacements')



def run(args, lib):
    g, jobs, heights, lengths, near = geometry()
    matrix = np.zeros((45, 45), np.int64)
    matrix[:44, :44], matrix[44, 44] = g, UNIT
    needed = set(MOVED).union(*near.values())
    todo = {j: jobs[j] for j in sorted(needed)}
    shells = dict(old.shells(45, g, 324, UNIT, todo, args))
    print(f'Recovered {len(shells)} shells', flush=True)
    total = fixed = sum(v[2] for j, v in jobs.items() if j not in MOVED)
    assert [jobs[i][2] for i in MOVED] == [89596]*3
    assert [jobs[i][2] for i in (56, 57, 58)] == [4328]*3
    exceptions, tail = [], []
    for i in MOVED:
        valid, large, medium = verify_group(lib, i, shells, matrix, heights, lengths, near[i], args.workers)
        exceptions.append(large)
        tail.append(medium)
        total += len(valid)
        if args.save:
            np.save(Path(args.save)/f'rays-{i}.npy', valid)
        print(f'Family {i} certified {len(valid)}', flush=True)
    check_exceptions(exceptions, tail, matrix)
    assert total == 7668879
    assert json.loads((HERE/'claims.json').read_text()) == [
        dict(dimension=45, fixed=fixed, adjusted=total-fixed, lower_bound=total,
             comparison=7656159, gain=total-7656159)]
    print(f'45D verified {total:,} points', flush=True)
    return total


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache')
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--cxx', default='g++')
    parser.add_argument('--save')
    args = parser.parse_args()
    assert args.workers > 0
    if args.save:
        Path(args.save).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/'contacts.so'
        subprocess.run([args.cxx, '-O3', '-march=native', '-fopenmp', '-std=c++17',
                        '-fPIC', '-shared', str(HERE/'contacts.cpp'), '-o', str(binary)], check=True)
        lib = ctypes.CDLL(str(binary))
        lib.project.restype = lib.check.restype = None
        run(args, lib)
