"""Verify the A3 construction of 7,669,363 points in dimension 45."""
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
PREVIOUS = HERE.parent / 'dim45-three-new-shells'
spec = importlib.util.spec_from_file_location('d4', PREVIOUS / 'verify.py')
d4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d4)
old, UNIT, SCALE = d4.old, d4.UNIT, d4.SCALE
MOVED = range(20, 35)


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

    rows = json.loads((HERE/'families45.json').read_text())
    assert len(rows) == 61
    assert all(len(row) == 4 and all(type(x) is int for x in row) for row in rows)
    families = [(i, r, h) for i, r, h, group in rows]
    assert len({(i, r) for i, r, h in families}) == 61
    assert [j for j, row in enumerate(rows) if row[3] in (5, 6, 7)] == list(MOVED)
    jobs, lengths, near = {}, {}, {i: {} for i in MOVED}
    for j, (i, r, h) in enumerate(families):
        assert 0 <= i < 324 and 0 < r <= 72 and type(h) is int
        lengths[j] = SCALE**2*r + h*h
        assert lengths[j] <= 72*SCALE**2 and pop(i, r) > 0
        jobs[j] = (res[i], r, pop(i, r))

    # Forget the fourth D4 normal. Its perpendicular component has
    # squared length 3, and the recovered scalar height is labels[i,3]/54 mod 6.
    groups, populations = {}, {}
    for j, (i, r, h, group) in enumerate(rows):
        assert h % SCALE == 0
        z = h // SCALE
        assert (54*z - labels[i, 3]) % 324 == 0
        label = (2*labels[i, :3] - 54*z*np.array([2, 1, 1])) % 648
        key = (tuple(label), r + z*z)
        assert groups.setdefault(group, key) == key
        populations[group] = populations.get(group, 0) + jobs[j][2]
    assert len(set(groups.values())) == len(groups) == 16
    assert [populations[j] for j in sorted(groups)] == [
        6656040, 1161, *([9072]*3), *([133272]*3), 256, 216,
        *([188568]*3), *([6318]*3)]

    for j, (i, r, h) in enumerate(families):
        for k, (l, s, t) in enumerate(families):
            if k in MOVED and j not in MOVED:
                continue
            d = difference(i, l)[1] if j != k else 72
            # At the next distance the product decreases by 12 D².
            assert (r+s-d) % 2 == 0
            peak = (r+s-d)//2
            a = peak*SCALE**2 + h*t
            q = lengths[j]*lengths[k]
            if j not in MOVED:
                assert old.le(2*a, q)
            elif k in MOVED:
                assert old.le(1000*a, 474**2*q)
            elif not old.le(1000*a, 487**2*q):
                assert old.le(1000*(a-12*SCALE**2), 487**2*q)
                near[j][k] = peak
    assert sum(job[2] for job in jobs.values()) == 7669363
    return metric, jobs, [h for i, r, h in families], lengths, near


def edges(lib, forms, body, peak, workers):
    # Allocate enough columns for most of the high-degree lists on the first pass.
    assert forms.dtype == body.dtype == np.int16
    assert forms.shape[1] == body.shape[1] == 44
    n = len(forms)
    width = 192 if len(body) > 40000 else 32
    degree = np.empty(n, np.int32)
    while True:
        entries = np.empty((n, width), np.int32)
        maximum = lib.contacts(n, len(body), d4.ptr(forms), d4.ptr(body), 27*peak,
                               width, d4.ptr(entries), d4.ptr(degree), workers)
        if maximum <= width:
            break
        width = maximum
    values = entries[np.arange(width) < degree[:, None]]
    return degree, values


def verify_group(lib, i, shells, matrix, heights, lengths, near, workers):
    x = shells[i]
    n = len(x)
    forms = x @ matrix[:44, :44]
    assert not (forms % 324).any() and np.abs(forms).max() <= 32400
    small = np.ascontiguousarray(forms//324, dtype=np.int16)
    links = {j: edges(lib, small, shells[j], peak, workers)
             for j, peak in near.items()}
    rays = d4.propose(lib, i, shells, heights, matrix, links, workers, small, near)
    # Entries of matrix are bounded by 8748 and of rays by 10^12.
    g = rays @ matrix
    assert np.abs(g[:, :44]).max() <= 10**12
    assert np.abs(g[:, 44]).max() <= 10**13
    norms = (g.astype(object)*rays).sum(axis=1)
    assert min(norms) > 0
    roots = np.array([isqrt(u) for u in norms], dtype=np.int64)
    dots = (g[:, :44]*x).sum(axis=1).astype(object)*SCALE + g[:, 44].astype(object)*heights[i]
    assert min(dots) > 0

    # For normalized rays u and anchors v, require u·v >= 1 - (13/1000)^2/2.
    assert np.all((2000000*dots)**2 >= (2000000-169)**2 * (UNIT*lengths[i]) * norms)
    keep = np.ones(n, dtype=np.int32)
    rows = np.arange(n, dtype=np.int32)
    products = 0
    for j, (counts, indices) in links.items():
        offsets = d4.prefix(counts)
        assert len(indices) == offsets[-1] and indices.dtype == np.int32
        lib.check(len(rows), d4.ptr(g), d4.ptr(roots), d4.ptr(rows), d4.ptr(offsets),
                  d4.ptr(indices), d4.ptr(shells[j]), ctypes.c_int64(heights[j]),
                  ctypes.c_int64(isqrt(UNIT*lengths[j])), d4.ptr(keep), workers)
        products += len(indices)
    assert np.all(keep), (i, int(keep.sum()), n)
    print(f'Family {i} certified {n} rays after {products} direct products', flush=True)
    return rays


def run(args, lib):
    g, jobs, heights, lengths, near = geometry()
    matrix = np.zeros((45, 45), np.int64)
    matrix[:44, :44], matrix[44, 44] = g, UNIT
    needed = set(MOVED).union(*near.values())
    # Use class and radius as a stable cache key, separated from earlier replays.
    rows = json.loads((HERE/'families45.json').read_text())
    ids = {10000+100*rows[j][0]+rows[j][1]: j for j in sorted(needed)}
    todo = {k: jobs[j] for k, j in ids.items()}
    shells = {ids[k]: v for k, v in old.shells(45, g, 324, UNIT, todo, args)}
    print(f'Recovered {len(shells)} shells', flush=True)
    total = fixed = sum(v[2] for j, v in jobs.items() if j not in MOVED)
    for i in MOVED:
        valid = verify_group(lib, i, shells, matrix, heights, lengths, near[i], args.workers)
        total += len(valid)
        if args.save:
            np.save(Path(args.save)/f'rays-{i}.npy', valid)
    assert total == 7669363 and total-fixed == 399816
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
                        '-fPIC', '-shared', str(PREVIOUS/'contacts.cpp'), '-o', str(binary)], check=True)
        lib = ctypes.CDLL(str(binary))
        lib.project.restype = lib.check.restype = None
        run(args, lib)
