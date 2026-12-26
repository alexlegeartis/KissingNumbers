"""Verify the integer changes to the affine and D4 family constructions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'dim41-45-tilted-exchanges'
spec = spec_from_file_location('tilted', OLD / 'verify.py')
old = module_from_spec(spec)
spec.loader.exec_module(old)

BASE = {41: 1460074, 43: 2921627, 44: 4940965, 45: 7656010}
PINS = {
    old.AFF / 'configuration_42.npz': '3aefb185461e52af9de83eace3b44b7f2f11171ada39da821a2fcb55b4a85713',
    OLD / 'change43.npz': '2aec5c7b62d99eaef86710176f04c3b74dd62f491014f64a71981c50e1f1a104',
    OLD / 'change45.npz': '19e235cf3e6e13773229f0624b01a66e9f54ebb56152f437170ac5edcac441b8',
    **{OLD / name: value for name, value in old.DIGESTS.items()},
}


def retain(x, removed):
    if not len(removed):
        return x
    # Require every deletion to exist exactly once in this family.
    keys = set(map(tuple, removed))
    keep = np.array([tuple(v) not in keys for v in x])
    assert len(removed) == len(keys) == int((~keep).sum())
    return x[keep]


def maxima(forms, x, pool):
    # Bound every signed partial sum before using machine integers.
    assert max(map(int, abs(forms).sum(1))) * int(abs(x).max()) < 2**63
    p = forms.astype(np.int64)
    def block(i):
        return np.maximum.reduce([(p[i:i+16] @ x[j:j+16384].T).max(1)
                                  for j in range(0, len(x), 16384)])
    return np.concatenate(list(pool.map(block, range(0, len(p), 16))))


def against_individuals(rays, metric, norms, fixed):
    f = fixed.astype(object)
    lengths = ((f @ metric) * f).sum(1)
    assert min(lengths) > 0
    for i, row in enumerate(rays.astype(object) @ metric @ f.T):
        assert all(old.le(2*p, norms[i]*q) for p, q in zip(row, lengths))


def projection(g, residues, r, heads, scale):
    # All selected families except the recentered one come directly from 42D.
    assert scale == 24 and not ((residues @ g) % 3).any()
    h = heads[:, 2].copy()
    keep = ((r == 18) | ((r == 16) & (abs(h) == 24)) |
            ((r == 14) & (abs(h) == 12)) |
            ((r == 12) & ((heads*heads).sum(1) < scale**2)) | (r == 10))
    selected = np.flatnonzero(keep)
    assert len(selected) == 150 and not keep[38] and r[38] == 12
    before = heads @ heads.T
    after = 2*np.outer(h, h)
    residue = 2*residues @ g @ residues.T
    def cutoff(P, i, j):
        u = int(scale**2*r[i] + P[i, i])
        v = int(scale**2*r[j] + P[j, j])
        return (isqrt(9*u*v) - 6*int(P[i, j])) // scale**2
    for k, i in enumerate(selected):
        for j in selected[:k+1]:
            bound = cutoff(before, i, j)
            assert cutoff(after, i, j) >= bound - (bound - int(residue[i, j])) % 18
    h[38] = 0
    return h[:, None], selected


def affine(dim, patch, args, pool):
    data = np.load(old.AFF / f'configuration_{max(dim, 42)}.npz')
    g, c, r, w = (data[key].astype(np.int64)
                  for key in ('gram', 'residues', 'radii', 'populations'))
    scale = int(data['denominator'])
    metric = np.zeros((dim, dim), np.int64)
    metric[:40, :40] = g
    metric[40:, 40:] = np.eye(dim-40, dtype=np.int64)*(6 if dim == 41 else 3)
    rays = old.bounded(patch['rays'], 10**13)
    if dim == 41:
        heads, indices = projection(g, c, r, data['heads'].astype(np.int64), scale)
        groups = old.bounded(patch['groups'], len(c)-1)
        removed = old.bounded(patch['remove'], 32767)
        assert groups.shape == (len(removed),) and np.isin(groups, indices).all()
        single = {38: (c[38], 12, int(w[38]))}
        (_, x), = old.shells(41, g, 3, 3, single, args)
        special = np.column_stack((x.astype(np.int64), np.zeros(len(x), np.int64)))
        assert len(special) == 495
        count = int(w[indices].sum()) + len(special) - len(removed)
        rays = np.vstack((rays, special))
    else:
        new = np.load(OLD / 'parent43.npz')
        heads = new['heads']
        indices = np.arange(len(c))
        body = np.vstack((data['tiny_bodies'], new['additional_bodies'])).astype(object)
        pure = np.delete(new['pure'], 4, axis=0).astype(object)
        fixed = np.vstack((
            np.column_stack((int(data['tiny_denominator'])*body, new['tiny_heads'])),
            np.column_stack((np.zeros((len(pure), 40), object), pure)),
            np.load(OLD / 'change43.npz')['rays']))
        count = int(w.sum()) + len(fixed)
        assert count == BASE[43] - 1
    norms = old.pairwise(rays, metric)
    if dim == 43:
        against_individuals(rays, metric, norms, fixed)
    forms = rays[:, :40].astype(object) @ g
    jobs = {j: (c[j], int(r[j]), int(w[j])) for j in indices}
    for j, x in old.shells(dim, g, 3, 3, jobs, args):
        if dim == 41:
            x = retain(x, removed[groups == j])
        if not len(x):
            continue
        p = maxima(forms, x, pool)
        h = heads[j].astype(object)
        q = 3*scale**2*int(r[j]) + h @ metric[40:, 40:] @ h
        offset = rays[:, 40:].astype(object) @ metric[40:, 40:] @ h
        for i, v in enumerate(p):
            assert old.le(2*(scale*int(v)+offset[i]), q*norms[i]), (dim, j, i)
    return count


def section45(patch, args, pool):
    sec = np.load(old.SEC / 'section.npz')
    b, n, g, res = (sec[k].astype(np.int64) for k in ('basis', 'normals', 'gram', 'residues'))
    metric = np.zeros((45, 45), np.int64)
    metric[:44, :44], metric[44, 44] = b @ g @ b.T, 8748
    adj = np.rint(324*np.linalg.inv(n @ g @ n.T)).astype(np.int64)
    assert np.array_equal(adj @ n @ g @ n.T, 324*np.eye(4, dtype=int))
    profiles = np.array(list(product(range(-4, 5), repeat=4)), dtype=np.int64)
    labels, ids = np.unique((profiles @ adj) % 324, axis=0, return_inverse=True)
    index = {tuple(c): i for i, c in enumerate(labels)}
    assert len(index) == 324 and not ((res @ b + labels @ n) % 324).any()
    costs = np.full(324, 10000)
    np.minimum.at(costs, ids.ravel(), ((profiles @ adj)*profiles).sum(1))
    low = 72 - costs//27
    opposite = [index[tuple(-x % 324)] for x in labels]
    _, orbit = np.unique(np.minimum(opposite, np.arange(324)), return_inverse=True)
    # The same four calibrated populations as the inherited 45D verification.
    f = np.load(old.D4 / 'families.npz')
    counts = f['affine_counts'].astype(object) @ [1, 0, 20, 20, 148]
    parent = json.loads((OLD / 'parent45.json').read_text())
    scale = parent['denominator']
    jobs = {}
    for j, (label, r, h) in enumerate(parent['families']):
        i = index[tuple(label)]
        offset = int(r-low[i])
        assert offset in (0, 24)
        jobs[j] = (res[i], r, int(counts[orbit[i]+(164 if offset else 0)]))
    previous = np.load(OLD / 'change45.npz')
    fixed = np.vstack(([e['ray'] for e in parent['tilted']], previous['rays']))
    size = sum(w for _, _, w in jobs.values()) + len(fixed) - len(previous['remove'])
    assert size == BASE[45]
    rays = old.bounded(patch['rays'], 10**13)
    groups = old.bounded(patch['groups'], len(jobs)-1)
    removed = old.bounded(patch['remove'], 32767)
    assert groups.shape == (len(removed),) and groups.min() >= 0
    norms = old.pairwise(rays, metric)
    against_individuals(rays, metric, norms, fixed)
    forms = rays[:, :44].astype(object) @ metric[:44, :44]
    for j, x in old.shells(45, metric[:44, :44], 324, 8748, jobs, args):
        if j == 13:
            x = retain(x, previous['remove'])
        x = retain(x, removed[groups == j])
        if not len(x):
            continue
        p = maxima(forms, x, pool)
        _, r, h = parent['families'][j]
        q = 8748*(r*scale**2 + h*h)
        for i, v in enumerate(p):
            value = scale*int(v) + 8748*h*int(rays[i, 44])
            assert old.le(2*value, q*norms[i]), (45, j, i)
    return size - len(removed)


def eliminate(a, rhs=None):
    """Fraction-free elimination. Positive pivots certify a symmetric form."""
    n = len(a)
    m = a.copy() if rhs is None else np.column_stack((a, rhs))
    prev = 1
    for i in range(n):
        pivot = m[i, i]
        assert pivot > 0
        block = m[i+1:, i+1:]*pivot - m[i+1:, i:i+1]*m[i, i+1:]
        m[i+1:, i+1:] = block // prev
        prev = pivot
    if rhs is None:
        return
    x = np.empty_like(rhs)
    for i in reversed(range(n)):
        x[i] = (prev*m[i, n:] - m[i, i+1:n] @ x[i+1:]) // m[i, i]
    assert np.array_equal(a @ x, prev*rhs)
    return x.T


def rotate(rays, skew, metric):
    # For rows, A = M K / D and R = (2I+A)(2I-A)^(-1).
    m = metric.astype(object)
    den = 10**14
    assert skew.shape == m.shape and np.array_equal(skew, -skew.T)
    a = m @ skew.astype(object)
    assert not (a @ m + m @ a.T).any()
    # The operator norm of R-I is at most that of A, strictly below 3/250.
    eliminate((3*den)**2*m - 250**2*(a @ m @ a.T))
    eye = 2*den*np.eye(len(a), dtype=object)
    return eliminate((eye-a).T, (rays @ (eye+a)).T)


def geometry44():
    p = np.load(old.D4 / 'ambient.npz')
    f = np.load(old.D4 / 'families.npz')
    g, n = p['gram'].astype(np.int64), p['normals'].astype(np.int64)
    lines = (OLD / 'frame.txt').read_text().splitlines()
    b = np.array([list(map(int, x.split()[2:])) for x in lines if x.startswith('B ')])
    assert b.shape == (44, 48) and not (b @ g @ n.T).any()
    metric = b @ g @ b.T
    frame = np.vstack((b, n))
    inv = np.rint(324*np.linalg.inv(frame)).astype(np.int64)
    assert np.array_equal(inv @ frame, 324*np.eye(48, dtype=int))
    group = {tuple([0]*48)}
    for t in inv:
        if tuple(t % 324) in group:
            continue
        base = np.array(list(group))
        k = 1
        while tuple((k*t) % 324) not in group:
            group.update(map(tuple, (base+k*t) % 324))
            k += 1
    residues = {a[44:]: np.array(a[:44]) for a in group}
    assert len(residues) == len(group) == 324
    pops = {(tuple(l), int(r)//27): int(w) for l, r, w in
            zip(f['labels'], f['radii'], f['populations'])}
    families = json.loads((OLD / 'parent44.json').read_text())['families']
    jobs = {j: (residues[tuple(l)], r, pops.pop((tuple(l), r)))
            for j, (l, r, h) in enumerate(families)}
    assert not pops and jobs[7][1] == 72 and all(h == 0 for l, r, h in families)
    # The normal representative bounds every core-to-outer product by 0.48687.
    normal_metric = n @ g @ n.T
    profiles = np.array(list(product(range(-4, 5), repeat=4)), dtype=np.int64)
    adj = np.rint(324*np.linalg.inv(normal_metric)).astype(np.int64)
    assert np.array_equal(adj @ normal_metric, 324*np.eye(4, dtype=int))
    costs = ((profiles @ adj)*profiles).sum(1)
    for j, (label, r, _) in enumerate(families):
        if j != 7:
            match = np.all((profiles @ adj + families[7][0] - label) % 324 == 0, axis=1)
            cost = int(costs[match].min())
            assert (100000*(27*r+cost))**2 <= (97374*27)**2*72*r
    return metric, jobs


def section44(patch, args):
    metric, jobs = geometry44()
    rays = old.bounded(patch['rays'], 10**14)
    old.pairwise(rays, metric)
    rotated = rotate(rays, old.bounded(patch['skew'], 10**15), metric)
    for j, x in old.shells(44, metric, 324, 8748, jobs, args):
        for ray in (rotated if j == 7 else rays):
            old.long_test(ray, metric, x, 8748*jobs[j][1])
    return sum(w for _, _, w in jobs.values())


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dimensions', nargs='*', type=int)
    parser.add_argument('--cache', help='Directory for reusable enumeration files')
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--cxx', default='g++')
    args = parser.parse_args()
    assert args.workers > 0
    for path, digest in PINS.items():
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    claims = json.loads((HERE / 'claims.json').read_text())
    assert [r['dimension'] for r in claims] == list(BASE)
    for dim in args.dimensions or BASE:
        print(f'Checking {dim}D', flush=True)
        patch = np.load(HERE / f'gain{dim}.npz', allow_pickle=False)
        assert patch['rays'].shape[1] == dim
        with ThreadPoolExecutor(args.workers) as pool:
            if dim in (41, 43):
                retained = affine(dim, patch, args, pool)
            elif dim == 44:
                retained = section44(patch, args)
            elif dim == 45:
                retained = section45(patch, args, pool)
            else:
                parser.error('Choose 41, 43, 44 or 45')
        added = len(patch['rays'])
        total = retained + added
        gain = total - BASE[dim]
        assert gain > 0 and dict(dimension=dim, retained=retained, added=added,
                                 lower_bound=total, comparison=BASE[dim], gain=gain) in claims
        print(f'PASS {dim}D {total:,} (+{gain})', flush=True)


if __name__ == '__main__':
    main()
