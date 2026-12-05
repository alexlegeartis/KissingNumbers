"""Enumerate exact rational residual amplitudes on each native E8 frame."""

import argparse
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, lcm
from multiprocessing import get_context
from pathlib import Path

import numpy as np

import paths  # Locate the authenticated native input module.
from native import classify, load, projected_exterior


def magnitudes(k, target, largest, prefix=()):
    if target == 0:
        if prefix:
            yield prefix
        return
    if k <= 0:
        return
    for a in range(min(largest, int(target**.5)), 0, -1):
        yield from magnitudes(k-1, target-a*a, a, (*prefix, a))


def catalogue(d, hypot, support_cap):
    banks = []
    for pat in magnitudes(support_cap, hypot*hypot, hypot):
        if len(pat) == 1 or gcd(hypot, *pat) != 1:
            continue
        states = np.array(sorted(set(permutations(pat))))
        signs = np.array(list(product((-1, 1), repeat=len(pat))))
        a = (states[:, None, :]*signs).reshape(-1, len(pat))
        for cols in combinations(range(d), len(pat)):
            b = np.zeros((len(a), d), dtype=np.int16)
            b[:, cols] = a
            banks.append(b)
    if not banks:
        return np.empty((0, d), dtype=np.int16)
    x = np.concatenate(banks)
    keep = x[np.arange(len(x)), np.argmax(x != 0, axis=1)] > 0
    assert np.all((x*x).sum(1) == hypot*hypot)
    return x[keep].astype(np.float32)


def find(c):
    f = FRAMES[c]
    f = f[f[np.arange(len(f)), np.argmax(f != 0, axis=1)] > 0]
    assert f.shape == (8, 8) and np.array_equal(f @ f.T, 64*np.eye(8))
    e = np.zeros((D-16, D-16), dtype=np.int16)
    e[:8, :8] = f
    e[8:, 8:] = 8*np.eye(D-24, dtype=np.int16)
    norm = RES @ e.T
    rhs = 64-MAXIMA[c]
    notable = np.argsort(rhs.astype(float)/(np.linalg.norm(norm, axis=1)+.0001))
    result = []
    for h, rays in CATALOGUES:
        for a in range(0, len(rays), 8192):
            v = rays[a:a+8192]
            for k in range(0, len(notable), 48):
                sort = notable[k:k+48]
                ok = (abs(v @ norm[sort].astype(np.float32).T) <= h*rhs[sort]).all(1)
                v = v[ok]
                if not len(v):
                    break
            if len(v):
                nums = v.astype(np.int16) @ e
                if len(FRACTION):
                    ok = (abs(nums.astype(np.int64) @ FRACTION.T) <= 64*h*DEN).all(1)
                    nums = nums[ok]
                result.append(nums*(SCALE//h))
    if result:
        a = np.unique(np.concatenate(result), axis=0)
        return c, np.r_[a, -a]
    return c, np.zeros((0, D-16), dtype=np.int16)


def main():
    global FRAMES, D, RES, MAXIMA, CATALOGUES, FRACTION, DEN, SCALE
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dim', type=int, choices=(26, 27))
    p.add_argument('certificate', type=Path)
    p.add_argument('base_model', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--hypot', nargs='+', type=int, default=[3, 5])
    p.add_argument('--workers', type=int, default=14)
    a = p.parse_args()
    D = a.dim
    s, x, frac, den = load(D, a.certificate)
    j, k, w, FRAMES, loc, special, active, current = classify(s, x)
    with np.load(a.base_model, allow_pickle=False) as z:
        base = {n: z[n] for n in z.files}
    assert np.array_equal(base['active'], active) and np.array_equal(base['w'], w)
    RES, MAXIMA = projected_exterior(w, base['fixed'], j, k)
    FRACTION, DEN = (frac[:, k], den) if len(base['paid']) == 0 else (frac[:0, k], den[:0])
    CATALOGUES = [(h, catalogue(D-16, h, D-16 if h == 3 else 4)) for h in a.hypot]
    SCALE = lcm(*a.hypot)
    print('primitive line catalogues', [(h, len(v)) for h, v in CATALOGUES], 'scale', SCALE,
          'classes', len(active), flush=True)
    candidate_counts = Counter()
    rows, cls, is_old = [base['rows']*SCALE], [base['cls']], [base['old']]
    seen = [{tuple(q*SCALE) for q in base['rows'][base['cls'] == c]} for c in range(len(w))]
    with get_context('fork').Pool(a.workers) as pool:
        for i, (c, fresh) in enumerate(pool.imap_unordered(find, active, chunksize=1)):
            v = [q for q in fresh if tuple(q) not in seen[c]]
            if v:
                rows.append(np.array(v, dtype=np.int16)); cls.append(np.full(len(v), c, dtype=np.int16))
                is_old.append(np.zeros(len(v), dtype=bool))
            candidate_counts[len(v)] += 1
            if i % 16 == 0 or len(v):
                print('class', c, 'added', len(v), 'done', i+1, flush=True)
    base.update(rows=np.concatenate(rows), cls=np.concatenate(cls), old=np.concatenate(is_old), scale=SCALE)
    np.savez_compressed(a.output, **base)
    print('additional signed directions by class', dict(sorted(candidate_counts.items())), flush=True)


if __name__ == '__main__':
    main()
