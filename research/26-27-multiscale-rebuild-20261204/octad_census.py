"""Exact off-section prices for a uniform integer donor bank on Golay octads."""

import argparse
from itertools import combinations, product
import json
from multiprocessing import get_context
from pathlib import Path

import numpy as np

import paths  # Locate the shared authenticated inputs.
from native import load


def golay_octads():
    g = [sum(1 << ((j+i) % 23) for j in (0, 2, 4, 5, 6, 10, 11)) | (1 << 23)
         for i in range(12)]
    words = [0]
    for r in g:
        words.extend([r ^ word for word in words])
    assert len(set(words)) == 4096
    octads = [tuple(i for i in range(24) if w >> i & 1) for w in words if w.bit_count() == 8]
    assert len(octads) == 759
    return octads


def standard_bank(dim):
    roots = []
    for i, j in combinations(range(8), 2):
        for p, q in product((-8, 8), repeat=2):
            v = np.zeros(8, dtype=np.int16)
            v[i], v[j] = p, q
            roots.append(v)
    roots.extend(np.array([s for s in product((-4, 4), repeat=8) if s.count(-4) % 2 == 0],
                          dtype=np.int16))
    a = np.array(roots)
    assert a.shape == (240, 8)
    i, j = np.where(np.triu(a @ a.T == 64, 1))
    assert np.all((a[i]+a[j]) % 2 == 0)
    mids = np.unique((a[i]+a[j])//2, axis=0)
    t = np.array([s for s in product((-4, 0, 4), repeat=dim-24) if sum(q != 0 for q in s) == 2],
                 dtype=np.int16)
    axial = np.eye(dim-24, dtype=np.int16)*8
    axial = np.r_[axial, -axial]
    heads = np.eye(8, dtype=np.int16)*8
    h = [heads, -heads]
    for cols in combinations(range(8), 4):
        x = np.zeros((16, 8), dtype=np.int16)
        x[:, cols] = list(product((-4, 4), repeat=4))
        h.append(x)
    heads = np.concatenate(h)

    def cross(a, b):
        return np.c_[np.repeat(a, len(b), axis=0), np.tile(b, (len(a), 1))]

    v = np.unique(np.r_[np.pad(a, ((0, 0), (0, dim-24))), cross(mids, t),
                        cross(heads, axial), np.pad(2*t, ((0, 0), (8, 0)))], axis=0)
    assert np.all((v*v).sum(1) == 128)
    return v


def screen(i):
    supp = OCTADS[i]
    k = [*supp, *range(24, DIM)]
    outside = (BODY & MASK[i]) != BODY
    f_outside = (RATIONAL_BODY & MASK[i]) != RATIONAL_BODY
    projection, freq = np.unique(STOCK[outside][:, k], axis=0, return_counts=True)
    permutation = np.argsort((projection*projection).sum(1))[::-1]
    p, multiplicity = projection[permutation].astype(np.float32), freq[permutation]
    v = BANK.astype(np.float32)
    tally = np.zeros(len(v), dtype=np.int64)
    # Each multiply-add is exact since every partial sum has magnitude at
    # most 11*8*8. Multiplicity charges an actual row, not just its profile.
    for pos in range(0, len(p), 80):
        payable = v @ p[pos:pos+80].T > 64
        tally += payable @ multiplicity[pos:pos+80]
        v, tally = v[tally <= BUDGET], tally[tally <= BUDGET]
        if not len(v):
            break
    v = v.astype(np.int16)
    if f_outside.any():
        numer = FRACTION[f_outside][:, k]
        den = DEN[f_outside]
        assert np.max(abs(numer)) < 2**50 and np.max(den) < 2**50
        tally += (v.astype(np.int64) @ numer.T > 64*den).sum(1)
    already = set(map(tuple, STOCK[~outside][:, k]))
    new = np.array([tuple(x) not in already for x in v], dtype=bool) & (tally <= BUDGET)
    if new.any():
        np.savez_compressed(DEST / f'octad{i:03}.npz', directions=v[new], support=k,
                            outside_costs=tally[new])
    return dict(octad=i, support=list(supp), exterior_projected_normals=len(p),
                original_section=int((~outside).sum()+(~f_outside).sum()),
                new_directions=int(new.sum()))


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    global STOCK, FRACTION, DEN, DIM, OCTADS, MASK, BODY, RATIONAL_BODY, BANK, DEST, BUDGET
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dim', type=int, choices=(26, 27))
    p.add_argument('certificate', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--outside-budget', type=int, default=0)
    p.add_argument('--limit', type=int, default=759)
    p.add_argument('--workers', type=int, default=12)
    p.add_argument('--selection', choices=('lexical', 'hotspot-mix'), default='lexical')
    p.add_argument('--seed', type=int, default=17)
    a = p.parse_args()
    if not (1 <= a.limit <= 759 and 1 <= a.workers <= 126 and a.outside_budget >= 0):
        p.error('invalid limit, worker count, or exterior budget')
    DIM, DEST, BUDGET = a.dim, a.out, a.outside_budget
    DEST.mkdir(parents=True, exist_ok=True)
    _, STOCK, FRACTION, DEN = load(DIM, a.certificate)
    OCTADS = golay_octads()
    powers = 1 << np.arange(24, dtype=np.int64)
    MASK = np.array([sum(int(powers[j]) for j in s) for s in OCTADS], dtype=np.int64)
    BODY = (STOCK[:, :24] != 0) @ powers
    RATIONAL_BODY = (FRACTION[:, :24] != 0) @ powers
    BANK = standard_bank(DIM)
    chosen = list(range(a.limit))
    if a.selection == 'hotspot-mix':
        tail = (STOCK[:,24:]**2).sum(1)
        priority = []
        for m in MASK:
            inner = (BODY & m) == BODY
            equator = np.count_nonzero(inner & (tail == 0))
            mid = np.count_nonzero(inner & (tail == 32))
            population = int(inner.sum()+np.count_nonzero((RATIONAL_BODY & m) == RATIONAL_BODY))
            priority.append((960-4*equator+mid, int(mid), population))
        rank = sorted(range(759), key=lambda i: priority[i], reverse=True)
        half = a.limit//2
        rng = np.random.default_rng(a.seed)
        chosen = rank[:half] + rng.choice(rank[half:], a.limit-half, replace=False).tolist()
    result = []
    with get_context('fork').Pool(a.workers) as pool:
        for x in pool.imap_unordered(screen, chosen, chunksize=1):
            result.append(x)
    result.sort(key=lambda t: t['octad'])
    report = dict(dimension=DIM, bank_size=len(BANK), outside_budget=BUDGET,
                  octads=len(result), octads_with_donors=sum(r['new_directions']>0 for r in result),
                  donor_labels=sum(r['new_directions'] for r in result), details=result)
    (DEST/'census.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k: v for k,v in report.items() if k != 'details'}, sort_keys=True))


if __name__ == '__main__':
    main()
