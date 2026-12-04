"""Exact signed exchange oracle for the grid certificate's blocker windows."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from multiprocessing import get_context
from pathlib import Path

import numpy as np


def load(p, max_cost):
    z = np.load(p / 'chart.npz', allow_pickle=False)
    stock, weights = z['stock'], z['weights']
    d = len(weights)
    stock_set = set(map(tuple, stock))
    rays, groups, by_vertex = [], defaultdict(list), [[] for _ in z['blockers']]
    names = sorted(p.glob('rays_*.txt'))
    if not names:
        raise ValueError(f'no grid shards in {p}')
    height = int((p/'grid.input').read_text().splitlines()[0].split()[1])
    assert len(names) == (height+1)**2
    for name in names:
        with name.open() as f:
            for s in f:
                x = tuple(map(int, s.split()))
                assert len(x) == d+1+x[d]
                if x[d] > max_cost or x[:d] in stock_set:
                    continue
                ids = x[d+1:]
                assert tuple(sorted(set(ids))) == ids and all(0 <= j < len(by_vertex) for j in ids)
                code = sum(1 << j for j in ids)
                groups[code].append(len(rays))
                rays.append(x[:d])
    m = np.asarray(rays, dtype=np.int64).reshape(-1, d)
    lens = (m*m*weights).sum(1)
    for mask in groups:
        t = mask
        while t:
            bit = t & -t
            by_vertex[bit.bit_length()-1].append(mask)
            t ^= bit
    return z, groups, by_vertex, m, lens, weights


def candidate_ids(mask):
    found = list(GROUPS.get(0, ()))
    sub = mask
    while sub:
        found.extend(GROUPS.get(sub, ()))
        sub = (sub-1) & mask
    return found


def find_clique(ids, target):
    v = RAYS[ids]
    n = NORMS[ids]
    dp = (v*WEIGHTS) @ v.T
    adjacent = (dp <= 0) | (4*dp*dp <= n[:, None]*n)
    matrix = [int.from_bytes(p, 'little') for p in
              np.packbits(adjacent, axis=1, bitorder='little')]

    def visit(options, picked):
        if len(picked) == target:
            return [ids[i] for i in picked]
        if options.bit_count() < target-len(picked):
            return None
        remaining, colours, choices = options, [], []
        c = 0
        while remaining:
            c += 1
            free = remaining
            while free:
                b = free & -free
                j = b.bit_length()-1
                choices.append(j)
                colours.append(c)
                remaining ^= b
                free = (free ^ b) & ~matrix[j]
        for j, c in zip(reversed(choices), reversed(colours)):
            if c < target-len(picked):
                break
            found = visit(options & matrix[j], [*picked, j])
            if found is not None:
                return found
            options ^= 1 << j
        return None

    return visit((1 << len(ids))-1, [])


def check_batch(masks):
    eligible = 0
    for mask in masks:
        ids = candidate_ids(mask)
        goal = mask.bit_count()+1
        if len(ids) < goal:
            continue
        eligible += 1
        ans = find_clique(ids, goal)
        if ans is not None:
            return eligible, (mask, ans)
    return eligible, None


def verify_changed(data, kept, added, ext_removed):
    w = data['weights']
    if ext_removed:
        if not bool(data['paid']):
            raise AssertionError('unpriced exterior deletion')
        removed = Counter(map(tuple, ext_removed))
        fixed = [q for q, m in zip(data['normals'], data['multiplicity'])
                 if removed[tuple(q)] < int(m)]
    else:
        fixed = data['normals']
    n = (added*added*w).sum(1)
    assert np.all(n > 0)
    gp = (added*w) @ np.asarray(fixed).T
    assert np.all((gp <= 0) | (gp*gp <= 4*n[:, None]))
    for b in (kept, added):
        g = (added*w) @ b.T
        scale = n[:, None]*(b*b*w).sum(1)
        ok = (g <= 0) | (4*g*g <= scale)
        if b is added:
            np.fill_diagonal(ok, True)
        assert np.all(ok)


def main():
    global GROUPS, RAYS, NORMS, WEIGHTS
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('run', type=Path)
    ap.add_argument('--max-cost', type=int, default=7)
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    if not 1 <= a.max_cost <= 10 or not 1 <= a.workers <= 126:
        ap.error('expected cost in 1..10 and workers in 1..126')
    grid_cap = int((a.run/'grid.input').read_text().splitlines()[0].split()[2])
    if a.max_cost > grid_cap:
        ap.error('window budget exceeds the grid blocker cap')
    data, GROUPS, by_v, RAYS, NORMS, WEIGHTS = load(a.run, a.max_cost)
    windows = set(GROUPS)
    # Two masks sharing a blocker may repay it only once. If their union is
    # within budget, consider *all* donors whose blockers lie in that union.
    for masks in by_v:
        short = [m for m in masks if m.bit_count() < a.max_cost]
        for x, y in combinations(short, 2):
            united = x | y
            if united.bit_count() <= a.max_cost:
                windows.add(united)
    sizes = Counter(mask.bit_count() for mask in windows)
    donor_sizes = Counter()
    for mask, rs in GROUPS.items():
        donor_sizes[mask.bit_count()] += len(rs)
    start = {'candidates_by_blocker_count': dict(sorted(donor_sizes.items())),
             'distinct_blocker_sets': len(GROUPS), 'windows_by_size': dict(sorted(sizes.items()))}
    print(json.dumps(start, sort_keys=True), flush=True)
    masks = sorted(windows, key=lambda x: (x.bit_count(), x))
    eligible, tested = 0, 0
    with get_context('fork').Pool(a.workers) as pool:
        for i, (n, res) in enumerate(pool.imap(check_batch, (masks[j:j+128]
                                                     for j in range(0, len(masks), 128)))):
            eligible += n
            if res is None:
                tested += len(masks[128*i:128*i+128])
                continue
            mask, ids = res
            stock, hold = data['stock'], data['immovable']
            movable = stock[len(hold):]
            kept = np.r_[hold, [v for j, v in enumerate(movable) if not (mask >> j) & 1]]
            ext = [v for j, v in enumerate(data['blockers'][len(movable):],
                                           start=len(movable)) if (mask >> j) & 1]
            added = RAYS[ids]
            verify_changed(data, kept, added, ext)
            total = int(data['outside']) + len(kept) - len(ext) + len(added)
            np.savez(a.run/'improvement.npz', section=np.r_[kept, added], exterior_omit=ext)
            print(json.dumps({'new_lower_bound': total, 'local_gain': len(ids)-mask.bit_count()}))
            return
    result = {**start, 'tested_windows': tested, 'clique_tests': eligible, 'gain': 0}
    print(json.dumps(result, sort_keys=True))
    (a.run/'result.json').write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
