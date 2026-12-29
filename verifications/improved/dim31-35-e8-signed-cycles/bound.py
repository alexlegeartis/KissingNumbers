#!/usr/bin/env python3
"""Check sharp conditional bounds with unrestricted signs or with whole words."""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np


V = run_path(str(Path(__file__).with_name('verify.py')))
E7, BLOCK, require = V['E7'], V['BLOCK'], V['require']
# Cycle and heavy line (zero based) -> exceptional words that charge this cycle.
# The two indices in the 35D entry share a three-way conflict with one edge.
MARKS = {
    31: {(927, 2): (5,), (1144, 2): (1,), (1144, 6): (1,), (1151, 5): (5,),
         (1180, 3): (0,), (1180, 5): (0,), (1704, 5): (2,)},
    34: {},
    35: {(500, 3): (3, 4), (969, 3): (5,), (969, 7): (5,)},
}
# A weighted sum of pair inequalities in units of four points.
WEIGHTS = {
    31: [(2, 3, 1), (2, 4, 1), (3, 4, 3)],
    34: [(0, 1, 2), (1, 4, 2), (4, 2, 2), (2, 3, 2), (3, 0, 2)],
    35: [(0, 1, 2), (0, 2, 2), (1, 2, 2), (3, 4, 2)],
}
# Whole-word lower bounds. Choose these exceptional words and omit the others.
KEEP = {31: [3], 34: [0, 2], 35: [0, 3]}


def clique(heavy, roots):
    # Hold the signs of the edge fixed. A simultaneous block flip covers
    # every other representative. Only four-root words use marked cycles.
    signs = np.array(list(product((-1, 1), repeat=4)), dtype=np.int32)
    candidates = []
    for r in roots:
        lifts = (signs[:, :, None]*r).reshape(-1, 32)
        candidates.append(lifts[lifts @ heavy.ravel() > 16])
    if not all(map(len, candidates)):
        return False
    if len(candidates) == 1:
        return True
    a, b = candidates
    return (a @ b.T > 16).any()


def capacity(d, full, rare, groups, reps):
    # Remove all exceptional words. On each heavy line the remaining
    # candidate edges must be compatible with every full word.
    dots = abs(reps @ reps.T)
    light = [dots[:, col] for col in full[:, :4].T]
    marks = MARKS[d].copy()
    total = 0
    for number, ring in enumerate(E7['cycles']()):
        i = next(i for i, v in enumerate(ring[0]) if BLOCK['weight'](v) == 2)
        lifts = groups[i][ring[0][i]]
        rays = lifts[:len(lifts)//2]
        if not len(rays):
            continue
        allowed = np.zeros((len(rays), len(ring)), dtype=np.int32)
        heavy_dots = abs(rays @ reps.T)[:, full[:, i]]
        for e, row in enumerate(ring):
            j, k = [p for p in range(4) if p != i and row[p]]
            if not len(groups[j][row[j]]) or not len(groups[k][row[k]]):
                continue
            other = light[j][row[j]] + light[k][row[k]]
            test = other > 8
            allowed[:, e] = (heavy_dots[:, test] + other[test] <= 16).all(1)
        patterns = E7['matchings'](len(ring))
        sizes = (allowed @ patterns.T).max(1)
        total += 8*int(sizes.sum())
        for line, ray in enumerate(rays):
            ids = marks.pop((number, line), None)
            if ids is None:
                continue
            require(not rare[list(ids), 4].any(), 'tail in marked clique')
            for e in np.flatnonzero(allowed[line]):
                rest = allowed[line].copy()
                rest[e] = 0
                if (patterns @ rest).max() != sizes[line]-1:
                    continue
                edge = reps[ring[e]].copy()
                edge[i] = ray
                if clique(edge, reps[rare[list(ids), :4]]):
                    break
            else:
                raise ValueError(f'no essential edge and clique in {number}, {line}')
    require(not marks, 'missing charged cycle')
    return total


def check(d):
    words = V['read'](d)
    full, rare = words[words[:, 5] == 255], words[words[:, 5] != 255]
    alphabet = BLOCK['alphabet']()
    last = [g[g @ E7['NORMAL'] == 0] for g in alphabet] if d == 31 else alphabet
    reps = np.array([g[0] for g in alphabet], dtype=np.int32)
    cap = capacity(d, full, rare, [alphabet]*3 + [last], reps)
    maximum = sum(abs(reps[c] @ reps[c].T) for c in rare[:, :4].T)
    if d != 31:
        tail = np.array([[0]*(d-32)] + V['LINES'][d], dtype=np.int32)[rare[:, 4]]
        maximum += abs(tail @ V['BASE']['PACKETS']['METRIC'][d] @ tail.T)
    weights = np.full(len(rare), 16)
    for ids in MARKS[d].values():
        weights[list(ids)] -= 8
    coeff = weights.copy()
    gain = 0
    for i, j, w in WEIGHTS[d]:
        require(i != j and w > 0 and maximum[i, j] > 16, 'missing conflict')
        coeff[[i, j]] -= 4*w
        gain += 4*w
    require(not coeff.any(), 'unbalanced inequality')
    base = {31: 16398, 34: 24132, 35: 24396}[d] + 16*len(full) + cap
    signed = V['build'](d)[0]['lower_bound']
    require(signed == base + gain, 'conditional upper bound')
    chosen = rare[KEEP[d]].copy()
    chosen[:, 5] = 255
    whole = V['build'](d, np.vstack((full, chosen)))[0]['lower_bound']
    # The gains attainable with whole exceptional words are bounded by
    # the maximum of the linear objective on binary conflict-free choices.
    binary = np.array(list(product((0, 1), repeat=len(rare))))
    valid = ((binary @ np.tril(maximum > 16, -1))*binary).sum(1) == 0
    require(whole == base + int((binary[valid] @ weights).max()), 'whole-word bound')
    print(f'PASS  {d}D  fixed words plus cycle capacity {base}  '
          f'whole optimum {whole}  unrestricted signs {signed}  gain {signed-whole}', flush=True)


if __name__ == '__main__':
    for dim in V['BEFORE']:
        check(dim)
