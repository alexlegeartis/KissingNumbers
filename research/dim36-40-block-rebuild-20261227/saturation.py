"""Exclude every further norm-32 point of (2 E8)^4 plus 2 D4 for the E8 witness."""
from itertools import combinations, permutations, product
from runpy import run_path
import sys

import numpy as np

from verify_e8 import BASE, build, lines, packets, require


def mixed_pairs(core, low, weight, roots, heavy):
    # For each ordered support, rule out pairs covered by a two-block
    # product or by a triangle with the same heavy label.
    pairs = []
    for i, j in permutations(range(4), 2):
        ok = np.ones((len(heavy), len(roots)), dtype=bool)
        for a, b in set(map(tuple, core[:, [i, j]])):
            if weight[a] == weight[b] == 2:
                ok &= low[heavy[:, None], a] + low[roots, b] <= 16
            elif weight[a] == 2 and weight[b] == 1:
                ok[heavy == a] &= low[roots, b] == 0
        for x, y in zip(*np.where(ok)):
            w = [0] * 4
            w[i], w[j] = heavy[x], roots[y]
            pairs.append(w)
    require(len(pairs) == 480, "mixed pairs")
    return np.array(pairs)


def uncovered(candidates, tail, rows, bounds):
    # Test the products with the largest tail contribution first.
    limits = 16 - rows[:, 4:] @ tail
    order = np.argsort(limits, kind="stable")
    for start in range(0, len(order), 16):
        ids = order[start:start+16]
        dots = sum(bounds[a[:, None], b] for a, b in zip(candidates.T, rows[ids, :4].T))
        candidates = candidates[(dots <= limits[ids]).all(axis=1)]
        if not len(candidates):
            break
    return len(candidates)


def main():
    shell = run_path(str(BASE.parent / "dim32-34-e8-tournaments" / "saturation.py"))
    # The parent three-root enumerator imports its sibling verify.py.
    sys.path.insert(0, str(BASE))
    try:
        triples = run_path(str(BASE / "pool.py"))["triples"]
    finally:
        sys.path.pop(0)
    groups = packets["E8"]["alphabet"]()
    low = shell["local_bounds"](groups)
    weight = packets["WEIGHT"]
    roots, heavy = np.flatnonzero(weight == 1), np.flatnonzero(weight == 2)
    rows = np.array(build(), dtype=np.int32)
    core = rows[(rows[:, 4:] == 0).all(axis=1), :4]
    shell["check_shell"](groups, set(map(tuple, core.tolist())), weight, 256)
    # This also excludes local vectors of squared norm 24 or 32 at any tail.
    tails = np.array([v for v in product(range(-4, 5, 2), repeat=4)
                      if sum(v) % 4 == 0 and 0 < sum(x*x for x in v) <= 32])
    norms = (tails * tails).sum(axis=1)
    require([int(np.sum(norms == n)) for n in (8, 16, 24, 32)] == [24, 24, 96, 24]
            and len(tails) == 168, "tail norms")
    poles = rows[(rows[:, :4] == 0).all(axis=1), 4:]
    require(np.all((tails[norms >= 24] @ poles.T).max(axis=1) > 16), "large tails")
    single = np.eye(4, dtype=int)[:, None, :] * heavy[None, :, None]
    pairs = np.zeros((6, len(roots), len(roots), 4), dtype=int)
    for t, (i, j) in enumerate(combinations(range(4), 2)):
        pairs[t, :, :, i] = roots[:, None]
        pairs[t, :, :, j] = roots
    small = np.vstack([single.reshape(-1, 4), pairs.reshape(-1, 4)])
    for tail in tails[norms == 16]:
        frame = rows[(rows[:, 4:] == tail).all(axis=1)]
        require(not uncovered(small, tail, frame, low), "norm-16 tail")
    print("PASS  All tails of squared norms 16, 24 and 32 are covered.")

    # For a fixed lift of a light label, the maximum against any local
    # product does not depend on the sign. Keep all 16 heavy lifts separate.
    v = np.concatenate(groups).astype(np.int32)
    cuts = np.cumsum([0] + list(map(len, groups)))[:-1]
    exact = np.maximum.reduceat(v @ v.T, cuts, axis=1)
    require(np.array_equal(exact[cuts[roots]], low[roots]), "root maxima")
    root_words = triples(core, low.T, roots, weight)
    require(len(root_words) == 162274, "three-root filter")
    mixed = mixed_pairs(core, low, weight, roots, heavy)
    expanded = np.repeat(cuts[mixed], 16, axis=0)
    expanded[np.repeat(weight[mixed] == 2, 16, axis=0)] += np.tile(np.arange(16), len(mixed))
    candidates = np.vstack([cuts[root_words], expanded])
    require(set(map(tuple, tails[norms == 8])) == {tuple(s*x for x in u)
            for u in lines() for s in (-1, 1)}, "short tails")
    require(set(map(tuple, rows)) == {tuple(w[:4]) + tuple(-w[4:]) for w in rows},
            "tail inversion symmetry")
    for u in lines():
        require(not uncovered(candidates, np.array(u), rows, exact), f"short tail {u}")
    # The norm-24 local shell includes the long vectors covered by the axes.
    n24 = sum(sum(x*x for x in v) == 24 for p in (0, 1)
              for v in shell["long_vectors"]((), p, 32))
    require(n24 == 6720, "local norm 24")
    size = 4858169280 + 24*(4*n24 + 12*2160*240 + 4*240**3)
    size += 24*(4*2160 + 6*240**2) + 96*4*240 + 24
    print(f"PASS  All {size:,} points of the 36D lattice shell covered.")


if __name__ == "__main__":
    main()
