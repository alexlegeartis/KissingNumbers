"""Exact effect of global E8 class relabeling on six complete-family lists."""
from pathlib import Path

import numpy as np
from sympy.combinatorics import Permutation, PermutationGroup


BASE = Path(__file__).resolve().parents[2] / "verifications/improved/dim41-46-p48-heads"
DATA = BASE / "data"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def action(geometry, ids, neg):
    """Eight simple reflections on antipodal pairs of classes."""
    a = geometry["A"].astype(np.int64)
    gram = a @ a.T // 4
    require(np.array_equal(4 * gram, a @ a.T) and np.all(gram.diagonal() == 2), "basis")
    digits = geometry["digits"].astype(np.int64)
    powers = geometry["powers"]
    mu = geometry["mu"]
    require(np.array_equal(digits @ powers, np.arange(6561)), "class numbering")
    for j in range(8):
        out = digits.copy()
        out[:, j] = (out[:, j] - digits @ gram[j]) % 3
        perm = out @ powers
        require(np.array_equal(perm[perm], np.arange(6561)) and
                np.array_equal(mu[perm], mu), "reflection")
        small = perm[ids]
        yield Permutation(np.searchsorted(ids, np.minimum(small, neg[small])).tolist())


def compositions(start, transversals):
    # Apply the deepest stabilizer first. SymPy multiplies permutations left to right.
    rows = start[None, :]
    for level in reversed(transversals):
        perms = np.array([p.array_form for p in level.values()], dtype=np.int16)
        rows = perms[:, rows].reshape(-1, rows.shape[1])
    return rows


def enumerate_43(generators, positions, population):
    group = PermutationGroup(generators)
    require(group.order() == 348364800, "order on pairs")
    levels = group.basic_transversals
    # Split the stabilizer chain to keep only small tables in memory.
    split, width = 0, 1
    for level in levels:
        if width * len(level) > 100000:
            break
        width *= len(level)
        split += 1
    suffix = compositions(positions, levels[split:])
    suffix, multiplicity = np.unique(np.sort(suffix, axis=1), axis=0, return_counts=True)
    prefix = compositions(np.arange(len(population)), levels[:split])
    hist = np.zeros(1 + len(positions) * int(population.max()), dtype=np.int64)
    require(len(positions) * int(population.max()) < 32768, "score range")
    for start in range(0, len(prefix), 128):
        values = population[prefix[start:start+128]].astype(np.int16)
        scores = np.zeros((len(values), len(suffix)), dtype=np.int16)
        for column in suffix.T:
            scores += values[:, column]
        for k in np.unique(multiplicity):
            part = scores[:, multiplicity == k]
            hist += k * np.bincount(part.ravel(), minlength=len(hist))
    lo, hi = np.flatnonzero(hist)[[0, -1]]
    require(hist.sum() == group.order() and (lo, hi, hist[lo]) == (147, 237, 24192),
            "43D histogram")
    return int(lo), int(hi), int(hist[lo])


def main():
    with np.load(DATA / "e8_geometry.npz") as source:
        g = dict(source)
    tiny = np.load(DATA / "population_table.npz")["tiny"].astype(np.int64)
    mu = g["mu"]
    neg = (-g["digits"] % 3) @ g["powers"]
    ids = np.flatnonzero((mu == 32) & (np.arange(len(mu)) < neg))
    require(len(ids) == 960 and np.array_equal(tiny[neg], tiny) and
            np.all(tiny[mu != 32] == 0), "antipodal populations")
    generators = list(action(g, ids, neg))
    x = g["digits"][ids]
    adjacency = np.zeros((960, 960), dtype=np.int64)
    for sign in (-1, 1):
        diff = ((x[:, None, :] + sign * x) % 3) @ g["powers"]
        adjacency += mu[diff] == 8
    require(np.array_equal(adjacency, adjacency.T) and np.all(adjacency.sum(1) == 84),
            "adjacency")
    for perm in generators:
        p = np.array(perm.array_form)
        require(np.array_equal(adjacency[p[:, None], p], adjacency), "action on adjacency")
    t = tiny[ids]
    centered = 960 * t - t.sum()
    require(t.sum() == 15120 and np.array_equal(adjacency @ centered, -12 * centered),
            "population eigenvector")
    for d in (41, 42, 43, 44, 45, 46):
        path = (BASE / "weyl43/configuration_43.npz" if d == 43 else DATA / f"candidate_{d}.npz")
        with np.load(path) as config:
            classes, radii, weights = [config[k] for k in ("classes", "r3", "weights")]
        require(np.all(np.isin(radii, [10, 12, 14, 16, 18])), "radii")
        require(np.all(weights[radii == 10] == tiny[classes[radii == 10]]) and
                np.all(weights[radii == 16] == 116235 - 40 * tiny[classes[radii == 16]]),
                "variable populations")
        if d == 43:
            require(not np.any(radii == 10), "43D complete families")
            labels = classes[radii == 16]
            require(len(labels) == 12 and np.all(mu[labels] == 32), "43D labels")
            pos = np.searchsorted(ids, np.minimum(labels, neg[labels]))
            lo, hi, count = enumerate_43(generators, pos, t)
            require(t[pos].sum() == lo and weights.sum() == 2916330, "43D maximum")
            print(f"43D  {weights.sum()-40*(hi-lo):,} to {weights.sum():,}  {count:,} maximizers")
            continue
        coeff = np.zeros(6561, dtype=np.int64)
        np.add.at(coeff, classes[radii == 10], 1)
        np.add.at(coeff, classes[radii == 16], -40)
        c = coeff[ids] + coeff[neg[ids]]
        z = 960 * c - c.sum()
        v = adjacency @ z
        require(np.array_equal(adjacency @ v, 24 * v), f"annihilator in {d}D")
        require(960 * (c @ t) == c.sum() * t.sum(), "constant contribution")
        print(f"{d}D  {weights.sum():,}  invariant  variable term {c @ t:,}")
    print("PASS  All six whole-family relabeling tests.")


if __name__ == "__main__":
    main()
