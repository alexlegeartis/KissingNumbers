"""Bound one-block orthogonal projections of the 36D Coxeter–Todd witness."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


SOURCE = Path(__file__).resolve().parents[2] / "verifications/improved/dim36-ct-nonlocal"
sys.path.insert(0, str(SOURCE))
from verify import determinant, enumerate_short


def read_source():
    data = json.loads((SOURCE / "certificate.json").read_text())
    gram = np.array(data["gram_12"], dtype=np.int64)
    matrix = np.array(data["sublattice_matrix"], dtype=np.int64)
    assert gram.shape == matrix.shape == (12, 12)
    assert np.array_equal(gram, gram.T) and determinant(gram.tolist()) == 729
    assert np.array_equal(matrix @ gram @ matrix.T, 3 * gram)
    assert np.all((matrix @ gram) % 3 == 0)

    short = list(enumerate_short(gram.tolist()))
    points = np.array([(0,) * 12] + [row for row, _ in short], dtype=np.int64)
    norms = np.array([0] + [norm for _, norm in short])
    assert np.array_equal(norms, ((points @ gram) * points).sum(axis=1))
    assert dict(zip(*np.unique(norms, return_counts=True))) == {0: 1, 4: 756, 6: 4032, 8: 20412}
    first, second = data["label_first"], data["label_second"]
    assert sorted(first + second) == list(range(12))
    labels = ((points[:, first] + points[:, second]) % 3) @ (3 ** np.arange(6))
    minima = np.full(729, 100)
    np.minimum.at(minima, labels, norms)
    fill = []
    for label in range(729):
        rows = points[(labels == label) & (norms == minima[label])]
        fill.append(rows)
    sizes = np.array(list(map(len, fill)), dtype=np.int64)
    assert np.all(sizes > 0)

    cells = np.array(data["outer_cosets"], dtype=np.int64)
    assert cells.shape[1] == 3 and np.array_equal(cells[0], [0, 0, 0])
    assert np.all((cells >= 0) & (cells < 729))
    assert len(np.unique(cells, axis=0)) == len(cells)
    assert np.all(minima[cells[1:]].sum(axis=1) == 12)
    weights = np.zeros((3, 729), dtype=np.int64)
    for block in range(3):
        others = [axis for axis in range(3) if axis != block]
        np.add.at(weights[block], cells[1:, block], sizes[cells[1:, others]].prod(axis=1))
    axial_count = 3 * int(np.count_nonzero(norms == 4))
    assert data["points"] == 502821
    assert np.all(weights @ sizes + axial_count == data["points"])
    roots = points[norms == 4]
    roots = roots[roots[np.arange(len(roots)), (roots != 0).argmax(axis=1)] > 0]
    assert len(roots) == 378
    return gram, matrix, roots, fill, weights, int(data["points"])


def count_disjoint_conflicts(conflict, altitude):
    upper, lower = np.flatnonzero(altitude >= 0), np.flatnonzero(altitude < 0)
    matches = maximum_bipartite_matching(csr_matrix(conflict[upper][:, lower]), perm_type="column")
    pairs = [(int(i), int(lower[m])) for i, m in zip(upper, matches) if m >= 0]
    used = {index for pair in pairs for index in pair}
    for side in (upper, lower):
        free = [int(i) for i in side if i not in used]
        while free:
            i = free.pop()
            for k, j in enumerate(free):
                if conflict[i, j]:
                    pairs.append((i, j))
                    free.pop(k)
                    break
    assert len({index for pair in pairs for index in pair}) == 2 * len(pairs)
    assert all(conflict[i, j] for i, j in pairs)
    return len(pairs)


def compute(job):
    family, form = job
    numerator, denominator = (4, 1) if family == "lattice" else (4, 3)
    losses = np.zeros(len(FILL), np.int64)
    for label in ACTIVE:
        altitude = FILL[label] @ form
        lengths = 12 * numerator - denominator * altitude ** 2
        products = numerator * RAW[label] - denominator * np.outer(altitude, altitude)
        assert lengths.min() > 0
        violates = (products > 0) & (4 * products ** 2 > np.outer(lengths, lengths))
        np.fill_diagonal(violates, False)
        if violates.any():
            losses[label] = count_disjoint_conflicts(violates, altitude)
    return family, (TOTAL - WEIGHTS @ losses).tolist()


def aggregate(results):
    maxima = {"lattice": [0] * 3, "dual": [0] * 3}
    for family, limits in results:
        maxima[family] = list(map(max, zip(maxima[family], limits)))
    return maxima


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    assert args.workers >= 1

    global FILL, WEIGHTS, RAW, ACTIVE, TOTAL
    gram, matrix, roots, FILL, WEIGHTS, TOTAL = read_source()
    RAW = []
    for rows in FILL:
        local_products = rows @ gram @ rows.T
        norms = np.diag(local_products)
        assert np.all(norms == norms[0])
        RAW.append(12 - norms[0] + local_products)
    ACTIVE = np.flatnonzero((WEIGHTS.sum(axis=0) > 0) & (np.array(list(map(len, FILL))) > 1))
    jobs = [("lattice", v) for v in roots @ gram]
    jobs += [("dual", v) for v in (roots @ matrix @ gram) // 3]

    if args.workers == 1:
        maxima = aggregate(map(compute, jobs))
    else:
        with ProcessPoolExecutor(args.workers, mp_context=get_context("fork")) as pool:
            maxima = aggregate(pool.map(compute, jobs, chunksize=4))
    report = {
        "source_points": TOTAL,
        "dimension": 35,
        "direction_lines_per_family_and_block": len(roots),
        "direction_lines_tested": 3 * len(jobs),
        "upper_bounds_by_block": maxima,
        "all_axial_source_points_credited": True,
        "target": 415360,
        "every_tested_projection_below_target": max(map(max, maxima.values())) < 415360,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
