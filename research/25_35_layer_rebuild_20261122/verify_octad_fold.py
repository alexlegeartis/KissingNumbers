"""Bound the signed two-coordinate folds of the 36-coordinate octad list."""

from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


SOURCE = Path(__file__).resolve().parents[2] / "verifications/improved/dim37-38-qr-merge"
sys.path.insert(0, str(SOURCE))
from supports37 import supports


def matching(edges):
    partners = maximum_bipartite_matching(csr_matrix(edges), perm_type="column")
    left = np.flatnonzero(partners >= 0)
    right = partners[left]
    assert len(np.unique(right)) == len(left) and np.all(edges[left, right])
    return left, right


def folded_bounds(supports, first, second):
    a, b = np.uint64(1 << first), np.uint64(1 << second)
    kind = ((supports & a) != 0).astype(int) + 2 * ((supports & b) != 0)
    ordinary, left, right, radical = [supports[kind == i] & ~(a | b) for i in range(4)]
    i, j = matching(np.bitwise_count(left[:, None] & right) == 4)
    x, y = left[i], right[j]
    triplets = (
        (np.bitwise_count(radical[:, None] & x) == 3)
        & (np.bitwise_count(radical[:, None] & y) == 3)
        & (radical[:, None] != (x ^ y))
    )
    triangle_ids, _ = matching(triplets)
    # Credit all dense points, all roots, and all folds outside the
    # disjoint pairs and triples.
    pair_bound = 131072 + 2 * 35 * 34
    pair_bound += 128 * (len(ordinary) + len(left) + len(right) - len(i))
    pair_bound += 64 * len(radical)
    return pair_bound, pair_bound - 64 * len(triangle_ids)


def main():
    rows = supports()
    assert len(rows) == len(set(rows)) == 2742
    assert all(0 < row < (1 << 36) and row.bit_count() == 8 for row in rows)
    assert all((a & b).bit_count() <= 4 for a, b in combinations(rows, 2))
    masks = np.array(rows, dtype=np.uint64)
    bounds = [folded_bounds(masks, i, j) for i, j in combinations(range(36), 2)]
    print(json.dumps({
        "folds": len(bounds),
        "maximum_using_pairs": max(pairs for pairs, _ in bounds),
        "maximum_using_pairs_and_triplets": max(triplets for _, triplets in bounds),
        "target": 415360,
    }, indent=2))


if __name__ == "__main__":
    main()
