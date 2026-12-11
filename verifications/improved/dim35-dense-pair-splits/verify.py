#!/usr/bin/env python3
"""Replay the 35-dimensional dense-pair split using integer arithmetic only."""
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
ARCHIVE = (HERE.parents[2] / "research/carder/zenodo-24707886"
           / "kissing-35-415368-submission.zip")
SHA = "f4fab070528027c4c0a5478a3ee52d791a93740cf0ee4b672aba6ef6945afd18"
N = 35
BASE = 415_368
ALL_BITS = (1 << 32) - 1


def check(ok, message):
    if not ok:
        raise ValueError(message)


def octad_limits(rows, supports, parities, norm):
    for m, p in zip(supports, parities, strict=True):
        slots = [j for j in range(N) if m >> j & 1]
        x = rows[:, slots]
        # Align all eight signs, then flip a smallest entry if parity is wrong.
        dots = 2 * np.abs(x).sum(axis=1)
        dots -= 4 * np.abs(x).min(axis=1) * ((x < 0).sum(axis=1) % 2 != p)
        check(np.all(4 * np.maximum(dots, 0)**2 <= 32 * norm),
              f"Octad angle fails on support {m}")


def main():
    with ZipFile(ARCHIVE) as archive:
        raw = archive.read("witness.npz")
    check(sha256(raw).hexdigest() == SHA, "Incorrect Carder base witness")
    with np.load(BytesIO(raw), allow_pickle=False) as z:
        support = [int(x) for x in z["supports"]]
        parity = [int(x) for x in z["parity"]]
        original_positions = [int(x) for x in z["dense_positions"]]
        generator = [int(x) for x in z["dense_generator"]]
        shift = int(z["dense_shift"])
        stars, roots, heads = (z[k].astype(np.int64)
                               for k in ("stars", "roots", "heads"))

    w = json.loads((HERE / "witness.json").read_text())
    check(w["base_witness_sha256"] == SHA, "Base hash in the witness differs")
    positions = w["dense_positions"]
    check(all(type(x) is int for x in positions)
          and sorted(positions) == sorted(original_positions),
          "The dense coordinates must permute the original 32 positions")
    changed = w["octad_parity_flips"]
    check(len(changed) == len(set(changed)) and set(changed) <= set(support),
          "Unexpected or repeated octad support in parity flips")
    change = set(changed)
    parity = [p ^ (s in change) for s, p in zip(support, parity, strict=True)]
    check(set(parity) <= {0, 1} and len(support) == len(set(support)) == 2202
          and all(0 < s < 1 << N and s.bit_count() == 8 for s in support),
          "Incorrect octad supports or parities")
    check(all((a & b).bit_count() <= 4 for a, b in combinations(support, 2)),
          "Octad supports overlap in more than four places")
    # Two distinct signings on one support differ in at least two signs.
    # An octad and a dense vector always have product at most 2 * 8.

    check(len(positions) == len(set(positions)) == 32
          and all(0 <= j < N for j in positions), "Incorrect dense coordinates")
    check(len(generator) == 17 and all(0 < g <= ALL_BITS for g in generator)
          and 0 <= shift <= ALL_BITS, "Incorrect dense code")
    span = [0]
    for g in generator:
        span.extend([a ^ g for a in span])
    check(len(set(span)) == 131072 and min(x.bit_count() for x in span[1:]) >= 8,
          "Incorrect dense size or minimum distance")
    affine = [x ^ shift for x in span]
    removed = w["removed_dense_words"]
    rem = set(removed)
    check(len(rem) == len(removed) and rem <= set(affine), "Invalid dense deletions")

    shapes = [(stars, 326, [0]*30 + [2]*4 + [4]),
              (roots, 2102, [0]*33 + [4, 4]),
              (heads, 12, [1]*33 + [3, 3])]
    for rows, size, shape in shapes:
        check(rows.shape == (size, N) and np.all(np.sort(abs(rows), axis=1) == shape),
              "Incorrect Carder sparse shapes")
    sparse = np.r_[heads, roots, stars]
    sparse_rems = set(w.get("removed_sparse_indices", []))
    check(len(sparse_rems) == len(w.get("removed_sparse_indices", []))
          and all(type(x) is int and 0 <= x < len(sparse) for x in sparse_rems),
          "Invalid sparse deletions")
    keep = [i for i in range(len(sparse)) if i not in sparse_rems]
    sparse = sparse[keep]
    norm_sparse = np.sum(sparse*sparse, axis=1)
    dots = sparse @ sparse.T
    np.fill_diagonal(dots, 0)
    check(np.all(4 * np.maximum(dots, 0)**2 <= norm_sparse[:, None]*norm_sparse),
          "Incompatible original sparse directions")
    octad_limits(sparse, support, parity, norm_sparse)

    rows = w["added_integer_rows"]
    check(all(len(x) == N and any(x)
              and all(type(y) is int and abs(y) <= 1 << 20 for y in x)
              for x in rows), "Bad new direction or overflow bound")
    add = np.asarray(rows, dtype=np.int64)
    norm_add = np.sum(add*add, axis=1)
    # New/new products are squared in Python integers. The other integer
    # arrays have one bounded old factor, so all int64 intermediates fit.
    for a, b in combinations(rows, 2):
        ab = sum(x*y for x, y in zip(a, b, strict=True))
        check(ab <= 0 or 4*ab*ab <= sum(x*x for x in a)*sum(y*y for y in b),
              "Two new directions are incompatible")
    dots = sparse @ add.T
    check(np.all(4 * np.maximum(dots, 0)**2 <= norm_sparse[:, None]*norm_add),
          "A new direction conflicts with an old sparse direction")
    octad_limits(add, support, parity, norm_add)

    check(np.all(np.abs(sparse[norm_sparse == 32][:, positions]).sum(axis=1) <= 16),
          "Old sparse/dense bound fails")
    h = sparse[norm_sparse == 51][:, positions]
    test_rows = np.r_[h, add[:, positions]]
    test_norms = np.r_[np.full(len(h), 51), norm_add]
    remaining = np.asarray([a for a in affine if a not in rem], dtype=np.int64)
    for block in np.array_split(remaining, 32):
        dense = 1 - 2*((block[:, None] >> np.arange(32)) & 1)
        dots = dense @ test_rows.T
        check(np.all(4 * np.maximum(dots, 0)**2 <= 32 * test_norms),
              "An explicit direction conflicts with a retained dense direction")

    total = len(remaining) + 128*len(support) + len(sparse) + len(rows)
    check(BASE == len(span) + 128*len(support) + sum(s[1] for s in shapes),
          "Incorrect Carder point count")
    check(total == w["total"] and total > BASE, "Wrong improvement count")
    print(json.dumps({"dimension": N, "base_count": BASE, "verified_count": total,
                     "improvement": total-BASE, "dense_removed": len(rem),
                     "added_rows": len(rows), "sparse_removed": len(sparse_rems),
                     "rephased_octads": len(change), "status": "PASS"}))


if __name__ == "__main__":
    main()
