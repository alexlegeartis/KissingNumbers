#!/usr/bin/env python3
"""Replay the dense-layer recentering and split in 33D with exact integers."""
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
import json

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = 370_588
N = 33
SHA = "8f19caba5096c47bb335778e28e334183cbfff420f7208f39c67be3bf8d10b6d"
ARCHIVE = (HERE.parents[2] / "research/carder/zenodo-24707886"
           / "kissing-33-370588-submission.zip")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    with ZipFile(ARCHIVE) as archive:
        raw = archive.read("witness.npz")
    check(sha256(raw).hexdigest() == SHA, "Incorrect Carder base witness")
    with np.load(BytesIO(raw), allow_pickle=False) as z:
        support = [int(x) for x in z["supports"]]
        parity = [int(x) for x in z["parity"]]
        generators = [int(x) for x in z["dense_generator"]]
        sparse = z["sparse"].astype(np.int64)
    w = json.loads((HERE / "witness.json").read_text())
    check(w["base_witness_sha256"] == SHA, "Incorrect base hash in certificate")

    check(sparse.shape == (4380, N) and np.all((sparse*sparse).sum(1) == 32)
          and np.all(np.abs(sparse).sum(1) <= 16), "Bad original sparse rows")
    products = sparse @ sparse.T
    np.fill_diagonal(products, 0)
    check(int(products.max()) <= 16, "Two old sparse rows conflict")
    del products

    check(len(support) == len(set(support)) == 1837 and len(parity) == len(support)
          and set(parity) <= {0, 1}
          and all(0 < x < 1 << N and x.bit_count() == 8 for x in support),
          "Incorrect full octad supports or parities")
    check(all((a & b).bit_count() <= 4 for a, b in combinations(support, 2)),
          "Two octads overlap in more than four places")
    flips = set(w["octad_parity_flips"])
    check(len(flips) == len(w["octad_parity_flips"]) and flips <= set(support),
          "Unrecognized parity flips")
    parity = [p ^ (m in flips) for m, p in zip(support, parity, strict=True)]

    rows = w["added_integer_rows"]
    check(rows and all(len(r) == N and any(r)
                       and all(type(x) is int and abs(x) <= 100_000 for x in r)
                       for r in rows), "Bad integer rows")
    for a, b in combinations(rows, 2):
        ab = sum(x*y for x, y in zip(a, b, strict=True))
        check(ab <= 0 or 4*ab*ab <= sum(x*x for x in a)*sum(y*y for y in b),
              "Two new directions conflict")
    new = np.asarray(rows, dtype=np.int64)
    norms = (new*new).sum(1)
    check(np.all(4*np.maximum(sparse @ new.T, 0)**2 <= 32*norms),
          "A new direction conflicts with an old sparse row")

    for m, p in zip(support, parity, strict=True):
        slots = [j for j in range(N) if m >> j & 1]
        check(np.all(np.abs(sparse[:, slots]).sum(1) <= 8),
              "An old sparse row conflicts with an octad")
        v = new[:, slots]
        # Align the octad signs, then flip a cheapest entry if parity is wrong.
        md = 2*np.abs(v).sum(1) - 4*np.abs(v).min(1)*((v < 0).sum(1) % 2 != p)
        check(np.all(4*np.maximum(md, 0)**2 <= 32*norms),
              "A new direction conflicts with a signed octad")

    limit = (1 << 32) - 1
    check(len(generators) == 17 and all(0 < x <= limit for x in generators),
          "Incorrect dense generators")
    span = [0]
    for g in generators:
        span.extend([x ^ g for x in span])
    check(len(set(span)) == 131072 and min(x.bit_count() for x in span[1:]) >= 8,
          "Incorrect dense code size or distance")
    positions = w["dense_positions"]
    check(len(positions) == len(set(positions)) == 32
          and all(type(i) is int and 0 <= i < N for i in positions), "Bad dense axes")
    shift = w["dense_shift"]
    check(type(shift) is int and 0 <= shift <= limit, "Bad affine shift")
    affine = [x ^ shift for x in span]
    drop = set(w["removed_dense_words"])
    check(len(drop) == len(w["removed_dense_words"]) and drop <= set(affine),
          "Invalid dense deletions")
    body = np.asarray([a for a in affine if a not in drop], dtype=np.int64)
    for block in np.array_split(body, 32):
        dense = 1 - 2*((block[:, None] >> np.arange(32)) & 1)
        check(np.all(4*np.maximum(dense @ new[:, positions].T, 0)**2 <= 32*norms),
              "A new direction conflicts with a retained dense point")
    # Dense-to-sparse products <=16 by the sparse l1 bounds. The two
    # signed octad layers on the same support are never both used.
    total = len(body) + 128*len(support) + len(sparse) + len(new)
    check(len(span) + 128*len(support) + len(sparse) == BASE, "Wrong baseline count")
    check(total == w["total"] and total > BASE, "Wrong improvement count")
    print(json.dumps({"dimension": N, "base_count": BASE, "verified_count": total,
                     "improvement": total-BASE, "dense_removed": len(drop),
                     "added_rows": len(new), "rephased_octads": len(flips), "status": "PASS"}))


if __name__ == "__main__":
    main()
