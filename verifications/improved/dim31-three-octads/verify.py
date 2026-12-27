"""Reconstruct the 31D witness and test every unordered pair."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from construct import HERE, design, generate, require


def verify(points, workers):
    n, dim = points.shape
    require(dim == 31 and points.dtype == np.int8, "Unexpected coordinate convention")
    require(np.max(np.abs(points.astype(np.int16))) <= 16, "Coefficient range")
    require(np.all((points.astype(np.int32)**2).sum(axis=1) == 128), "Squared norms")
    # Integer input. Every absolute partial sum is at most 128 by Cauchy-Schwarz.
    a = points.astype(np.float32)

    def test(i):
        j = min(i+768, n)
        contacts = antipodes = 0
        for p in range(i, n, 4096):
            gram = a[i:j] @ a[p:p+4096].T
            if p == i:
                triangle = np.tril_indices(j-i)
                gram[triangle] = 0
            require(gram.max() <= 64, f"Angle violation in block {i} {p}")
            contacts += np.count_nonzero(gram == 64)
            antipodes += np.count_nonzero(gram == -128)
        return (j-i) * (2*n-i-j-1) // 2, contacts, antipodes

    with ThreadPoolExecutor(workers) as pool:
        return tuple(map(sum, zip(*pool.map(test, range(0, n, 768)))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--export", type=Path, help="Write 31 signed bytes per point")
    options = parser.parse_args()
    require(1 <= options.workers <= 126, "Invalid worker count")
    ledger = json.loads((HERE / "claims.json").read_text(encoding="ascii"))
    data = design()
    for key in ("group", "edge"):
        require([sum(row[0] == r for row in data[key]) for r in range(3)] ==
                ledger[key+"s"], f"Wrong {key} totals")
    points = generate()
    n = len(points)
    require(ledger["dimension"] == 31 and ledger["comparison"] == 255152 and
            n == ledger["lower_bound"] == ledger["comparison"] + ledger["gain"],
            "Comparison mismatch")
    digest = sha256(points.tobytes()).hexdigest()
    require(digest == ledger["sha256"], "Unexpected coordinate digest")
    pairs, contacts, antipodes = verify(points, options.workers)
    require(pairs == n*(n-1)//2 == ledger["pairs"], "Pair count")
    require(contacts == ledger["contacts"] and contacts > 0, "Contact count")
    require(antipodes == ledger["antipodes"] == n//2, "Antipodal pairs")
    print(f"PASS 31D  {n} points  {pairs} pairs  maximum dot 64  "
          f"{contacts} contacts  {antipodes} antipodal pairs")
    print(f"SHA256 {digest}")
    if options.export:
        points.tofile(options.export)


if __name__ == "__main__":
    main()
