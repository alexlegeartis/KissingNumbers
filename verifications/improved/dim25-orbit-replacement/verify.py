"""Verify the 25-dimensional lower bound from integer directions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from math import isqrt
import os
from pathlib import Path
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from leech import build

COUNT = 197601
SPECIAL = 4930
SCALE = 1 << 23
LIMIT = 16 * SCALE**2


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_rows():
    with gzip.open(HERE / "directions.txt.gz", "rt", encoding="ascii") as f:
        first = [list(map(int, line.split())) for line in f]
    require(len(first) == SPECIAL and all(len(r) == 25 and any(r) for r in first),
            "invalid exceptional directions")
    ids = np.load(HERE / "shell.npy", allow_pickle=False)
    require(ids.dtype.kind in "iu" and ids.shape == (COUNT - SPECIAL,)
            and len(np.unique(ids)) == len(ids) and 0 <= ids.min()
            and ids.max() < 196560, "invalid shell indices")
    shell = np.pad(build()[ids].astype(np.int64), ((0, 0), (0, 1)))
    require(shell.shape == (COUNT - SPECIAL, 25)
            and np.all((shell*shell).sum(axis=1) == 32), "invalid shell")
    return first, shell


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def truncate(row, norm):
    # Round each coordinate of SCALE * sqrt(32) * row / ||row|| toward zero.
    return [(1 if v >= 0 else -1)*isqrt((32*SCALE**2*v*v)//norm) for v in row]


def check(first, shell, workers):
    norms = [dot(x, x) for x in first]
    approx = np.array([truncate(x, n) for x, n in zip(first, norms)], dtype=np.int64)
    norms += [32] * len(shell)
    rows = first + shell.tolist()
    scaled = np.vstack((approx, shell*SCALE))
    # Every integer product and partial sum is exact in binary64.
    require(np.max((scaled*scaled).sum(1)) <= 32*SCALE**2 < 2**53, "norm bound")
    x = scaled.astype(np.float64)

    def tile(start):
        special = start < SPECIAL
        stop = min(start + 384, SPECIAL if special else COUNT)
        pairs = tested = contacts = 0
        for col in range(start, COUNT, 4096):
            gram = x[start:stop] @ x[col:col+4096].T
            pairs += gram.size
            if start == col:
                size = stop-start
                gram[np.tril_indices(size)] = -1
                pairs -= size*(size+1)//2
            if not special:
                require(gram.max() <= LIMIT, "shell pair above threshold")
                contacts += int(np.count_nonzero(gram == LIMIT))
                continue
            # The discrepancy is at most 10*sqrt(32)*SCALE < 57*SCALE.
            a, b = np.where(gram >= LIMIT-57*SCALE)
            tested += len(a)
            for i, j in zip((a+start).tolist(), (b+col).tolist()):
                p = dot(rows[i], rows[j])
                if p > 0:
                    gap = norms[i]*norms[j] - 4*p*p
                    if gap < 0:
                        raise ValueError(f"violation at rows {i}, {j}")
                    contacts += int(gap == 0)
        return pairs, tested, contacts

    starts = list(range(0, SPECIAL, 384)) + list(range(SPECIAL, COUNT, 384))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(tile, starts))
    pairs, tested, contacts = map(sum, zip(*results))
    require(pairs == COUNT*(COUNT-1)//2, "pair count")
    print("Dimension 25")
    print("Directions", COUNT)
    print("Unordered pairs", pairs)
    print("Near pairs checked by integer squares", tested)
    print("Pairs at 60 degrees", contacts)
    print("Pairs below 60 degrees 0")
    print("PASS  K(25) >= 197601")
    return pairs, tested, contacts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--export", type=Path, help="write the full integer rows as text")
    args = parser.parse_args()
    require(1 <= args.workers <= 127, "invalid worker count")
    first, shell = read_rows()
    if args.export:
        with args.export.open("x", encoding="ascii", newline="\n") as f:
            for x in first:
                print(*x, file=f)
            np.savetxt(f, shell, fmt="%d")
    check(first, shell, args.workers)


if __name__ == "__main__":
    main()
