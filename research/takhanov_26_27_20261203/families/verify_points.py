"""Verify every pair in the rational coordinate files in this directory."""
import argparse
from pathlib import Path
import numpy as np


def certify(path, block=512):
    with np.load(path, allow_pickle=False) as data:
        integer = data["integer"]
        numerators = data["numerators"]
        den = data["denominators"]
    for array in (integer, numerators, den):
        if not np.issubdtype(array.dtype, np.integer):
            raise ValueError("Nonintegral input")
    if integer.ndim != 2 or integer.shape[1] not in (26, 27) or numerators.shape != (len(den), integer.shape[1]):
        raise ValueError("Malformed coordinates")
    if den.ndim != 1 or np.any(den <= 0):
        raise ValueError("Invalid denominators")
    # The integer rows have norm sqrt(128), hence every intermediate
    # absolute product sum is at most 128 by Cauchy-Schwarz. Binary32
    # represents every integer in this interval exactly.
    if abs(integer.astype(object)).max() > 12:
        raise ValueError("Integer coordinates outside the sphere")
    if not np.all(np.sum(integer.astype(np.int64)**2, axis=1) == 128):
        raise ValueError("Bad integral norm")
    X = integer.astype(np.float32)
    for start in range(0, len(X), block):
        end = min(start + block, len(X))
        gram = X[start:end] @ X[:end].T
        gram[np.arange(end-start), np.arange(start, end)] = 0
        if gram.max() > 64:
            raise ValueError("Failed integral pair")
    # Select a wide integer dtype only after bounding all intermediate products.
    maxn = max(1, int(np.max(abs(numerators.astype(object)), initial=0)))
    maxd = max(1, int(np.max(den.astype(object), initial=0)))
    dtype = np.int64 if max(integer.shape[1]*maxn**2, 128*maxd**2,12*integer.shape[1]*maxn) < 2**63 else object
    n = numerators.astype(dtype)
    q = den.astype(dtype)
    if not np.all(np.sum(n*n, axis=1) == 128*q*q):
        raise ValueError("Bad rational norm")
    g = n @ n.T
    np.fill_diagonal(g, 0)
    if np.any(g > 64*q[:,None]*q[None,:]):
        raise ValueError("Failed rational pair")
    for start in range(0, len(X), 1000):
        if np.any(n @ integer[start:start+1000].astype(dtype).T > 64*q[:,None]):
            raise ValueError("Failed mixed pair")
    count = len(integer) + len(q)
    print(f"{path.name}  dimension {integer.shape[1]}  points {count}  pairs {count*(count-1)//2}  PASS", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path)
    args = parser.parse_args()
    for path in args.files or sorted(Path(__file__).parent.glob("base*.npz")):
        certify(path)
