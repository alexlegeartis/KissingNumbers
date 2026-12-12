"""Exact pair verification for signed integer and quadratic-field coordinates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[2] / "research" / "25-31-quaternary-frames-20261212"
COUNTS = {25: 197202, 26: 201172, 27: 209758, 28: 224656, 29: 231640,
          30: 243292, 31: 251942}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def upper(a, b):
    """Test a + b sqrt(2) <= 64 exactly, including either sign of 64-a."""
    left = 64 - a
    return np.where(b >= 0, (left >= 0) & (left*left >= 2*b*b),
                    (left >= 0) | (left*left <= 2*b*b))


def geometry(d, points, extra, precision=32, workers=1):
    """No dependency on the builder, finite-field labels or search."""
    n = len(points) + len(extra)
    dtype = {32: np.float32, 64: np.float64}[precision]
    factors = np.ones(d, dtype=dtype)
    irrational = np.zeros(d, dtype=bool)
    if d == 31:
        factors[-1] = 2
        irrational[24:] = True
    elif d == 25:
        irrational[:8] = True
        irrational[24] = True
    else:
        check(len(extra) == 0, "Unexpected quadratic block")
    blocks = []
    for rows, weights in ((points, factors), (extra, factors * (1 + irrational))):
        check(rows.dtype == np.int8 and rows.shape == (len(rows), d), "Array format")
        check(not len(rows) % 2, "Unpaired point")
        x = rows.astype(dtype)
        check(np.max(np.abs(x), initial=0) <= 16, "Coefficient bound")
        check(np.array_equal(x, -x[::-1]), "Opposite pairs")
        x = x[:len(x)//2]
        check(np.all((x*x*weights).sum(axis=1) == 128), "Norm")
        blocks.append(x)

    x, y = blocks
    block = 2048

    def batch(task):
        group, i = task
        full = blocks[group]
        part = full[i:i+block]
        w = factors if not group else factors * (1 + irrational)
        lhs = part * w
        for j in range(0, i+1, block):
            gram = lhs @ full[j:j+block].T
            if j == i:
                np.fill_diagonal(gram, 0)
            check(gram.max() <= 64 and gram.min() >= -64,
                  f"Same-block angle at {group}, {i}, {j}")
        if group == 0 and len(y):
            a = (lhs * ~irrational) @ y.T
            b = (lhs * irrational) @ y.T
            check(upper(a, b).all() and upper(-a, -b).all(),
                  f"Cross-block angle at {i}")

    jobs = [(g, i) for g, rows in enumerate(blocks) for i in range(0, len(rows), block)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(batch, jobs))
    return dict(dimension=d, points=n, extra=len(extra), antipodal_pairs=n//2,
                squared_norm=128, product_limit=64, unordered_pairs_covered=n*(n-1)//2,
                mixed_line_pairs=len(x)*len(y), status="PASS")


def verify(d, precision, workers):
    from construct import reconstruct
    folder = (HERE if d in (28, 31) else RESEARCH) / "data"
    design = folder / f"design{d}.npz"
    arrays = reconstruct(d, design)
    path = folder / f"coordinates{d}.npz"
    if d in (28, 31):
        with np.load(path, allow_pickle=False) as data:
            saved = (data["points"], data["extra"])
        check(all(np.array_equal(a, b) for a, b in zip(arrays, saved)), "Reconstruction")
        arrays = saved
    check(sum(map(len, arrays)) == COUNTS[d], "Point count")
    result = geometry(d, *arrays, precision, workers)
    result["design_sha256"] = sha256(design.read_bytes()).hexdigest()
    result["coefficient_sha256"] = sha256(b"".join(x.tobytes() for x in arrays)).hexdigest()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int, default=[28, 31])
    parser.add_argument("--precision", choices=(32, 64), type=int, default=32)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    reports = []
    for dimension in args.dimensions:
        result = verify(dimension, args.precision, args.workers)
        print(json.dumps(result), flush=True)
        reports.append(result)
    if args.report:
        args.report.write_text(json.dumps(reports, indent=2) + "\n")
