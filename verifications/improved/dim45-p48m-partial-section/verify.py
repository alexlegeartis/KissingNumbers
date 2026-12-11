"""Recount the D4 section and verify the partial family by exact products."""
import argparse
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "dim44-d4-section"
sys.path.insert(0, str(PARENT))
from moments import K, DET, verify_families
proof = runpy.run_path(str(PARENT / "verify.py"))


def check(workers=12, compiler="g++"):
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    path = HERE / "section.npz"
    with np.load(path, allow_pickle=False) as data:
        gram, normals, section, extra, other = (
            data[k] for k in ("gram", "normals", "section_points", "exception", "comparison"))
    for a, n in zip((gram, normals, section, extra, other), (48, 4, 1656, 1, 905)):
        assert a.shape == (n, 48) and a.dtype == np.int64
        assert np.all((-128 < a) & (a < 128))
    assert np.array_equal(gram, gram.T) and not np.any(gram.diagonal() % 2)
    assert proof["load_module"](proof["AFFINE"] / "verify.py").positive_definite(gram) == 1
    assert np.array_equal(normals @ gram @ normals.T, K)
    proof["verify_minimum"](gram, workers, compiler, path)
    calibrations, _ = verify_families()
    assert len(np.unique(section, axis=0)) == proof["pair_section_size"]() == len(section)
    assert np.all(((section @ gram) * section).sum(1) == 6)
    products = section @ gram @ normals.T
    assert np.all(products[:, :2] == [3, 0])
    counts = [int(np.all(products == (c if c[0] == 3 else -c), axis=1).sum())
              for c in calibrations]
    assert all(abs(int(c[0])) == 3 and c[1] == 0 for c in calibrations)
    assert counts == [0, 20, 20, 148]

    adj = np.array([[216,108,108,108], [108,108,54,54],
                    [108,54,108,54], [108,54,54,108]], dtype=np.int64)
    assert np.array_equal(K @ adj, DET * np.eye(4, dtype=int))
    # Every class has a representative of norm <= 3. Cauchy bounds the
    # coordinates of any shorter profile by sqrt(6 * 3).
    v = np.array(list(product(range(-5, 6), repeat=4)), dtype=np.int64)
    labels, ids = np.unique((v @ adj) % DET, axis=0, return_inverse=True)
    index = {tuple(c): i for i,c in enumerate(labels)}
    assert len(index) == DET
    short = np.full(DET, 10**8, dtype=np.int64)
    np.minimum.at(short, ids.ravel(), ((v @ adj) * v).sum(1))
    assert short.max() == 3 * DET and not np.any(short % 27)
    short //= 27
    opposite = [index[tuple(-x % DET)] for x in labels]
    _, orbit = np.unique(np.minimum(opposite, np.arange(DET)), return_inverse=True)
    with np.load(PARENT / "families.npz", allow_pickle=False) as data:
        sizes = data["affine_counts"].astype(object) @ [1, *counts]
    assert len(sizes) == 328 and min(sizes) >= 0

    w = json.loads((HERE / "witness.json").read_text())
    scale = w["denominator"]
    assert scale == 96 and w["pure_head"] == 1
    assert len(w["families"]) == 56
    total, rows = 1, []
    for c, r, h in w["families"] + [w["exception"]]:
        i = index[tuple(c)]
        assert type(r) is int and type(h) is int and 0 < r <= 72
        parent_norm = r + int(short[i])
        assert parent_norm in (72, 96)
        size = int(sizes[orbit[i] + (164 if parent_norm == 96 else 0)])
        assert size > 0
        norm = r * scale**2 + h*h
        assert norm <= 72 * scale**2
        assert h <= 0 or 4*h*h <= norm
        rows.append((i, r, h, norm, size))
        total += size if len(rows) <= 56 else 1
    assert len({(i, r) for i, r, *_ in rows}) == len(rows)
    assert sum(row[4] for row in rows[:-1]) == 7_655_895

    def lift(points, row):
        i, r = row[:2]
        u = points @ gram @ normals.T
        assert np.all((u @ adj) % DET == labels[i])
        assert np.all(((points @ gram) * points).sum(1) == 6)
        assert np.all(((u @ adj) * u).sum(1) == 27 * (72-r))
        assert np.all(u == u[0]) and len(np.unique(points, axis=0)) == len(points)
        return u

    comparison = index[tuple(w["comparison"])]
    target, = [row for row in rows[:-1] if row[0] == comparison]
    assert len(other) == target[4]
    # The 905 distinct lifts all use the same normal representative.
    # Their cardinality proves completeness by the affine moment formula.
    u = lift(extra, rows[-1])
    v = lift(other, target)
    products = DET * (extra @ gram @ other.T) - u @ adj @ v.T
    assert 2 * int(products.max()) == 27 * 16
    refined = direct = tests = 0
    for k, (i, r, h, norm, _) in enumerate(rows):
        for j, t, b, m, _ in rows[:k]:
            diff = index[tuple((labels[i] - labels[j]) % DET)]
            dist = 72 - int(short[diff])
            # An empty norm-six class forces every lift to have norm >= 8.
            if sizes[orbit[diff]] == 0:
                dist += 24
                refined += 1
            if k == 56 and j == comparison:
                upper = 2 * int(products.max()) * scale**2
                direct += 1
            else:
                upper = 27 * (r + t - dist) * scale**2
            limit = upper + 54*h*b
            assert limit <= 0 or limit**2 <= 27**2 * norm * m, (i,j)
            tests += 1
    assert direct == 1 and total == w["count"] == 7_655_897
    return dict(status="PASS", dimension=45, points=total, complete_families=56,
                individual_points=1, pure_heads=1, parent_minimum=6,
                calibration_counts=counts, shell_pairs=tests, empty_class_pairs=refined,
                direct_products=len(other), maximum_twice_body_product=16)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    print(json.dumps(check(args.workers, args.compiler), indent=2))
