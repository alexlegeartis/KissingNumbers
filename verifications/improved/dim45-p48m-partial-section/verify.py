"""Recount the P48m section and certify tilted rays by exact integer bounds."""
import argparse
from itertools import product
import json
from math import isqrt
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "dim44-d4-section"
sys.path.insert(0, str(PARENT))
from moments import K, DET, verify_families
proof = runpy.run_path(str(PARENT / "verify.py"))
UNIT = DET**2 // 12


def recover_shells(jobs, metric, residues, workers, compiler):
    """Numerical enumeration supplies candidates. Exact counts prove completeness."""
    lower = np.linalg.cholesky(metric)
    diag = lower.diagonal()
    lines = [" ".join(map(str, row)) for row in (lower / diag).T]
    lines.append(" ".join(map(str, diag**2)))
    for i, r in jobs:
        lines.append(" ".join(map(str, [r/12, *(residues[i]/DET)])))
    with tempfile.TemporaryDirectory(prefix="p48m_") as tmp:
        binary = Path(tmp) / "enumerate"
        subprocess.run([compiler, "-std=c++17", "-O3", "-pthread",
                        str(HERE / "enumerate.cpp"), "-o", str(binary)], check=True)
        subprocess.run([str(binary), str(workers), tmp], check=True,
                       input="\n".join(lines), text=True)
        for k, ((i, r), count) in enumerate(jobs.items()):
            v = np.fromfile(Path(tmp) / str(k), dtype=np.int16).reshape(-1, 44)
            assert len(v) == count == len(np.unique(v.view("V88")))
            # metric entries are at most 32. Even signed 16-bit coordinates
            # give 44^2 * 32 * 2^30 < 2^63 in the quadratic form.
            assert np.all(v % DET == residues[i])
            assert np.all(((v @ metric) * v).sum(1) == UNIT * r)
            yield (i, r), v


def le_sqrt(x, square):
    return x <= 0 or x*x <= square


def integers(xs, size, bound):
    assert len(xs) == size and all(type(x) is int and abs(x) < bound for x in xs)
    return np.array(xs, dtype=np.int64)


def check(workers=12, compiler="g++"):
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    path = HERE / "section.npz"
    with np.load(path, allow_pickle=False) as data:
        gram, normals, section, basis, residues = (
            data[k] for k in ("gram", "normals", "section_points", "basis", "residues"))
    for a, n in zip((gram, normals, section, basis), (48, 4, 1656, 44)):
        assert a.shape == (n, 48) and a.dtype == np.int64
        assert np.all((-128 < a) & (a < 128))
    assert residues.shape == (DET, 44) and residues.dtype == np.int64
    assert np.all((0 <= residues) & (residues < DET))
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
    assert type(scale) is int and scale > 0 and w["pure_head"] == 1
    assert len(w["families"]) == 56
    assert not np.any(basis @ gram @ normals.T)
    metric = basis @ gram @ basis.T
    assert abs(metric).max() <= 32 and sp.Matrix(metric).det() == DET
    # (x B + c N)/324 is integral for every x in the stated residue.
    assert not np.any((residues @ basis + labels @ normals) % DET)

    def population(i, r):
        norm = r + int(short[i])
        assert norm in (72, 96)
        return int(sizes[orbit[i] + (164 if norm == 96 else 0)])

    def difference(i, j):
        k = index[tuple((labels[i] - labels[j]) % DET)]
        dist = 72 - int(short[k])
        if population(k, dist) == 0:
            dist += 24
        return k, dist

    rows = []
    for c, r, h in w["families"]:
        i = index[tuple(c)]
        assert type(r) is int and type(h) is int and 0 < r <= 72
        size = population(i, r)
        assert size > 0
        norm = r*scale**2 + h*h
        assert norm <= 72*scale**2 and le_sqrt(2*h, norm)
        rows.append((i, r, h, norm, size))
    assert len({(i, r) for i, r, *_ in rows}) == len(rows)
    total = sum(row[4] for row in rows) + 1
    assert total == 7_655_896
    pairs = refined = 0
    for k, (i, r, h, norm, _) in enumerate(rows):
        for j, s, b, m, _ in rows[:k]:
            idx, d = difference(i, j)
            refined += int(d + int(short[idx]) == 96)
            assert le_sqrt((r+s-d)*scale**2 + 2*h*b, norm*m)
            pairs += 1

    jobs = {}
    comparisons = {}
    rays = []
    for item in w["tilted"]:
        i = index[tuple(item["label"])]
        u = integers(item["anchor"], 44, 2**15)
        assert np.array_equal(u % DET, residues[i])
        r = 44
        ug = u @ metric
        length = UNIT*r
        assert ug @ u == length
        z = integers(item["ray"], 45, 10**16)
        t = int(z[-1])
        z = z[:-1].astype(object)
        zg = z @ metric.astype(object)
        zz = zg @ z
        norm = zz + UNIT*t*t
        assert norm > 0 and le_sqrt(2*UNIT*t, UNIT*norm)
        for other, head, m in rays:
            assert le_sqrt(2*(zg @ other + UNIT*t*head), norm*m)
        rays.append((z, t, norm))
        a = zg @ u.astype(object)
        rem = length*zz - a*a
        assert a > 0 and rem >= 0
        for j, s, h, m, size in rows:
            assert (i, r) != (j, s)
            diff, d = difference(i, j)
            bound = UNIT*norm*m

            def certified(dist):
                # Decompose z along u. Cauchy bounds the residual against
                # every vector in the family, including unseen shell points.
                radical = rem * UNIT*s * length
                ceiling = isqrt(radical)
                ceiling += int(ceiling**2 < radical)
                lhs = scale*(a*UNIT*(r+s-dist) + 2*ceiling) + 2*length*UNIT*t*h
                return lhs <= length*isqrt(bound)

            if certified(d):
                continue
            # All squared distances in a given difference class are
            # congruent modulo 24, by evenness of the parent lattice.
            assert certified(d + 24)
            by_difference = population(diff, d) < size
            key = (diff, d) if by_difference else (j, s)
            jobs[key] = population(*key)
            assert jobs[key] > 0
            comparisons.setdefault(key, []).append(
                (ug, zg, a, r, s, d, by_difference, t, h, bound))

    direct = touched = 0
    for key, v in recover_shells(jobs, metric, residues, workers, compiler):
        for ug, zg, a, r, s, d, by_difference, t, h, bound in comparisons[key]:
            # Filter either the family v or its image u-v. In the latter
            # case, testing every possible difference is sufficient.
            target = r-s+d if by_difference else r+s-d
            subset = v[2*(v @ ug) == UNIT*target]
            touched += len(v)
            direct += len(subset)
            if not len(subset):
                continue
            assert sum(map(abs, zg))*int(abs(subset.astype(np.int64)).max()) < 2**63
            products = subset @ zg.astype(np.int64)
            upper = a - int(products.min()) if by_difference else int(products.max())
            assert le_sqrt(2*(scale*upper + UNIT*t*h), bound)
    total += len(rays)
    assert total == w["count"] == 7_655_929
    return dict(status="PASS", dimension=45, points=total, complete_families=len(rows),
                individual_points=len(rays), pure_heads=1, parent_minimum=6,
                calibration_counts=counts, shell_pairs=pairs, empty_class_pairs=refined,
                tilted_pairs=len(rays)*(len(rays)-1)//2, comparison_shells=len(jobs),
                comparison_vectors=sum(jobs.values()), distance_tests=touched,
                direct_products=direct)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    print(json.dumps(check(args.workers, args.compiler), indent=2))
