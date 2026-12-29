"""Optimize projected 49–96D witnesses. Only an exact improvement can be saved."""

import argparse
import hashlib
import json
import lzma
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as R
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import csr_matrix

from .__main__ import check_band, read_bands
from .bands import evaluate, intersection_capacity, projected_capacity
from .refine_edges import dimension
from .two_point import U


def basis(n, d, x):
    """Normalized Gegenbauer values on a vector of points."""
    p = [np.ones_like(x), x]
    for k in range(1, d):
        p.append(((2 * k + n - 2) * x * p[-1] - k * p[-2]) / (n + k - 2))
    return np.column_stack(p[:d + 1])


def derivatives(n, c, x):
    """Use P'_k = k(k+n-2)/(n-1) P_{k-1} in dimension n+2."""
    result = []
    for _ in range(2):
        k = np.arange(1, len(c))
        c = c[1:] * k * (k + n - 2) / (n - 1)
        n += 2
        result.append(basis(n, len(c) - 1, x) @ c if len(c) else np.zeros_like(x))
    return np.array(result)


def newton(left, right, slope):
    x = (left + right) / 2
    for _ in range(5):
        g, h = slope(x)
        x = (x - g / np.where(h == 0, 1, h)).clip(left, right)
    return x


def peaks(n, c, end=0.5):
    grid = np.linspace(-1, end, 4001)
    v = basis(n, len(c) - 1, grid) @ c
    i = np.where((v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:]))[0] + 1
    return newton(grid[i - 1], grid[i + 1], lambda x: derivatives(n, c, x))


def moving_peaks(n, f, q, h, ends, counts):
    """Bracket separately on each side of a jump in the common count."""
    start = 2 * h * h - 1
    grid = np.unique(np.r_[np.linspace(start, 0.5, 751), ends[ends > start]])
    left, right = grid[:-1], grid[1:]
    m = counts[np.searchsorted(ends, right)]
    scale = 1 / (1 - h * h)

    def slope(x):
        dq = derivatives(n - 1, q, (x - h * h) * scale)
        return derivatives(n, f, x) + dq * m * np.array([[scale], [scale**2]])

    i = (slope(left)[0] > 0) & (slope(right)[0] < 0)
    m = m[i]
    return newton(left[i], right[i], slope)


def minimize(cost, matrix):
    """All variables are nonnegative. The first column is fixed at one."""
    scale = 1 / np.max(abs(matrix), axis=1)
    a = csr_matrix(matrix[:, 1:] * scale[:, None])
    m, n = a.shape
    lp = highspy.Highs()
    for key, value in [
        ("output_flag", False), ("threads", 1), ("solver", "simplex"),
        ("presolve", "off"), ("primal_feasibility_tolerance", 1e-10),
        ("dual_feasibility_tolerance", 1e-10), ("small_matrix_value", 1e-12),
    ]:
        lp.setOptionValue(key, value)
    lp.addVars(n, np.zeros(n), np.full(n, np.inf))
    lp.changeColsCost(n, np.arange(n, dtype=np.int32), cost)
    lp.addRows(m, np.full(m, -np.inf), -scale, a.nnz, a.indptr, a.indices, a.data)
    lp.run()
    if lp.getModelStatus() != highspy.HighsModelStatus.kOptimal:
        return None
    return np.maximum(0, lp.getSolution().col_value)


def caps(n, row, mesh):
    h = np.array([float(R(x)) for x, _, _ in row["caps"]])
    if mesh and len(h):
        low = h[h <= 0.708]
        extra = []
        if len(low):
            step = max(1e-6, (low.max() - low.min() + 0.001) / mesh)
            extra = np.arange(max(0.5000001, low.min() - 6 * step),
                              min(0.707107, low.max() + 7 * step), step)
        # Just beyond each jump in the negative-product norm bound.
        jumps = np.sqrt(0.5 + 0.5 / np.arange(2, n)) + 1e-11 if h.max() > 0.704 else []
        h = np.unique(np.r_[h, extra, jumps].round(11))
    deep = (h + np.sqrt(3 * (1 - h**2))) / 2
    deep = np.maximum(h, np.ceil(deep * 1e13 + 1) * 1e-13)
    counts = [projected_capacity(n, R(str(t)) ** 2) for t in h]
    return h, deep, np.array(counts, dtype=float)


def intervals(n, a, nodes):
    start = 2 * a * a - 1
    shifts = np.array([0, 1e-6, 1e-5, 3e-5, 1e-4, 2e-4, 0.0013, 0.003, 0.008])
    ends = np.unique(np.r_[np.linspace(-0.5, 0.5, 41),
                            (nodes[:, None] + shifts).ravel()].round(12))
    ends = ends[(ends <= 0.5) & (ends > start)]
    counts = [intersection_capacity(n, R(str(a)), R(str(t))) for t in ends]
    return ends, np.array(counts, dtype=float)


def samples(x, a, ends, counts, stationary):
    """Try zero, both endpoints and every known positive maximum of Q."""
    z = x[x >= 2 * a * a - 1]
    m = counts[np.searchsorted(ends, z)]
    lo = np.maximum(-1, (z - 0.25) / 0.75)
    hi = (z - a * a) / (1 - a * a)
    i, j = np.where((lo[:, None] <= stationary) & (stationary <= hi[:, None]))
    return (np.r_[x, z, z, z[i]], np.r_[np.zeros_like(x), m, m, m[i]],
            np.r_[np.zeros_like(x), lo, hi, stationary[j]])


def encode(f, mass, h, deep, prices, a, contacts, q, ends):
    def dyadic(x):
        return round(float(x) * 2**108)

    def coefficients(p):
        c = list(map(dyadic, p))
        while c and not c[-1]:
            c.pop()
        return c

    fees = [[str(x), str(y), dyadic(p)] for x, y, p in zip(h, deep, prices) if dyadic(p)]
    data = dict(f=coefficients(f), mass=dyadic(mass), caps=fees)
    if dyadic(q[0]):
        data["band"] = [str(a), contacts, coefficients(q), list(map(str, ends))]
    return data


def search(n, row, *, width=None, ratio=1.0, mesh=72, extra=1, degree=None, steps=24):
    """Refine the angular grid and return a candidate with its rigorous floor."""
    band = row.get("band")
    if width is None:
        width = 0.5 - float(band[0]) if band else 0.0001
    a = round(0.5 - width, 10)
    contacts = round(ratio * (band[1] if band else row["weights"][-1] / U))
    d = len(row["f"]) - 1 + extra
    if degree is None:
        degree = len(band[2]) - 1 if band else int(6 + 0.08 * n)
    if not (0.45 < a < 0.5 and contacts > 0 and 2 <= d <= 60 and 1 <= degree <= 40
            and 0 <= mesh <= 2000 and steps > 0):
        raise ValueError("invalid search parameters")

    # The independent LP gives a natural unit for the objective. Columns
    # use square roots of harmonic dimensions, capped in each search space.
    size = sum(row["dual"]) / row["dual"][0]
    nodes = np.array(row["nodes"], dtype=float) / float(U)
    sf = np.array([min(2 * size, dimension(n, i)) for i in range(d + 1)])
    sq = np.array([min(2 * contacts, dimension(n - 1, i)) for i in range(degree + 1)])
    sq *= size / contacts**2
    ends, counts = intervals(n, a, nodes)
    h, deep, cap = caps(n, row, mesh)
    base = np.r_[np.linspace(-1, 0.5, 136), nodes, a, ends, np.minimum(ends[:-1] + 1e-11, 0.5),
                 2 * a * a - 1, -np.sqrt(0.5)]
    x = np.unique(np.r_[base, -h, -deep])
    stationary = np.array([])
    last = None
    for step in range(steps):
        t, m, s = samples(x, a, ends, counts, stationary)
        # Indicators take the more restrictive limit at a jump.
        fees = ((-t[:, None] > h) / cap + (-t[:, None] > deep) * (1 - 1 / cap))
        energy = np.maximum(0, 2 * np.minimum(t, 0)**2 - 1)
        contact = t > a
        projected = m[:, None] * basis(n - 1, degree, s) + contact[:, None]
        projected[:, 0] -= 2 * contacts * contact
        matrix = np.column_stack([basis(n, d, t) * sf, -energy * size,
                                  -fees * size, projected * sq])
        cost = np.r_[sf[1:] / size, 1.0, np.ones(len(h)), 1.0, np.zeros(degree)]
        sol = minimize(cost, matrix)
        if sol is None:
            break
        f = np.r_[1, sol[:d] * sf[1:]]
        mass = sol[d] * size
        prices = sol[d + 1:d + 1 + len(h)] * size / cap
        q = sol[d + 1 + len(h):] * sq
        last = encode(f, mass, h, deep, prices, a, contacts, q, ends)

        if step == 5 and len(h):
            # Remove unused cap columns and reset the grid once.
            active = prices > 0
            h, deep, cap = h[active], deep[active], cap[active]
            x = np.unique(np.r_[base, -h, -deep])

        shifted = f.copy()
        shifted[2] -= 2 * mass * (n - 1) / n
        negative = peaks(n, shifted)
        new = [peaks(n, f), negative[negative < -np.sqrt(0.5)]]
        stationary = peaks(n - 1, q, (0.5 - a * a) / (1 - a * a))
        stationary = stationary[basis(n - 1, degree, stationary) @ q > 0]
        for pole in (a, 0.5):
            boundary = pole**2 + (1 - pole**2) * stationary
            new.append(boundary.clip(-1, 0.5))
            new.append(moving_peaks(n, f, q, pole, ends, counts))
        z = np.unique(np.concatenate(new))
        z = z[np.min(abs(x[:, None] - z), axis=0) > 1e-12]
        if not len(z) and step > 7:
            break
        x = np.unique(np.r_[x, z])

    if last is None:
        raise RuntimeError("no LP solution")
    if "layers" in row:
        last["layers"] = row["layers"]
    last["upper"] = int(evaluate(n, last))
    return last


def verified_trial(task):
    n, seed, options = task
    data = search(n, seed, **options)
    proof = data | {key: seed[key] for key in ("lp", "dual", "nodes", "weights")}
    bound, _ = check_band(n, proof)
    if bound >= seed["upper"]:
        raise RuntimeError(f"{n}D did not improve on {seed['upper']} with these parameters")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int, choices=range(49, 97), nargs="+")
    parser.add_argument("--jobs", type=int, default=1, help="number of search processes")
    parser.add_argument("--from-projected", action="store_true", help="start at the latest bound")
    parser.add_argument("--width", type=float, help="width of the near-contact interval")
    parser.add_argument("--ratio", type=float, default=1.0, help="multiplier on contact count M")
    parser.add_argument("--mesh", type=int, default=72, help="extra cap thresholds, 0 disables")
    parser.add_argument("--extra", type=int, default=1, help="extra pair degrees")
    parser.add_argument("--degree", type=int, help="projected polynomial degree")
    parser.add_argument("--steps", type=int, default=24)
    parser.add_argument("--out", type=Path, required=True, help="new .json.xz file")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("choose a new output file")
    if not 1 <= args.jobs <= 127 or len(set(args.dimension)) != len(args.dimension):
        parser.error("choose 1 to 127 jobs and distinct dimensions")
    seeds = read_bands(earlier=not args.from_projected)
    options = dict(width=args.width, ratio=args.ratio, mesh=args.mesh,
                   extra=args.extra, degree=args.degree, steps=args.steps)
    tasks = [(n, seeds[str(n)], options) for n in args.dimension]
    if args.jobs == 1 or len(tasks) == 1:
        results = list(map(verified_trial, tasks))
    else:
        with ProcessPoolExecutor(max_workers=min(len(tasks), args.jobs)) as pool:
            results = list(pool.map(verified_trial, tasks))
    archive = dict(zip(map(str, args.dimension), results))
    raw = json.dumps(archive, separators=(",", ":"), sort_keys=True).encode()
    with args.out.open("xb") as out:
        out.write(lzma.compress(raw))
    for key, data in archive.items():
        gain = seeds[key]["upper"] - data["upper"]
        print(f"tau({key}) <= {data['upper']}  gain {gain}")
    print(f"sha256 {hashlib.sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
