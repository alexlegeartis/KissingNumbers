"""Numerically refine a 9D witness, then prove it using the exact checker."""

import argparse
import hashlib
import json
import lzma
import math
import tempfile
import time
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev
from scipy import linalg

from .__main__ import NINE, bisector_grid, compile_checker, triple
from .common import capacities
from .coupled import coupled
from .kernel import matmul

N = 362
M = N - 1
DEGREE = 32
SEED = "fb11e16cfe0609e43fbe14762fd2cf7f99d9e2cbf3cc3e3ebfb43752b761faf2"


def warm_start():
    path = NINE / "warm_9.npz"
    if hashlib.sha256(path.read_bytes()).hexdigest() != SEED:
        raise ValueError("unexpected warm start")
    with np.load(path, allow_pickle=False) as data:
        flat = data["factors"]
        factors = []
        for width in range(DEGREE + 1, 0, -1):
            factors.append(flat[:width**2].reshape(width, width))
            flat = flat[width**2:]
        return data["points"], data["b"], data["alpha"], factors


def penalties(x):
    """Columns are the 68 bisector and 159 common-neighbor inequalities."""
    s = x[:, [1, 2, 0]] + x[:, [2, 0, 1]]
    delta = x[:, [1, 2, 0]] - x[:, [2, 0, 1]]
    length = 1 + x
    hinge = (N - 2) * np.maximum(0, s * s - length)
    hats = np.maximum(0, 1 - np.abs(x[:, :, None] * 16 - np.arange(-15, 9)))

    def average(weights, values):
        return np.einsum("ijk,ij->ik", weights, values) / 3

    columns = [
        average(hats[:, :, :15], np.minimum(length, -9 * x) - hinge * (s >= 0)),
        average(hats, length - hinge * (s <= 0)),
        average(hats[:, :, 16:], 2 * (1 - x) - (N - 2) * np.maximum(0, delta**2 - 1 + x)),
    ]
    limits = [(-9, -5), (-6, -3), (-5, -3), (-4, -2), (-3, -2), (-3, -2), (-2, -1)]
    for k, (lo, hi) in enumerate(limits, 1):
        offset = (k + 2) * length
        budget = k * np.maximum(0, k + 1 - offset)
        charge = (N - 2) * np.maximum(0, (k + 1) * np.maximum(0, s)**2 - offset)
        columns.append(average(hats[:, :, 15 + lo:16 + hi], budget - charge))
    hats = np.maximum(0, 1 - np.abs(x[:, :, None] * 64 - np.arange(-30, 23)))
    for e, counts in zip((16, 64, 256), np.array(capacities()).reshape(3, -1)):
        charge = (N - 2) * np.maximum(0, 1 + e * (s - 1))
        columns.append(hats.sum(axis=1) * counts / 3 - average(hats, charge))
    return np.column_stack(columns)


def dimension(k):
    return math.sqrt(math.comb(8 + k, k) - (math.comb(k + 6, k - 2) if k >= 2 else 0))


def transforms(factors, step):
    """Condition the first eleven blocks for steps in the Chebyshev basis."""
    x = 0.75 * np.cos(np.linspace(0, np.pi, 128)) - 0.25
    out = []
    for k, block in enumerate(factors[:11]):
        basis = chebyshev.chebvander((4 * x + 1) / 3, len(block) - 1)
        weight = (1 - x * x) ** (k / 2)
        _, values, vectors = np.linalg.svd(weight[:, None] * basis, full_matrices=False)
        change = vectors.T * np.minimum(200, 7 / (values + 1e-8))
        out.append(change * step / N * min(dimension(k), np.sqrt(N) * 2))
    return out


def linearize(x, factors, b, changes, *, n=9, size=N, basis_fn=None):
    """Compute F and differentiate the first seven columns of each active block."""
    m = size - 1
    nodes = x.ravel()
    pairs = [np.ones_like(nodes), nodes]
    for k in range(1, len(b)):
        pairs.append(((2 * k + n - 2) * nodes * pairs[-1] - k * pairs[-2]) / (k + n - 2))
    pair = np.array(pairs[1:]).T.reshape(len(x), 3, len(b)).mean(axis=1)
    if basis_fn is None:
        basis = chebyshev.chebvander((4 * nodes + 1) / 3, len(factors) - 1)
    kernel = x[:, [2, 0, 1]] - x * x[:, [1, 2, 0]]
    weight = 1 - x * x
    cross = weight * weight[:, [1, 2, 0]]
    q = last = power = np.ones_like(x)
    diagonal = off = 0
    derivatives = []
    for k, block in enumerate(factors):
        basis_k = (basis[:, :len(block)] if basis_fn is None
                   else basis_fn(nodes, len(block) - 1, k))
        z = (basis_k @ block).reshape(len(x), 3, -1)
        diagonal = diagonal + power * np.sum(z * z, axis=2)
        off = off + q * np.sum(z * z[:, [1, 2, 0]], axis=2)
        if k < len(changes):
            u = z[:, :, :7]
            grad = u * (2 * power[:, :, None] / m)
            w = (1 - 1 / m) * q[:, :, None]
            grad += w * u[:, [1, 2, 0]] + (w * u)[:, [2, 0, 1]]
            jac = basis_k.reshape(len(x), 3, -1).transpose(0, 2, 1) @ grad / 3
            jac = np.einsum("pik,ij->pjk", jac, changes[k], optimize=True)
            derivatives.append(jac.reshape(len(x), -1))
        power = power * weight
        q, last = ((n - 3 + 2 * k) * kernel * q - k * cross * last) / (n - 3 + k), q
    off = off.mean(axis=1)
    scale = diagonal.mean(axis=1) + b.sum() - off
    return off + pair @ b + scale / m, pair + 1 / m, scale, derivatives


def minimax(matrix, residual, u, tol=1e-8):
    """Predictor-corrector steps for min 0.5 ||p||² + t subject to A p + r <= u t."""
    weights = np.maximum(1, np.linalg.norm(matrix, axis=1))
    a = matrix / weights[:, None]
    r = residual / weights
    u = u / weights
    gram = a @ a.T
    size = len(r)
    eye = np.diag_indices(size)
    y = np.ones(size)
    y /= u @ y
    t = 0
    z = np.maximum(gram @ y - r, 0) + 0.1
    for _ in range(45):
        err = r - gram @ y - u * t
        dual = 1 - u @ y
        gap = z @ y
        if gap < tol and np.max(np.abs(err + z)) < tol:
            break
        diag = z / y
        hessian = gram.copy()
        hessian[eye] += diag + 1e-14
        try:
            factor = linalg.cho_factor(hessian, check_finite=False)
        except np.linalg.LinAlgError:
            hessian[eye] += 1e-10
            factor = linalg.cho_factor(hessian, check_finite=False)
        q = linalg.cho_solve(factor, u, check_finite=False)
        correction = 0
        for stage in range(2):
            w = linalg.cho_solve(factor, err + correction, check_finite=False)
            dt = (u @ w - dual) / (q @ u)
            dy = w - q * dt
            dz = correction - z - diag * dy
            sy = 1 / max(1, np.max(-dy / y))
            sz = 1 / max(1, np.max(-dz / z))
            if stage == 0:
                mu = min(1.0, (y + sy * dy) @ (z + sz * dz) / gap)**3 * gap / size
                correction = (mu - dy * dz) / y
        y += 0.993 * sy * dy
        z += 0.993 * sz * dz
        t += 0.993 * sz * dt
    return -a.T @ y, t, y / weights


def refine():
    x, b, alpha, factors = warm_start()
    fees = penalties(x)
    step = 0.043
    changes = transforms(factors, step)
    bs = step * np.minimum(N, [dimension(k) for k in range(1, len(b) + 1)]) / N**2
    rates = 70 * step / M**2 * np.ones(len(alpha))
    rates[68:] /= 20
    active = np.zeros(0, dtype=int)
    for iteration in range(4):
        value, pair, scale, jac = linearize(x, factors, b, changes)
        norm = np.clip(scale, 0.55, 2.0)
        residual = (value + fees @ alpha) * M**2 / norm
        a = np.column_stack([pair * bs, fees * rates, *jac]) * M**2 / norm[:, None]
        nonnegative = -np.eye(len(b) + len(alpha), a.shape[1])
        order = residual.argsort()[::-1]
        first = np.unique(x[order].round(2), axis=0, return_index=True)[1]
        ix = np.unique(np.r_[order[np.sort(first)[:500]], active])
        for _ in range(7):
            p, t, y = minimax(
                np.vstack([a[ix], nonnegative]),
                np.r_[residual[ix], -b / bs, -alpha / rates],
                np.r_[np.ones(len(ix)), np.zeros(len(nonnegative))],
            )
            gap = a @ p + residual
            ranked = ix[y[:len(ix)].argsort()[::-1]]
            active = ranked[:400]
            if gap.max() - t <= 1e-5:
                break
            ix = np.unique(np.r_[ranked[:530], gap.argsort()[::-1][:245]])
        print(f"Step {iteration + 1}   predicted sample maximum {gap.max():.6g}", flush=True)
        rate = 0.86
        db, da, df = np.split(p, [len(b), len(nonnegative)])
        b += rate * (np.maximum(b + db * bs, 0) - b)
        alpha += rate * (np.maximum(alpha + da * rates, 0) - alpha)
        for k, change in enumerate(changes):
            cut = len(change) * 7
            factors[k][:, :7] += rate * (change @ df[:cut].reshape(-1, 7))
            df = df[cut:]
    return b, alpha, factors


def monomials(d):
    """Coefficient rows of 3^d T_j((4x+1)/3), 0 <= j <= d."""
    rows = [[0] * (d + 1) for _ in range(d + 1)]
    rows[0][0] = 1
    if d:
        rows[1][:2] = [1, 4]
    for j in range(2, d + 1):
        for i in range(d + 1):
            rows[j][i] = 2 * rows[j - 1][i] - 9 * rows[j - 2][i]
            if i:
                rows[j][i] += 8 * rows[j - 1][i - 1]
    return [[x * 3**(d - j) for x in row] for j, row in enumerate(rows)]


def dyadic_blocks(factors, scale, basis):
    """Rebuild the dyadic Gram blocks. Positive definiteness is checked later."""
    blocks = []
    for k, block in enumerate(factors):
        d = len(block) - 1
        den = 3**(2 * d)
        fixed = [[round(float(x) * 2**112) for x in row] for row in block]
        w = matmul(list(zip(*basis(d, k))), fixed)
        gram = matmul(w, list(zip(*w)))
        blocks.append([
            [(scale * 256 * row[j] + den // 2) // den + 50 * (i == j)
             for j in range(i, d + 1)]
            for i, row in enumerate(gram)
        ])
    return blocks


def candidate(b, alpha, factors):
    scale = 16
    blocks = dyadic_blocks(factors, scale, lambda d, k: monomials(d))
    return dict(n=9, N=N, bits=232, Y=blocks,
                b=[round(float(v) * 2**232 * scale) for v in b],
                grid=46, prices=[round(float(v) * scale * 2**46 / 3) for v in alpha])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="Threads for exact replay")
    parser.add_argument("--output", type=Path, help="Write a verified .json.xz file")
    args = parser.parse_args()
    if not 1 <= args.jobs <= 127:
        parser.error("--jobs must be between 1 and 127")
    start = time.monotonic()
    data = candidate(*refine())
    elapsed = time.monotonic() - start
    print(f"Numerical refinement and conversion took {elapsed:.2f} s", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        compile_checker(exe)
        volume, axis, bits, margin = coupled(9, N, data)
        volume, axis, terms = bisector_grid(data, bits, volume, axis)
        status = triple(exe, DEGREE, volume, edge=axis, bisectors=terms, threads=args.jobs)
    print(f"{status} tau(9) <= {N - 1} margin={margin} total={time.monotonic() - start:.2f} s")
    if args.output:
        raw = json.dumps(data, separators=(",", ":")).encode()
        with args.output.open("xb") as stream:
            stream.write(lzma.compress(raw))


if __name__ == "__main__":
    main()
