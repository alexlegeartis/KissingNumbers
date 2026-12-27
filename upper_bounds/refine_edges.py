"""Search for a smaller coupled bound, then check it with the integer verifier."""

import argparse
import ctypes as ct
import hashlib
import json
import lzma
import math
import os
import re
import subprocess
import tempfile
from functools import partial
from pathlib import Path

import numpy as np

from . import edge_basis as basis
from .__main__ import ADAPTIVE, EXT, HERE, RUN, compile_checker, read_edges, read_refined, triple
from .coupled import coupled
from .refine_9 import dyadic_blocks, linearize, minimax


def library(path):
    subprocess.run([
        os.getenv("CXX", "c++"), "-std=c++17", "-O3", "-march=native",
        "-shared", "-fPIC", str(HERE / "edge_search.cpp"), "-o", str(path),
    ], check=True)
    lib = ct.CDLL(str(path))
    buf = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    i = ct.c_int
    lib.peaks.argtypes = [i, i, i, ct.c_double, buf, buf, buf, buf, i]
    lib.peaks.restype = i
    lib.polish.argtypes = [i, i, ct.c_double, buf, buf, i, i, buf, buf, i]
    lib.polish.restype = None
    return lib


def select(points, score, limit):
    """Deduplicate near-coincident peaks in decreasing order of violation."""
    order = np.argsort(score)[::-1]
    first = np.unique(points[order].round(5), axis=0, return_index=True)[1]
    return order[np.sort(first)[:limit]]


def dimension(n, k):
    return math.sqrt(math.comb(n + k - 1, k) - (math.comb(n + k - 3, k - 2) if k >= 2 else 0))


def seed(n, refined=False):
    rows = read_edges(json.loads((RUN / "certificates.json").read_text()))
    row = (read_refined(rows) if refined else rows)[str(n)]
    directory = ADAPTIVE if refined else EXT
    raw = lzma.decompress((directory / row["blocks"]).read_bytes())
    data = json.loads(raw)
    if (hashlib.sha256(raw).hexdigest() != row["sha256"]
            or (data["n"], data["N"], data["bits"]) != (n, row["N"], 232)):
        raise ValueError("unexpected coupled seed")
    return data


class Search:
    def __init__(self, data, gain, degree, jacobi, lib):
        self.n = data["n"]
        self.size = data["N"] - gain
        self.jacobi = jacobi
        self.lib = lib
        self.d = d = max(degree, len(data["Y"]) - 1)
        if not (25 <= self.n <= 48 and 3 <= self.size < data["N"] and 24 <= d <= 52):
            raise ValueError("invalid search parameters")
        self.unit = 0.00012 * self.size
        self.evaluate = partial(basis.evaluate, jacobi=jacobi)
        b, blocks = basis.start(data, jacobi)
        extra = d + 1 - len(blocks)
        self.b = np.pad(b, (0, 2 * d - len(b)))
        self.blocks = [np.pad(g, ((0, extra), (0, extra))) for g in blocks]
        self.blocks.extend(np.zeros((i, i)) for i in range(extra, 0, -1))
        self.changes = []
        x = 0.75 * np.cos(np.linspace(0, np.pi, 128)) - 0.25
        for k, g in enumerate(self.blocks[:12]):
            weighted = (1 - x * x)[:, None] ** (k / 2) * self.evaluate(x, d - k, k)
            _, values, vectors = np.linalg.svd(weighted, full_matrices=False)
            change = vectors.T * np.minimum(200, 7 / (values + 1e-8))
            # A right rotation preserves the Gram matrix. Retain every column,
            # while putting the most influential seven first for the search.
            _, _, rotation = np.linalg.svd(np.linalg.solve(change, g), full_matrices=False)
            self.blocks[k] = g @ rotation.T
            self.changes.append(change * min(dimension(self.n, k)**0.4, 500))
        self.keep = np.empty((0, 3))
        self.cuts = np.empty((0, 3))

    def grid(self, b, blocks, resolution):
        """Locate angular lattice peaks, evaluating each pair of edges just once."""
        x = -np.cos(np.arange(2 * resolution + 1) * np.pi / (3 * resolution))
        n, m = self.n, self.size - 1
        prev, cur = np.ones_like(x), x
        axis = np.full_like(x, b.sum() / m)
        for k, a in enumerate(b, 1):
            axis += a * cur
            prev, cur = cur, ((2 * k + n - 2) * x * cur - k * prev) / (k + n - 2)
        gram = np.empty((len(x), len(x), self.d + 1))
        for k, g in enumerate(blocks):
            values = self.evaluate(x, self.d - k, k) @ g
            gram[:, :, k] = values @ values.T
            axis += np.diag(gram[:, :, k]) * (1 - x*x)**k / m
        out = np.empty((1800, 3))
        count = self.lib.peaks(n, self.d, resolution, self.size, x, axis, gram, out, len(out))
        if count <= 0:
            raise ArithmeticError("empty angular grid")
        return out[:count]

    def polish(self, b, blocks, z, iterations):
        angles = np.ascontiguousarray(z.copy())
        values = np.empty(len(z))
        self.lib.polish(self.n, self.d, self.size, b, np.concatenate([g.ravel() for g in blocks]),
                        int(self.jacobi), len(z), angles, values, iterations)
        if not np.all(np.isfinite(values)):
            raise ArithmeticError("nonfinite local maximum")
        return (-np.cos(np.pi * angles)).clip(-1, 0.5), values

    def model(self, points, b, blocks, changes=()):
        value, pair, scale, gradients = linearize(
            points, blocks, b, changes, n=self.n, size=self.size, basis_fn=self.evaluate,
        )
        weight = (self.size - 1)**2 / (self.unit * np.clip(scale, 0.25, 20))
        return value * weight, weight, pair, gradients

    @staticmethod
    def angles(x):
        return np.arccos(-x.clip(-1, 0.5)) / np.pi

    def sample(self, resolution):
        b, blocks = self.b, self.blocks
        z = np.vstack((self.grid(b, blocks, resolution), self.angles(self.keep[:90]),
                       self.angles(self.cuts)))
        x, _ = self.polish(b, blocks, z, 7)
        score = self.model(x, b, blocks)[0]
        return x[select(x, score, 430)], score.max()

    def update(self, x, step, margin, resolution):
        """Minimize the norm of the update plus a scaled maximum violation."""
        n, m = self.n, self.size - 1
        b, blocks = self.b, self.blocks
        changes = [c * (step * math.sqrt(self.unit) / m) for c in self.changes]
        rates = np.array([min(m, dimension(n, j)) for j in range(1, len(b) + 1)])
        rates *= step * self.unit / m**2
        width = len(b) + sum(7 * len(c) for c in changes)
        matrix = np.empty((0, width))
        history = np.empty((0, 3))
        rhs = np.empty(0)
        # Keep pair coefficients nonnegative. Put a floor under t so a
        # feasible iterate need not spend more of its margin to reduce t.
        bounds = np.zeros((len(b) + 1, width))
        np.fill_diagonal(bounds[:-1], -1)
        for sub in range(5):
            f, weights, pair, gradients = self.model(x, b, blocks, changes)
            rows = np.column_stack([pair * rates, *gradients])
            matrix = np.vstack((matrix, rows * weights[:, None]))
            rhs = np.r_[rhs, f]
            history = np.vstack((history, x))
            p, t, dual = minimax(
                np.vstack((matrix, bounds)), np.r_[rhs, -b / rates, -margin],
                np.r_[np.ones(len(rhs)), np.zeros(len(b)), 1.0], tol=1e-9,
            )
            trial = np.maximum(0, b + p[:len(b)] * rates)
            factors = blocks.copy()
            pos = len(b)
            for k, change in enumerate(changes):
                end = pos + 7 * len(change)
                factors[k] = blocks[k].copy()
                factors[k][:, :7] += change @ p[pos:end].reshape(-1, 7)
                pos = end
            if sub % 2 == 0:
                z = self.grid(trial, factors, resolution + 9 * (sub % 3))
                z = np.vstack((z, self.angles(self.cuts)))
                if sub:
                    z = np.vstack((z, self.angles(x)))
            points, _ = self.polish(trial, factors, z, 4)
            score = self.model(points, trial, factors)[0]
            z = self.angles(points)
            idx = np.argsort(dual[:len(rhs)])[::-1][:570]
            history, matrix, rhs = history[idx], matrix[idx], rhs[idx]
            if score.max() < -margin * 0.27:
                break
            x = points[select(points, score, 162)]
        self.keep = history[:325]
        self.b, self.blocks = trial, factors
        return t, score.max()

    def candidate(self):
        scale = basis.normalization(self.size)
        transform = partial(basis.coefficients, jacobi=self.jacobi)
        return dict(n=self.n, N=self.size, bits=232,
                    b=[round(float(v) * 2**232 * scale) for v in self.b],
                    Y=dyadic_blocks(self.blocks, scale, transform))


    def refine(self, exe, steps, step, margin, threads):
        """Return a witness only after an exact pass. Reuse failed box centers."""
        for i in range(steps + 1):
            points, worst = self.sample((106, 128, 149, 114, 135, 161, 142, 162)[i % 8])
            if worst < -0.23 * margin or i == steps:
                more, other = self.sample(172)
                worst = max(worst, other)
                points = np.vstack((points, more[:90]))
                if worst < 0:
                    data = self.candidate()
                    volume, axis, _, _ = coupled(self.n, self.size, data)
                    try:
                        status = triple(exe, self.d, volume, edge=axis, threads=threads)
                    except ValueError as error:
                        cell = re.search(r"cell (-?\d+) (-?\d+) (-?\d+)", str(error))
                        if cell is None:
                            raise
                        center = np.array([int(t) / 2**33 for t in cell.groups()])
                        # A cell can straddle the Gram boundary. Move the
                        # smallest angle into the feasible interval.
                        z = np.sort(self.angles(center))
                        z[0] = max(z[0], abs(1 - z[1] - z[2]))
                        self.cuts = np.vstack((self.cuts, -np.cos(np.pi * z)))
                        print(f"Adding a cut near {center}", flush=True)
                    else:
                        print(status, flush=True)
                        return data
            if i == steps:
                break
            x = np.vstack((points, self.keep, self.cuts))
            predicted, trial = self.update(x, step, margin, 96 + 12 * (i % 3))
            print(f"Step {i+1}  sample {worst:.5g}  model {predicted:.5g}  trial {trial:.5g}",
                  flush=True)
            if i % 3 == 2:
                step *= 0.74
        raise RuntimeError("no certified improvement within the iteration budget")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int, choices=range(25, 49))
    parser.add_argument("--from-refined", action="store_true", help="use the latest witness")
    parser.add_argument("--gain", type=int, default=1, help="decrease from the seed upper bound")
    parser.add_argument("--degree", type=int, default=32, help="minimum tensor degree")
    parser.add_argument("--basis", choices=("jacobi", "chebyshev"), default="jacobi")
    parser.add_argument("--step", type=float, default=0.006)
    parser.add_argument("--steps", type=int, default=12)
    parser.add_argument("--margin", type=float, default=0.004)
    parser.add_argument("--threads", type=int, default=1, help="threads for the proof check")
    parser.add_argument("--out", type=Path, required=True, help="new .json.xz file")
    args = parser.parse_args()
    if not (1 <= args.threads <= 127 and 0 <= args.degree <= 52 and args.gain > 0
            and args.steps >= 0 and 0 < args.step <= 1 and 0 < args.margin <= 1):
        parser.error("invalid search parameters")
    if args.out.exists():
        parser.error("choose a new output file")
    with tempfile.TemporaryDirectory() as temp:
        lib = library(Path(temp) / "peaks.so")
        check = Path(temp) / "check"
        compile_checker(check)
        data = seed(args.dimension, args.from_refined)
        opt = Search(data, args.gain, args.degree, args.basis == "jacobi", lib)
        result = opt.refine(check, args.steps, args.step, args.margin, args.threads)
    raw = json.dumps(result, separators=(",", ":")).encode()
    with args.out.open("xb") as f:
        f.write(lzma.compress(raw, preset=2))
    print(f"tau({args.dimension}) <= {result['N'] - 1}  sha256 {hashlib.sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
