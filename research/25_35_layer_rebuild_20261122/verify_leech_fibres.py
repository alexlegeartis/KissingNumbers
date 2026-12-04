"""Check contracted two-point fibres against the non-equatorial 27D points."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np


SOURCE = Path(__file__).resolve().parents[1] / "dim27_discrete_20261121"
sys.path.insert(0, str(SOURCE))
from source import OCTAD, COMPLEMENT, leech_shell

FILE = SOURCE / "data/d27_midpoint_switch.npz"
SCALE = 10**6


def prepare():
    with np.load(FILE) as archive:
        raw = archive["points"].astype(np.int64)
    assert raw.shape == (210108, 27) and np.all((raw * raw).sum(axis=1) == 128)
    X = raw[(raw[:, 24:] != 0).any(axis=1)].astype(np.float64)
    assert np.max(np.abs(X)) <= 11

    shell = 2 * leech_shell().astype(np.int64)
    chosen = shell[(shell[:, OCTAD] ** 2).sum(axis=1) == 32]
    _, groups, multiplicity = np.unique(
        chosen[:, COMPLEMENT], axis=0, return_inverse=True, return_counts=True
    )
    assert len(multiplicity) == 61440 and np.all(multiplicity == 2)
    first, second = chosen[np.argsort(groups)].reshape(-1, 2, 24).transpose(1, 0, 2)
    assert np.array_equal(first[:, OCTAD], -second[:, OCTAD])
    assert np.array_equal(first[:, COMPLEMENT], second[:, COMPLEMENT])
    a, w = np.zeros_like(first), np.zeros_like(first)
    a[:, OCTAD] = first[:, OCTAD]
    w[:, COMPLEMENT] = first[:, COMPLEMENT]
    assert np.all((a * a).sum(axis=1) == 32) and np.all((w * w).sum(axis=1) == 96)
    return X, a, w


def heads():
    for size in (1, 2, 3):
        for axes in combinations(range(3), size):
            for signs in product((-1, 1), repeat=size):
                tail = np.zeros(3, dtype=np.int64)
                tail[list(axes)] = signs
                yield size, tail


def parameters(size):
    # Each row gives the A coefficient, the W coefficient, and the tail
    # coefficient. The radical terms have denominator 3. The head
    # normalization (division by sqrt(size)) is already absorbed.
    triangle_radical = (6, 3, 2)[size - 1]
    # sqrt(128/3) / sqrt(2) = 8 sqrt(3)/3 and
    # sqrt(128/3) / sqrt(3) = 8 sqrt(2)/3.
    yield "triangle", 0, (2, 2), (8, triangle_radical)
    for a in (-1, 1):
        yield "triangle", a, (2, 2), (-4, triangle_radical)
    prism_tail = ((12, 2), (12, 1), (4, 6))[size - 1]
    for a, sign in product((-1, 1), repeat=2):
        yield "prism", a, (1, 6), (sign * prism_tail[0], prism_tail[1])


def integer_bracket(values, coefficient, radical):
    center = coefficient * values * isqrt(radical * SCALE**2)
    error = np.abs(coefficient * values) if radical != 1 else np.zeros_like(values)
    return center, error


def compare(job):
    tail, parameters = job
    family, a, (wc, wr), (tc, tr) = parameters
    body, body_error = integer_bracket(W, wc, wr)
    body += a * 3 * SCALE * A
    tail_center, tail_error = integer_bracket(tail, tc, tr)

    # The scores below only determine processing order. Every exclusion
    # uses a certified lower bound from integer square-root enclosures.
    score = X[:, 24:] @ tail_center
    order = np.argsort(-score)
    lead = order[:2200]
    Y = X[lead, :24] / np.sqrt(128)
    overlap = np.zeros(len(Y))
    used = np.zeros(len(Y), dtype=bool)
    chosen = []
    for _ in range(192):
        j = int(np.argmax(np.where(used, -1000, score[lead] / (3 * SCALE) - 26 * overlap)))
        chosen.append(lead[j])
        used[j] = True
        overlap = np.maximum(overlap, np.maximum(Y @ Y[j] - .20, 0) ** 2)
    order = np.r_[chosen, order[~np.isin(order, chosen)]]
    upper = np.ascontiguousarray(X[order, :24].T)
    absolute = np.abs(upper)
    tail_lower = X[order, 24:] @ tail_center - np.abs(X[order, 24:]) @ tail_error
    threshold = 64 * (3 * SCALE) - tail_lower

    # GEMM represents exact products and sums of integers at these sizes.
    entry_bound = max(int(np.max(np.abs(body))), int(np.max(body_error)),
                      int(np.max(np.abs(tail_center))), int(np.max(tail_error)))
    assert 2 * 27 * entry_bound * 11 + 64 * 3 * SCALE < 2**53
    body = body.astype(np.float64)
    body_error = body_error.astype(np.float64)
    survivors = 0
    for start in range(0, len(A), 512):
        rows = np.arange(start, min(start + 512, len(A)))
        costs = np.zeros(len(rows), dtype=np.int32)
        for low, high in zip(
            (0, 64, 192, 416, 800, 1600, 3200, 6400),
            (64, 192, 416, 800, 1600, 3200, 6400, len(X)),
        ):
            if len(rows) == 0:
                break
            lower = body[rows] @ upper[:, low:high] - body_error[rows] @ absolute[:, low:high]
            costs += (lower > threshold[low:high]).sum(axis=1).astype(np.int32)
            keep = costs < 6
            rows, costs = rows[keep], costs[keep]
        survivors += len(rows)
    return family, survivors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    assert args.workers >= 1
    global X, A, W
    X, A, W = prepare()
    jobs = [(tail, p) for size, tail in heads() for p in parameters(size)]
    report = {"triangle": 0, "prism": 0}
    with ProcessPoolExecutor(args.workers, mp_context=get_context("fork")) as pool:
        for family, survivors in pool.map(compare, jobs, chunksize=1):
            report[family] += survivors
    print(json.dumps({
        "source_sha256": sha256(FILE.read_bytes()).hexdigest(),
        "labelled_candidates": len(jobs) * len(A),
        "fibres": len(A),
        "non_equatorial_source_points": len(X),
        "minimum_certified_conflicting_rows_for_elimination": 6,
        "surviving_candidates": report,
    }, indent=2))


if __name__ == "__main__":
    main()
