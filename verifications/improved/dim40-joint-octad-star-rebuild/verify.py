#!/usr/bin/env python3
"""Verify the 40D joint octad/star rebuild with integer angular tests."""
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def nonnegative(x, y):
    """Decide x + y sqrt(41) >= 0."""
    x, y = int(x), int(y)
    if x >= 0 and y >= 0:
        return True
    if x < 0 and y <= 0 or x <= 0 and y < 0:
        return False
    return (x*x >= 41*y*y) if x > 0 else (41*y*y >= x*x)


def daughter_angle(p, q, norm):
    """Dot p + q sqrt(41), with daughter's squared norm 84 - 4 sqrt(41)."""
    return not nonnegative(p, q) or nonnegative(
        84*norm - 4*p*p - 164*q*q, -4*norm - 8*p*q)


def check_daughters(rows, norm):
    coeff = rows.sum(axis=1, keepdims=True) + rows
    pairs = set(zip(coeff.ravel().tolist(), (-rows).ravel().tolist()))
    check(all(daughter_angle(p, q, norm) for p, q in pairs), "daughter conflict")


def check_dense():
    p = 47
    mask = (1 << p) - 1
    r = sum(1 << j for j in {i*i % p for i in range(1, p)})
    pivots = {}
    for j in range(p):
        w = (((r << j) | (r >> (p-j))) & mask) | (1 << p)
        while w:
            k = w.bit_length()-1
            if k not in pivots:
                pivots[k] = w
                break
            w ^= pivots[k]
    check(len(pivots) == 24, "not a 24-dimensional QR code")
    left = right = np.zeros(1, dtype=np.uint64)
    for j, g in enumerate(pivots.values()):
        if j < 12:
            left = np.r_[left, left ^ np.uint64(g)]
        else:
            right = np.r_[right, right ^ np.uint64(g)]
    minimum_qr, minimum_dense = 48, 40
    projected = []
    for c in right:
        w = left ^ c
        marked = np.bitwise_count((w & 255).astype(np.uint8))
        tail = w >> 8
        k = np.bitwise_count(tail)
        minimum_qr = min(minimum_qr, int((k+marked)[w != 0].min(initial=48)))
        minimum_dense = min(minimum_dense, int(k[(marked <= 2)&(w != 0)].min(initial=40)))
        projected.append(tail[marked <= 1])
    check(minimum_qr == 12 and minimum_dense == 10, "QR distance")
    dense = np.concatenate(projected)
    check(len(dense) == len(np.unique(dense)) == 589824, "dense population")
    check(np.count_nonzero(dense == 0) == 1, "central word")
    distance = np.bitwise_count(dense[dense != 0])
    for w in set(map(int, distance)):
        check(daughter_angle(41-2*w, -1, 40) and daughter_angle(39-2*w, 1, 40),
              "dense versus daughter conflict")
    # Two distinct daughters have dot 42 - 2 sqrt(41), exactly half their norm.
    return len(distance), minimum_dense


def main():
    receipt = json.loads((HERE / "verification.json").read_text())
    path = HERE / "witness.npz"
    check(sha256(path.read_bytes()).hexdigest() == receipt["sha256"], "witness digest")
    with np.load(path, allow_pickle=False) as data:
        mask = data["supports"]
        bank = data["banks"]
    check(mask.dtype == np.uint64 and mask.ndim == 1, "support encoding")
    check(bank.dtype == np.uint8 and bank.ndim == 2 and bank.shape[1] == 6, "bank encoding")
    check(len(set(map(int, mask))) == len(mask), "duplicate support")
    check(np.all(mask < 1 << 40) and np.all(np.bitwise_count(mask) == 8), "support size")
    found = set()
    supports = []
    for w in map(int, mask):
        axes = [i for i in range(40) if w >> i & 1]
        quintuples = tuple(sum(1 << i for i in f) for f in combinations(axes, 5))
        check(found.isdisjoint(quintuples), "two supports share five axes")
        found.update(quintuples)
        supports.append(axes)

    rows = []
    used_edges = set()
    for c, a, b, d, e, positive_parity in bank.astype(int):
        axes = (a, b, d, e)
        check(len(set((c, *axes))) == 5 and max(c, *axes) < 40, "bad star coordinates")
        check(positive_parity in (0, 1), "star parity")
        used_edges.update(tuple(sorted((c, i))) for i in axes)
        for center_sign in (-2, 2):
            parity = 1 if center_sign < 0 else positive_parity
            for leaves in product((-1, 1), repeat=4):
                if leaves.count(-1) % 2 == parity:
                    row = np.zeros(40, dtype=np.int64)
                    row[c] = center_sign
                    row[list(axes)] = leaves
                    rows.append(row)
    stars = np.array(rows, dtype=np.int64).reshape(-1, 40)
    check(len(stars) == 16*len(bank), "star population")

    all_roots = []
    for i, j in combinations(range(40), 2):
        for a, b in product((-1, 1), repeat=2):
            r = np.zeros(40, dtype=np.int64)
            r[i], r[j] = a, b
            all_roots.append(r)
    all_roots = np.array(all_roots)
    bad = (all_roots @ stars.T > 2).any(axis=1) if len(stars) else np.zeros(len(all_roots), bool)
    roots = all_roots[~bad]
    check(int(bad.sum()) == 4*len(used_edges), "root cost does not match star edges")

    # Octad even signs differ on at least two coordinates on one support.
    # Distinct supports have intersection at most four. The at-most-four
    # absolute product gate also covers every signing against a star.
    if len(stars):
        check((np.abs(stars)[:, np.array(supports)].sum(axis=2) <= 4).all(),
              "star versus octad conflict")
        cross = stars @ stars.T
        np.fill_diagonal(cross, 0)
        check((cross <= 4).all(), "star conflict or repeated star")
    # Signed roots have squared norm 2, share at most two coordinates with
    # an octad, and all distinct roots have product <= 1.
    # Flat dense words have dot bounded by 8, 6, 2 against octads, stars,
    # and roots, each within its exact angular threshold.
    for l1, n in ((8, 8), (6, 8), (2, 2)):
        check(4*l1*l1 <= 40*n, "dense versus sparse conflict")
    octad = np.zeros((128, 40), dtype=np.int64)
    octad[:, :8] = [s for s in product((-1, 1), repeat=8) if s.count(-1) % 2 == 0]
    # The daughters form a coordinate-permutation orbit, so one octad
    # support tests every possible pair with a daughter.
    check_daughters(octad, 8)
    check_daughters(stars, 8)
    check_daughters(roots, 2)
    dense, distance = check_dense()
    n = dense + 40 + 128*len(mask) + len(stars) + len(roots)
    result = dict(dimension=40, dense=dense, dense_distance=distance, daughters=40,
                  octad_supports=len(mask), star_banks=len(bank), stars=len(stars),
                  root_edges_removed=len(used_edges), roots=len(roots), total=n,
                  carder=1139175, improvement=n-1139175)
    check(result == receipt["counts"] and n >= 1139176, "wrong final count")
    print(json.dumps(result, indent=2))
    print("All angle and population checks pass.")


if __name__ == "__main__":
    main()
