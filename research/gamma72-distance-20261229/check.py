"""Find an offending pair of actual 6+6 rows in each December Γ72 construction."""
import argparse
from contextlib import redirect_stdout
from functools import lru_cache
from io import StringIO
from itertools import combinations, product
import json
from pathlib import Path
import runpy
import sys

import numpy as np


if not __debug__:
    raise SystemExit("Use Python without -O.")
SRC = Path(__file__).resolve().parents[2] / "verifications" / "improved"
BASE = SRC / "dim81-85-gamma72-apn-multipartite"
ROOTS = SRC / "dim77-80-gamma72-apn-coupled-tails"
P9 = SRC / "dim81-84-antipodal-tail-codes"
PACKETS = SRC / "dim82-83-gamma72-signed-packets"
P12 = SRC / "dim84-85-gamma72-norm4-tail-weave"
P13 = SRC / "dim85-gamma72-signed-apron"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def geometry():
    # Only use the integral Leech frame, glue and ordering of the B labels.
    saved = sys.argv
    try:
        sys.argv = [str(BASE / "verify.py")]
        with redirect_stdout(StringIO()):
            data = runpy.run_path(sys.argv[0])
    finally:
        sys.argv = saved
    frame = data["P"]
    F, A, B, powers = (frame[k] for k in ("F", "A", "B", "p24"))
    roots = frame["W"]
    ra, rb = (roots @ A % 2) @ powers, (roots @ B % 2) @ powers
    reps = {(int(a), int(b)): v for a, b, v in zip(ra, rb, roots, strict=True)}

    @lru_cache(None)
    def six(a, b):
        for (u, w), x in reps.items():
            y = reps.get((u ^ a, w ^ b))
            if y is None:
                continue
            t = int(x @ F @ y)
            assert abs(t) == 1
            r = x - t*y
            assert r @ F @ r == 6
            assert (r @ A % 2) @ powers == a and (r @ B % 2) @ powers == b
            return r
        raise AssertionError("Missing norm-six class")

    # The first 1024 layout entries have a zero third block. The B label
    # of the first block follows the order of the original Blist.
    a, b = data["K"][:2]
    labels = [j for j in data["Blist"] if not data["Or"](a, j) and not data["Or"](b, j)]
    assert len(labels) == 1024
    return a, b, data["H"], F, six, labels, frame["syndrome"]


def small_tails(d):
    if d == 81:
        return (read(P9 / "phases.json")["81"]["assign"],
                np.array(read(P9 / "P9a_tails.json"), dtype="i8"))
    vectors = []
    width = 5 if d == 77 else 8
    for i, j in combinations(range(width), 2):
        for sign in (-2, 2):
            v = [0]*width
            v[i], v[j] = 2, sign
            vectors.append(tuple(v))
    if d > 77:
        vectors += [(1, *s) for s in product((-1, 1), repeat=7) if s.count(-1) % 2 == 0]
    if d in (78, 79):
        vectors = [v for v in vectors if len(set(v[d-73:])) == 1]
    return read(ROOTS / "witness.json")[str(d)]["rays"], np.array(sorted(vectors), dtype="i8")


def signed_tails(d):
    folder = {82: PACKETS, 83: PACKETS, 84: P12, 85: P13}[d]
    with np.load(folder / f"witness{d}.npz", allow_pickle=False) as data:
        rows, mask = data["row"], np.unpackbits(data["full66"], axis=1, bitorder="little")
    if d == 82:
        with np.load(folder / "tail82.npz", allow_pickle=False) as data:
            a = data["A"].astype("i8")
            weight = data["c"].astype("i8")
            assert (data["B"] == 0).all()
        b, k = np.zeros_like(a), 1
    elif d == 83:
        a, b = np.loadtxt(folder / "tail83.txt", dtype="i8").reshape(-1, 11, 2).transpose(2, 0, 1)
        weight, k = np.ones(11, dtype="i8"), 2
    elif d == 84:
        a = np.array(read(folder / "tail84.json"), dtype="i8")
        b, weight, k = np.zeros_like(a), np.ones(12, dtype="i8"), 1
    else:
        def parse(t):
            return (0, int(t.split("*")[0])) if "*" in t else (int(t), 0)
        lines = (folder / "ze99.txt").read_text().splitlines()
        a, b = np.array([[parse(t) for t in s.split(",")] for s in lines], dtype="i8").transpose(2, 0, 1)
        weight, k = np.ones(13, dtype="i8"), 3
    if d != 84:
        # Keep the sign and ordering used in members() in the packet replay.
        z = np.stack((a, b), axis=2).reshape(len(a), -1)
        keep = z[np.arange(len(z)), (z != 0).argmax(axis=1)] > 0
        a, b = a[keep], b[keep]
    a, b = np.vstack((a, -a)), np.vstack((b, -b))
    assert len(a) == len(rows) and mask.shape == (len(a), 3072)
    return rows, mask, (a*weight)@a.T + k*(b*weight)@b.T, (a*weight)@b.T + (b*weight)@a.T


def collision(d, geometry_data):
    a, b, H, F, six, labels, syndrome = geometry_data
    if d <= 81:
        rows, V = small_tails(d)
        # Both tail signs occur. All 6+6 bits are restored by the old
        # comparison against 4, since changing B alone gives |dot| <= 2.
        G = np.abs(V @ V.T)
        radical = np.zeros_like(G)
        mask = np.ones((len(rows), 1024), bool)
    else:
        rows, mask, G, radical = signed_tails(d)
    for i, j in combinations(range(len(rows)), 2):
        x, color, h = map(int, rows[i])
        y, other, l = map(int, rows[j])
        if color != other or h == l or radical[x, y] or 2*G[x, y] != G[x, x]:
            continue
        assert G[y, y] == G[x, x] > 0 and radical[x, x] == radical[y, y] == 0
        for bit, z in enumerate(labels):
            if not (mask[i, bit] and mask[j, bit]):
                continue
            s, u, v = six(a, z), six(b, z ^ H[h]), six(b, z ^ H[l])
            dot = int(u @ F @ v)
            if abs(dot) != 2:
                continue
            if dot < 0:
                v = -v
            for w, phase in [(u, h), (v, l)]:
                raw = np.concatenate((s, w, np.zeros(24, dtype="i8")))
                assert syndrome(raw) == (a, b, H[phase])
                assert (s @ F @ s + w @ F @ w)//2 + 2 == 8
            # A common cyclic permutation for this color preserves every dot.
            # The two signed tails have norm 2 and dot 1.
            assert (u-v) @ F @ (u-v) == 8
            assert (s @ F @ s + u @ F @ v)//2 + 1 == 5
            return [d, i, j, color, h, l, bit, z]
    raise AssertionError(f"No counterexample found in {d}D")


def compare_original(samples, frame):
    """Cross-check the witnesses against the layouts used by the original programs."""
    a, b, H, F, six, _, _ = frame
    for folder, dimensions in [(ROOTS, range(77, 81)),
                               (SRC / "dim81-85-gamma72-apn-complete-dm", range(81, 86))]:
        saved = sys.argv
        try:
            sys.argv = [str(folder / "verify.py")]
            with redirect_stdout(StringIO()):
                original = runpy.run_path(sys.argv[0])
        finally:
            sys.argv = saved
        assert np.array_equal(F, original["F"]) and list(H) == list(original["H"])
        V = original["V6"]
        for d in dimensions:
            _, _, _, _, h, k, bit, z = samples[d]
            if d <= 80:
                assert np.array_equal(original["tail"](d-72), small_tails(d)[1])
            x, y = (original["layouts"][H[t]][1][bit] for t in (h, k))
            assert x[0] == y[0] and x[1] != y[1]
            assert abs(V[x[1]] @ F @ V[y[1]]) == 2
            for indices, phase in [(x, h), (y, k)]:
                for index, key in zip(indices, [(a, z), (b, z ^ H[phase])], strict=True):
                    assert original["A6"][index] == key
                    representative = six(*key)
                    assert (np.array_equal(V[index], representative)
                            or np.array_equal(V[index], -representative))
            print(f"{d}D layout agrees, shared row {x[0]}, changed rows {x[1]}, {y[1]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", action="store_true",
                        help="Also rebuild the original 6+6 layouts and compare every selected block.")
    args = parser.parse_args()
    data = geometry()
    samples = {}
    print("dim row_i row_j color phase_i phase_j layout_bit first_B")
    for dimension in range(77, 86):
        samples[dimension] = collision(dimension, data)
        print(*samples[dimension], flush=True)
    if args.original:
        compare_original(samples, data)
