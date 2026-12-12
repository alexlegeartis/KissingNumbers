"""Test non-contact midpoint bodies with squared norm 80 in 29D and 30D."""
import argparse
import ctypes
from itertools import combinations
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from segments import inputs, keys, midpoint


def columns(k, rows):
    x = rows[np.sum(rows[:, 24:]**2, axis=1) == 32]
    opposite = x.copy()
    opposite[:, 24:] *= -1
    x = x[np.isin(keys(opposite), keys(x))]
    cols = []
    for i, j in combinations(range(k), 2):
        for s in (-4, 4):
            t = np.zeros(k, dtype=np.int16)
            t[i], t[j] = 4, s
            cols.append(x[(x[:, 24:] == t).all(1), :24])
            assert np.any((rows[:, 24:] == 2*t).all(1))
            assert np.any((rows[:, 24:] == -2*t).all(1))
    return np.vstack(cols), np.cumsum([0]+list(map(len, cols))).astype(np.int32)


def candidates(z, k, fixed, screen, workers):
    bodies, offsets = columns(k, fixed)
    dots = np.empty((len(z), len(bodies)), dtype=np.int8)
    f = z.astype(np.float32)
    matrix = bodies.astype(np.float32).T
    chunks = []
    for start in range(0, len(z), 256):
        a = f[start:start+256]
        gram = a @ matrix
        assert np.max(np.abs(gram)) < 128
        dots[start:start+len(a)] = gram
        i, j = np.nonzero(a @ f[start:].T == 32)
        keep = i < j
        chunks.append(np.column_stack([i[keep]+start, j[keep]+start]).astype(np.int32))
    pairs = np.vstack(chunks)
    del chunks
    assert len(pairs) < 2**30
    live = np.empty(len(pairs), dtype=np.uint8)
    checked = screen(k, len(z), len(bodies), offsets.ctypes.data, dots.ctypes.data,
                     pairs.ctypes.data, len(pairs), live.ctypes.data, workers)
    return len(pairs), checked, pairs[live != 0]


def check(d, folder, screen, workers, exclude):
    z, common, switches = inputs(d, folder)
    x = common[0]
    pairs, detail, left = candidates(z, d-24, x, screen, workers)
    sums = z[left].sum(1, dtype=np.int16)
    assert not (sums % 2).any()
    bodies = sums//2
    assert np.all((bodies*bodies).sum(1) == 80)
    tails, bounds = midpoint.planes(x[x[:, 24:].any(1)], False)
    opposite = np.full(len(tails), -1, dtype=np.int32)
    _, i, j = np.intersect1d(keys(tails), keys(-tails), return_indices=True)
    opposite[i] = j
    for start in range(0, len(left), 256):
        h = np.ascontiguousarray(bounds(bodies[start:start+256]))
        visits = np.zeros(len(h), dtype=np.int64)
        kind = np.zeros(len(h), dtype=np.int32)
        opened = exclude(d-24, len(tails), len(h), tails.ctypes.data, h.ctypes.data,
                         opposite.ctypes.data, visits.ctypes.data, kind.ctypes.data)
        if opened:
            raise RuntimeError(f"Unresolved bodies at offset {start}")
    return dict(dimension=d, switches=len(switches), pairs=pairs, detail=detail,
                final_checks=len(left))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int, choices=(29, 30))
    parser.add_argument("--data", type=Path, default=Path("."))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    if not __debug__ or args.workers < 1:
        parser.error("Use a positive worker count and enable Python assertions")
    with tempfile.TemporaryDirectory() as work:
        lib = Path(work) / "sieve.so"
        subprocess.run([args.compiler, "-O3", "-march=native", "-std=c++17", "-shared",
                        "-fPIC", "-fopenmp", "-DTAIL_SQUARED=48", "-o", str(lib),
                        str(Path(__file__).with_name("sieve.cpp")),
                        str(midpoint.HERE / "boxes.cpp")], check=True)
        handle = ctypes.CDLL(str(lib))
        screen = handle.screen
        screen.argtypes = ([ctypes.c_int]*3 + [ctypes.c_void_p]*3
                           + [ctypes.c_int, ctypes.c_void_p, ctypes.c_int])
        exclude = handle.exclude
        exclude.argtypes = [ctypes.c_int]*3 + [ctypes.c_void_p]*5
        print(json.dumps([check(d, args.data, screen, args.workers, exclude)
                          for d in args.dimensions or (29, 30)], indent=2))
