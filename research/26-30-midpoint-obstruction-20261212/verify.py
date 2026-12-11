"""Check whether one contact midpoint admits any real tail with the stock held fixed."""
import argparse
import ctypes
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "common"))
from leech import build

INPUTS = {
    26: ("coordinates26_201236.npz", "f8a3053f0c946eb2f724c25c8967bf57c2ca095c82018a2a256dfeedef50f047"),
    27: ("d27_coordinates.npz", "ad94d28223a03a19907c5c2f15cea02ae2f499d48e7c4f180c7196ba6ceca708"),
    29: ("coordinates29_232392.npz", "049bbaa3435ab6693b4eb38d905475921771ab9754ce50afa59fe56c9cdec783"),
    30: ("coordinates30_249300.npz", "1630c4a966a0cdaa75a7daf11eaf36c49feb7c3f11090b941b5ce4909139ed1e"),
}
# Reduce the body products separately for each tail by assigning a warp
# to a (candidate, tail) pair. No atomic updates or approximate tolerances.
KERNEL = r"""
extern "C" __global__ void score(int groups, int cols, const int *offset,
                                  const float *matrix, short *out) {
    int i = blockIdx.x, p = blockIdx.y;
    int v = -128;
    for (int j = offset[i] + threadIdx.x; j < offset[i+1]; j += 32)
        v = max(v, int(matrix[(long long)p * cols + j]));
    for (int step = 16; step; step /= 2)
        v = max(v, __shfl_xor_sync(0xffffffff, v, step));
    if (threadIdx.x == 0) out[p * groups + i] = 64 - v;
}
"""


def load(d, folder):
    name, digest = INPUTS[d]
    if d == 27:
        folder = ROOT / "research/dim27_discrete_20261121/data"
    path = folder / name
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Incorrect input digest for {name}")
    with np.load(path, allow_pickle=False) as data:
        stock = data["fixed_integer" if d == 26 else "points"].astype(np.int16)
        guards = data["integer_rays"].astype(object) if d == 26 else []
    assert stock.shape[1] == d and np.all((stock.astype(np.int64)**2).sum(1) == 128)
    return stock, guards


def keys(x):
    return np.ascontiguousarray(x, dtype=np.int16).view(f"V{2*x.shape[1]}").ravel()


def midpoints(deleted):
    # All products of integral coordinates are exact in binary32. Even
    # the sum of absolute products is <= 128 by Cauchy-Schwarz.
    f = deleted.astype(np.float32)
    for start in range(0, len(f), 256):
        block = f[start:start+256]
        i, j = np.nonzero(block @ f[start:].T == 64)
        keep = i < j
        i, j = start+i[keep], start+j[keep]
        sums = deleted[i] + deleted[j]
        assert not np.any(sums % 2)
        yield sums // 2


def planes(stock, cuda):
    tails, index = np.unique(stock[:, 24:], axis=0, return_inverse=True)
    index = index.ravel()
    offsets = np.r_[0, np.bincount(index).cumsum()].astype(np.int32)
    right = stock[np.argsort(index), :24].astype(np.float32).T
    if cuda:
        import cupy as cp
        kernel = cp.RawKernel(KERNEL, "score")
        matrix = cp.asarray(right)
        starts = cp.asarray(offsets)

    def bounds(b):
        if not cuda:
            dots = b.astype(np.float32) @ right
            return (64 - np.maximum.reduceat(dots, offsets[:-1], axis=1)).astype(np.int16)
        dots = cp.asarray(b, dtype=cp.float32) @ matrix
        result = cp.empty((len(b), len(tails)), dtype=cp.int16)
        kernel((len(tails), len(b)), (32,),
               (np.int32(len(tails)), np.int32(len(stock)), starts, dots, result))
        return result.get()
    return np.ascontiguousarray(tails), bounds


def blocked(body, guards):
    # Even the tail minimizing this product leaves the cosine above 1/2.
    for ray in guards:
        a = 32 * (ray @ ray)
        b = 32 * (ray[24:] @ ray[24:])
        if body.astype(object) @ ray[:24] > isqrt(a) + isqrt(b) + 2:
            return True
    return False


def verify(d, folder, shell, exclude, cuda):
    stock, guards = load(d, folder)
    equator = ~stock[:, 24:].any(axis=1)
    kept = stock[equator, :24]
    missing = ~np.isin(keys(shell), keys(kept))
    assert missing.sum() + len(kept) == len(shell)
    deleted = shell[missing]
    tails, bounds = planes(stock[~equator], cuda)
    opposite = np.full(len(tails), -1, dtype=np.int32)
    _, i, j = np.intersect1d(keys(tails), keys(-tails), return_indices=True)
    opposite[i] = j
    counts = np.zeros(5, dtype=np.int64)
    cases = 0
    visits = 0
    step = 4096 if cuda else 512
    print(f"{d}D checking {len(deleted)} deleted endpoints", file=sys.stderr, flush=True)
    for group in midpoints(deleted):
        for start in range(0, len(group), step):
            bodies = group[start:start+step]
            assert np.all((bodies*bodies).sum(1) == 96)
            h = np.ascontiguousarray(bounds(bodies))
            work = np.zeros(len(h), dtype=np.int64)
            kind = np.zeros(len(h), dtype=np.int32)
            opened = exclude(d-24, len(tails), len(h), tails.ctypes.data, h.ctypes.data,
                             opposite.ctypes.data, work.ctypes.data, kind.ctypes.data)
            assert opened == np.count_nonzero(kind == 0)
            for k in np.flatnonzero(kind == 0):
                if blocked(bodies[k], guards):
                    kind[k] = 4
                else:
                    raise RuntimeError(f"Unresolved {d}D midpoint {bodies[k].tolist()}")
            counts += np.bincount(kind, minlength=5)
            cases += len(h)
            visits += int(work.sum())
    assert cases == counts.sum() > 0
    return dict(dimension=d, stock=len(stock)+len(guards), deleted=len(deleted),
                midpoints=cases, opposite_bounds=int(counts[1]), full_rank=int(counts[2]),
                interval_exclusions=int(counts[3]), guard_exclusions=int(counts[4]),
                boxes=visits, unresolved=int(counts[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int)
    parser.add_argument("--data", type=Path, default=Path.cwd())
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    shell = 2 * build().astype(np.int16)
    assert len(np.unique(keys(shell))) == 196560
    with tempfile.TemporaryDirectory() as work:
        lib = Path(work) / "boxes.so"
        subprocess.run([args.compiler, "-O3", "-std=c++17", "-shared", "-fPIC",
                        str(HERE / "boxes.cpp"), "-o", str(lib)], check=True)
        exclude = ctypes.CDLL(str(lib)).exclude
        exclude.argtypes = [ctypes.c_int]*3 + [ctypes.c_void_p]*5
        results = []
        for d in args.dimensions or INPUTS:
            if d not in INPUTS:
                parser.error(f"unsupported dimension {d}")
            record = verify(d, args.data, shell, exclude, args.cuda)
            print(record, file=sys.stderr, flush=True)
            results.append(record)
        print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
