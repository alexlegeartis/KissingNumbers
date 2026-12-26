"""Generate integer input for a robust three-point replacement check."""
import argparse
import importlib.util
import json
from math import isqrt, pi, sin, cos, sqrt
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "verifications/improved/dim25-31-leech-recombinations"


def require(condition, label):
    if not condition:
        raise ValueError(label)


# (squared radius, required cyclic gap, product threshold times 512)
# The C++ program uses these same integer parameters.
PARAMS = [(12, 19, 8912), (16, 15, 8992), (20, 13, 9072),
          (24, 12, 9120), (32, 10, 9232)]


def grid(radius2, gap, bound, size=64):
    # The trigonometric evaluations propose a mesh. Only integer tests certify it.
    scale = 4096 if radius2 == 12 else 2048
    factor = 4*radius2
    mesh = [(round(scale * cos(2*i*pi/size)), round(scale * sqrt(factor) * sin(2*i*pi/size)))
            for i in range(size)]
    sizes = [factor*x*x + y*y for x, y in mesh]
    unit = factor*scale**2
    # sqrt(32) < 5657/1000. Use a rational upper bound on the radius.
    from fractions import Fraction as F
    radius = F(isqrt(radius2*10**8)+1, 10000)
    step = F(51,1000) if size == 64 else F(75,10000)
    error = F(5657,1000)*(step*radius + F(1,16)) + F(30,1024)
    require(F(bound,512) > 16 + error, "product threshold")
    # Sum of the two angular-coordinate errors, including the point displacements.
    angle_error = F(50,1000) if size == 64 else F(65,10000)
    cut = 1 - F(16,radius2) + 2*angle_error + F(5657,16000*radius2)
    for i, (x, y) in enumerate(mesh):
        require(999**2 * unit <= 1000**2 * sizes[i] <= 1001**2 * unit, "mesh radius")
        u, v = mesh[(i+1) % size]
        require(x*v > y*u, "counterclockwise")
        for j in range(1, gap):
            k = (i+j) % size
            a, b = mesh[k]
            d = factor*x*a + y*b
            s = sizes[i]*sizes[k]
            if j == 1:
                cover = 995100 if size == 64 else 999916
                require(d > 0 and d*d*1000000**2 >= s*cover**2, "coverage")
            if cut < 0:
                require(d >= 0 or d*d < s*cut**2, "separation")
            else:
                require(d > 0 and d*d > s*cut**2, "separation")
    require(max(abs(v) for row in mesh for v in row) < 32768, "mesh words")
    return np.array(mesh, dtype=np.int16)


def rounded_coordinate(x, squared):
    # Nearest integer to 512 sqrt(32) x / sqrt(squared).
    a = 32 * (512*int(x))**2
    q = isqrt(a // squared)
    q += 4*a >= squared*(2*q+1)**2
    return q if x >= 0 else -q


def prepare():
    spec = importlib.util.spec_from_file_location("source25", SOURCE / "verify.py")
    source = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(source)
    entry = next(r for r in json.loads((SOURCE / "claims.json").read_text())
                 if r["dimension"] == 25)
    base, wide, *_ = source.decode(entry, source.build())
    require(base.shape == (194162, 25) and not base[:, 24].any(), "equatorial sites")
    require((source.norm(base) == 32).all(), "equator norm")
    require(wide.shape == (3438, 25), "anchor count")
    rounded = []
    for row in wide:
        squared = int(row @ row)
        rounded.append([rounded_coordinate(x, squared) for x in row])
    anchors = np.array(rounded, np.int32)
    # Interleave height signs and circle classes to find blockers early.
    rng = np.random.default_rng(20261226)
    anchors = anchors[rng.permutation(len(anchors))]
    anchors = anchors[np.argsort(-np.minimum(abs(anchors[:, 24]), 1350), kind="stable")]
    require(np.max((anchors**2).sum(1)) < 2900**2, "anchor size")
    # The AVX2 kernel packs each difference of endpoint products into one
    # signed word. Every partial sum here has magnitude below 6*2900,
    # so binary32 represents these integer products and sums exactly.
    columns = anchors[:, :24].astype(np.float32).T
    for i in range(0, len(base), 2048):
        values = base[i:i+2048, :24].astype(np.float32) @ columns
        require(values.min() >= -16500 and values.max() <= 8300, "packed differences")
    coarse = [grid(*p) for p in PARAMS]
    fine = [grid(p[0], gap, 8544, 512)
            for p, gap in zip(PARAMS, [153,126,109,98,82])]
    return base[:, :24].astype('i1'), anchors.astype('i2'), np.vstack(coarse + fine)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--sample", type=int, help="only check this many first endpoints")
    parser.add_argument("--only", choices=["radial", "circle"])
    parser.add_argument("--dot", type=int, choices=[8, 0, -8, -16, -32])
    args = parser.parse_args()
    require(1 <= args.workers <= 127, "worker count")
    sites, anchors, mesh = prepare()
    n = len(sites) if args.sample is None else args.sample
    require(1 <= n <= len(sites), "sample size")
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        with (work / "input").open("wb") as stream:
            for a in (sites, anchors, mesh):
                a.tofile(stream)
        for name in ("radial", "circle"):
            if args.only and args.only != name:
                continue
            program = "check.cpp" if name == "circle" else "radial.cpp"
            subprocess.run(["g++", "-std=c++17", "-O3", "-mavx2", "-fopenmp",
                            str(HERE / program), "-o", "check"], cwd=work, check=True)
            cmd = ["./check", str(n)]
            if name == "circle" and args.dot is not None:
                cmd.append(str(args.dot))
            subprocess.run(cmd, cwd=work, check=True,
                           env={**os.environ, "OMP_NUM_THREADS": str(args.workers)})


if __name__ == "__main__":
    main()
