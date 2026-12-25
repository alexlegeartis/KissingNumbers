"""Offline proof replay. See upper_bounds/README.md for the argument."""

import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import subprocess
import tempfile
from fractions import Fraction as Q

from .kernel import build, cube, dy, extra, increment
from .bounds import capacity, combine, pair_poly, pairbound, root

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "calistra_25_48.json.xz"


def compile_checker(exe):
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-fno-strict-overflow",
            str(HERE / "triple.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def triple(exe, d, ordinates):
    if len(ordinates) != (d + 1) ** 3:
        raise ValueError("wrong number of ordinates")
    data = str(d) + "\n" + " ".join(map(str, ordinates)) + "\n"
    result = subprocess.run([str(exe)], input=data, text=True, capture_output=True)
    if result.returncode or not result.stdout.startswith("PASS "):
        raise ValueError("triple check failed " + result.stderr + result.stdout)
    return result.stdout.strip()


def check(n, seed, reference, cert, exe):
    d = seed["d_bv"]
    if (
        n != seed["dim"]
        or not 3 <= n <= 48
        or not 2 <= d <= 28
        or len(seed["G"]) != d + 1
    ):
        raise ValueError("bad seed dimension or degree")
    S, D, K = build(n, seed["G"])
    if cert is None:
        # Our independent derivation uses no b00 or b01 and no reported
        # objective. Only b11 enters the old triple threshold.
        N = reference["upper"] + 1
        a = list(map(dy, seed["a"]))
        h1, h3 = reference["tilt"]
        H = [Q(h1, 2**60), Q(0), Q(h3, 2**60)]
        beta = dy(seed["b"]["b11"]) + Q(reference["floor"], 2**60)
        free = reference["free"]
        caps = []
    else:
        N = cert["N"]
        if type(N) is not int or not 3 <= N <= reference["upper"]:
            raise ValueError("no strict integer improvement")
        a = [Q(x, 2**48) for x in cert["a"]]
        H = list(map(Q, cert["H"]))
        beta = Q(cert["beta"])
        free = cert["free"]
        caps = [(Q(h), Q(price)) for h, price in cert["caps"]]
        features = [(k, Q(x), Q(y), Q(w)) for k, x, y, w in cert["extras"]]
        if any(type(k) is not int or not 1 <= k <= d for k, _, _, _ in features):
            raise ValueError("bad projected degree")
        S, D = increment(S, D, d, extra(n, features))

    if len(a) != 2 * d or len(H) > d:
        raise ValueError("bad harmonic degree")
    cost = sum(price * capacity(n, h) for h, price in caps)
    U = pairbound(pair_poly(n, S, D, a), caps)
    gap = combine(K, S, D, N, U, a, H, beta, free, cost)
    if gap <= 0:
        raise ValueError("cardinality comparison failed at N=" + str(N))
    T, R = cube(S, D, d)
    status = triple(exe, d, root(T, R, n, d, H, beta))
    return N - 1, gap, status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "dimension", type=int, nargs="*", help="Default is all available rows"
    )
    parser.add_argument(
        "--reference",
        action="store_true",
        help="Replay Kremer's comparison bounds instead",
    )
    args = parser.parse_args()
    refs = json.loads((HERE / "reference.json").read_text())
    certs = json.loads((HERE / "certificates.json").read_text())
    archive = json.loads(lzma.decompress(ARCHIVE.read_bytes()))
    table = refs if args.reference else certs
    dims = args.dimension or sorted(map(int, table))
    if (
        set(archive) != set(refs)
        or set(refs) != set(certs)
        or set(certs) != {str(n) for n in range(25, 49)}
    ):
        raise ValueError("inconsistent dimension lists")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        compile_checker(exe)
        for n in dims:
            key = str(n)
            if key not in table:
                parser.error(f"no certificate for dimension {n} in this run")
            ref = refs[key]
            raw = archive[key]
            if hashlib.sha256(raw.encode()).hexdigest() != ref["sha256"]:
                raise ValueError("seed hash mismatch")
            data = None if args.reference else certs[key]
            upper, gap, status = check(n, json.loads(raw), ref, data, exe)
            # The displayed decimal only describes the exact positive margin.
            print(f"{status} tau({n}) <= {upper} margin={float(gap):.8g}", flush=True)
    print(f"PASS {len(dims)} unrestricted bounds")


if __name__ == "__main__":
    main()
