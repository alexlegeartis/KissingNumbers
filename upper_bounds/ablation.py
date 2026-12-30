"""Exact sign obstructions for specific coefficients. See SYNTHESIS.md."""

import csv
import hashlib
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path

from .cap_polynomials import value
from .common import capacity
from .coupled import compact_blocks
from .neighbors import adaptive, projection
from .pfender import table

D = Path(__file__).resolve().parent
HALF = Q(1, 2)
SLICES = {"basic": (0, 47), "finite": (47, 68), "common": (68, 227),
          "adaptive": (227, 299), "fine": (299, 436), "local": (436, 438)}


def read(n):
    name = "bisectors" if n == 9 else "adaptive" if n <= 23 else "refined"
    index = json.loads((D / (name + ".json")).read_text())[str(n)]
    raw = lzma.decompress((D / index["blocks"]).read_bytes())
    if hashlib.sha256(raw).hexdigest() != index["sha256"]:
        raise ValueError(f"Certificate digest mismatch at {n}D")
    data = json.loads(raw)
    if (data["n"], data["N"], data["bits"]) != (n, index["N"], 232):
        raise ValueError(f"Unexpected certificate at {n}D")
    return data


def pair(data, t):
    """Normalized Gegenbauer recurrence for B(t)."""
    n = data["n"]
    a, b = 1, t
    value = 0
    for j, c in enumerate(data["b"], 1):
        value += c*b
        a, b = b, ((2*j+n-2)*t*b-j*a)/(j+n-2)
    return value / (1 << data["bits"])


def rooted(data, u, v, t):
    """Evaluate W from COUPLED.md by clearing the power denominators."""
    n = data["n"]
    z, r = t-u*v, (1-u*u)*(1-v*v)
    prev, cur = 0, Q(1)
    value = 0
    for k, block in enumerate(data["Y"]):
        degree = len(block)-1
        x = [u.numerator**i * u.denominator**(degree-i) for i in range(degree+1)]
        y = [v.numerator**i * v.denominator**(degree-i) for i in range(degree+1)]
        terms = sum(c*(x[i]*y[i+j] + (x[i+j]*y[i] if j else 0))
                    for i, row in enumerate(block) for j, c in enumerate(row))
        value += cur*Q(terms, (u.denominator*v.denominator)**degree)
        prev, cur = cur, ((n-3+2*k)*z*cur - k*r*prev)/(n-3+k)
    return value / (1 << data["bits"])


def charges(t, u, v, n, N, local):
    """Unsymmetrized charges in the order of the stored integer prices."""
    L, w, m = 1+t, u+v, N-2
    pos = m*max(0, max(w, 0)**2-L)
    neg = L-m*max(0, min(w, 0)**2-L)
    diff = 2*(1-t)-m*max(0, (u-v)**2-1+t)

    def hat(mesh, i):
        return max(0, 1-abs(mesh*t-i))

    def mesh(d, i, j, c):
        for k in range(i, j+1):
            yield hat(d, k)*c

    yield from mesh(16, -15, -1, min(L, -n*t)-pos)
    yield from mesh(16, -15, 8, neg)
    yield from mesh(16, 1, 8, diff)
    limits = [(-9, -5), (-6, -3), (-5, -3), (-4, -2), (-3, -2), (-3, -2), (-2, -1)]
    for k, (i, j) in enumerate(limits, 1):
        limit = (k+2)*L
        yield from mesh(16, i, j, k*max(0, k+1-limit)-m*max(0, (k+1)*max(0, w)**2-limit))
    for e in (16, 64, 256):
        for i in range(-30, 23):
            h = hat(64, i)
            yield h*(capacity(e, i, n, m)-m*max(0, 1+e*(w-1))) if h else 0
    slopes = iter(adaptive(n))
    for i in range(-75, -3):
        e, count = next(slopes), next(slopes)
        yield hat(128, i)*(count-m*max(0, 1+e*(w-1)))
    yield from mesh(64, -37, -1, min(L, -(n-1)*t+Q(31, 10000))-pos)
    yield from mesh(64, -63, 4, neg)
    yield from mesh(64, 1, 32, diff)
    for e, poly in local:
        retention = max(0, 1 + e*(u-HALF)) * max(0, 1 + e*(v-HALF))
        term = max(0, 1 + e*(t-HALF))
        if retention:
            # At these particular witnesses the two retained heights agree.
            if u != v:
                raise ValueError("unequal retained heights")
            term += m * retention * value(poly, (t-u*v)/(1-u*u))
        yield term


def obstruction(data, N, local, triple, test):
    a, b, c = triple
    det = 1 + 2*a*b*c - a*a - b*b - c*c
    if min(triple) < -1 or max(triple) > HALF or det < 0:
        raise ValueError("infeasible triple")
    cyclic = [(a, b, c), (b, c, a), (c, a, b)]
    S = sum(rooted(data, u, v, t) for t, u, v in cyclic) / 3
    B = sum(pair(data, t) for t in triple) / 3
    diag = sum(rooted(data, t, t, Q(1)) for t in triple) / 3
    one = Q(sum(data["b"]), 1 << data["bits"])

    def score(size, omit=None):
        m = size - 1
        root = ((m-1)*S + diag) / m
        edge = B + one/m
        total = (0 if omit == "root" else root) + (0 if omit == "pair" else edge)
        if "prices" in data:
            # The integer prices include the factor 1/3 for symmetrization.
            start, end = SLICES.get(omit, (0, 0))
            fees = sum(p*x for t, u, v in cyclic
                       for i, (p, x) in enumerate(zip(
                           data["prices"], charges(t, u, v, data["n"], size, local),
                           strict=True)) if not start <= i < end)
            total += Q(fees, 1 << data["grid"])
        return total

    baseline = score(N)
    trial = score(N-1) if test == "next" else score(N, test)
    if baseline > -Q(1, 1 << 30) or trial <= 0:
        raise ValueError(f"{data['n']}D {test}: failed signs {float(baseline)}, {float(trial)}")


def tests(n):
    yield from ("pair", "root", "next")
    if n < 24:
        for name in SLICES:
            if name != "local" or n == 9:
                yield name


def verify():
    with (D / "obstructions.csv").open(newline="") as src:
        rows = list(csv.DictReader(src))
    witnesses = {(int(r["dimension"]), r["test"]): tuple(
        Q(int(r[k]), int(r["denominator"])) for k in "xyz") for r in rows}
    bounds = table()
    dims = [n for n in bounds if n <= 48]
    expected = {(n, name) for n in dims for name in tests(n)}
    if len(witnesses) != len(rows) or set(witnesses) != expected:
        raise ValueError("incomplete or duplicate witnesses")
    for n in dims:
        data = read(n)
        local = [(block["e"], projection(block)[0]) for block in data.get("local", [])]
        for variant in (data, compact_blocks(data)):
            for name in tests(n):
                obstruction(variant, bounds[n]+1, local, witnesses[n, name], name)
    print(f"PASS {len(rows)-len(dims)} omissions and {len(dims)} next cardinalities on both grids")


if __name__ == "__main__":
    verify()
