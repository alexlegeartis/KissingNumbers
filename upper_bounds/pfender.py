"""Rational comparisons with Delsarte LP plus one Pfender function.

See PFENDER.md. This certifies a limitation of that LP class. The upper
bounds on actual codes are verified separately by the proof driver.
"""
import csv
import json
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIMS = sorted(set(range(9, 97)) - {24})
U = 2**156
H = 64


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table():
    with (HERE / "bounds_9_96.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    require([int(r["dimension"]) for r in rows] == DIMS, "wrong dimensions")
    return {int(r["dimension"]): int(r["upper"]) for r in rows}


def step_product(start, count):
    return prod(range(start, start + 2 * count, 2))


def tail_ok(n, pairs):
    # For Z the first coordinate on S^(n-2), expand
    # E[(Z^2 + t^2 (1-Z^2))^H] using mixed beta moments.
    denominator = step_product(n - 1, H)
    coeff = [
        comb(H, j) * step_product(1, H - j) * step_product(n - 2, j)
        * U**(2 * (H - j)) for j in range(H + 1)
    ]
    total = 0
    for x, w in pairs:
        y = x*x
        value = 0
        for c in reversed(coeff):
            value = value*y + c
        total += w*value
    return total < denominator * U**(2*H + 1)


def check(n, bound, pairs):
    require(type(pairs) is list and pairs, f"{n}: missing support")
    for x, w in pairs:
        require(type(x) is int and -U <= x <= U//2, f"{n}: bad node")
        require(type(w) is int and w > 0, f"{n}: bad weight")
    floor = 1 + sum(w for x, w in pairs)//U
    require(floor > bound, f"{n}: insufficient mass")
    cost = sum(w*max(0, 2*x*x - U*U) for x, w in pairs if x < 0)
    require(cost <= U**3, f"{n}: Pfender constraint failed")

    # q_k = U^k (n-2)_k P_k(x/U), with a rising factorial.
    sums = [0]*(2*H)
    for x, w in pairs:
        prev, cur = 1, (n-2)*x
        for k in range(1, 2*H):
            sums[k] += w*cur
            prev, cur = cur, (n+2*k-2)*x*cur - k*(n+k-3)*U*U*prev
    denom = U
    for k in range(1, 2*H):
        denom *= U*(n+k-3)
        require(denom + sums[k] >= 0, f"{n}: moment {k} failed")
    require(tail_ok(n, pairs), f"{n}: tail estimate failed")
    return floor


def report(bounds):
    rows = json.loads((HERE / "pfender_witnesses.json").read_text())
    require(set(rows) == set(map(str, DIMS)), "incomplete witness set")
    result = ["dimension,kissing_upper,LP_plus_Pfender_floor_at_least,guaranteed_gap,support"]
    for n in DIMS:
        pairs = rows[str(n)]
        floor = check(n, bounds[n], pairs)
        result.append(f"{n},{bounds[n]},{floor},{floor-bounds[n]},{len(pairs)}")
    return "\n".join(result) + "\n"


def verify(certificates=None):
    bounds = table()
    if certificates is not None:
        for n, bound in bounds.items():
            row = certificates[str(n)]
            claimed = row["upper"] if n > 48 else row["N"] - 1
            require(claimed == bound, f"{n}: certificate and table disagree")
    require(report(bounds) == (HERE / "pfender.csv").read_text(), "incorrect pfender.csv")
    print("PASS 87 strict comparisons with the Delsarte LP plus one Pfender function")


if __name__ == "__main__":
    verify()
    print("Run python -B -S -m upper_bounds to verify the kissing bounds too.")
