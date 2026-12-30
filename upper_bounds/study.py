"""Recompute the controlled comparisons in ranked.csv using exact bounds."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

from . import bands
from .__main__ import read_bands

HERE = Path(__file__).resolve().parent
HEADER = ("dimension,original,shared_only,shared_and_projection,joint_16,"
          "selected,layers,without_caps,without_mass,without_band")
POWERS = [1 << i for i in range(12)]


@lru_cache(maxsize=1)
def inputs():
    return read_bands(), json.loads((HERE / "ranked_49_96.json").read_text())


def trial(task):
    n, variant, layers = task
    rows, selected = inputs()
    data = rows[str(n)].copy()
    if layers is None:
        layers = selected[str(n)]["layers"]
    data["layers"] = layers
    if variant == "without_caps":
        data["caps"] = []
    elif variant == "without_mass":
        data["mass"] = 0
    elif variant == "without_band":
        del data["band"]
    try:
        value = bands.evaluate(n, data, shared=variant != "original",
                               narrow=variant not in ("original", "shared"),
                               joint=variant not in ("original", "shared", "projection"))
    except ValueError as exc:
        if not variant.startswith("without_") or str(exc) != "residual at least one":
            raise
        return "unbounded"
    return value // 1


def report(jobs):
    rows, selected = inputs()
    variants = [(s, 16) for s in ("original", "shared", "projection")]
    variants += [("joint", k) for k in POWERS]
    variants += [("without_" + s, None) for s in ("caps", "mass", "band")]
    tasks = [(n, v, k) for v, k in variants for n in range(49, 97)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        results = dict(zip(tasks, pool.map(trial, tasks), strict=True))
    yield HEADER
    for n in range(49, 97):
        best, layers = min((results[n, "joint", k], k) for k in POWERS)
        if (selected[str(n)] != dict(upper=best, layers=layers)
                or results[n, "original", 16] != rows[str(n)]["upper"]):
            raise ValueError(f"{n}D: inconsistent proof index")
        fixed = [results[n, v, 16] for v in ("original", "shared", "projection", "joint")]
        omitted = [results[n, v, k] for v, k in variants[-3:]]
        yield ",".join(map(str, [n, *fixed, best, layers, *omitted]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if not 1 <= args.jobs <= 127:
        parser.error("--jobs must be between 1 and 127")
    output = "\n".join(report(args.jobs)) + "\n"
    print(output, end="")
    if output != (HERE / "ranked.csv").read_text():
        raise ValueError("table mismatch")
