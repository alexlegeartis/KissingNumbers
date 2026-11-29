#!/usr/bin/env python3
"""Exact incremental verification of the 232,248-point 29D construction."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import numpy as np

BASE = "535725b88ca163f30194802929e58046e940ad041932341abf0beab5ce91cffa"
FINAL = "d6f3754adc286769336958904d2fd3f1d8e4d735b13cbda12ad1718cae1836ed"

def check(condition, message):
    if not condition:
        raise ValueError(message)

def digest(x):
    order = np.lexsort(x.T[::-1])
    return sha256(x[order].astype("<i2").tobytes()).hexdigest()

def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("predecessor", type=Path)
    ap.add_argument("--edits", type=Path, default=Path(__file__).with_name("edits.json"))
    ap.add_argument("--output", type=Path)
    arg = ap.parse_args()

    p = json.loads(arg.edits.read_text(encoding="utf-8"))
    with np.load(arg.predecessor, allow_pickle=False) as f:
        raw = f["points"]
    check(raw.shape == (232244, 29) and raw.dtype.kind in "iu", "predecessor shape or dtype")
    check(np.all(raw <= 11) and np.all(raw >= -11), "predecessor coordinate range")
    x = raw.astype(np.int64)
    check(digest(x) == BASE, "predecessor canonical SHA-256")

    r, a = (np.array(p[k], dtype=np.int64) for k in ("remove", "add"))
    check(r.shape == (20, 29) and a.shape == (24, 29), "edit shape")
    check(np.all(a <= 11) and np.all(a >= -11), "added coordinate range")
    check(np.all(np.einsum("ij,ij->i", a, a) == 128), "added squared norms")
    rem = {tuple(row) for row in r}
    check(len(rem) == len(r), "distinct removals")
    old = x[np.fromiter((tuple(row) not in rem for row in x), dtype=bool, count=len(x))]
    check(len(old) == 232224, "old source membership")
    cross = a @ old.T
    check(cross.size == 5573376 and int(cross.max()) == 64, "changed-to-retained dot")
    cross2 = (a @ a.T)[np.triu_indices(len(a), k=1)]
    check(cross2.size == 276 and int(cross2.max()) == 64, "changed-to-changed dot")

    y = np.concatenate((old, a), axis=0)
    check(p["baseline"] == len(x) and p["result"] == len(y) == 232248, "count")
    check(p["base_sha"] == BASE and p["new_sha"] == FINAL and digest(y) == FINAL, "final canonical SHA-256")
    if arg.output is not None:
        np.savez_compressed(arg.output, points=y.astype("<i2"))
    print(json.dumps(dict(points=len(y), retained=len(old), added=len(a),
                          new_old_pairs=cross.size, new_new_pairs=cross2.size,
                          max_new_old=int(cross.max()), max_new_new=int(cross2.max()),
                          sorted_int16_rows_sha256=FINAL), indent=2))

if __name__ == "__main__":
    main()
