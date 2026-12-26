"""Optional comparison to the seven cited NPZ inputs in their original coordinate order."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from verify import HERE, build, decode, norm, primitive, require, unpaired
import numpy as np


def original(path, row):
    d = row["dimension"]
    require(sha256(path.read_bytes()).hexdigest() == row["source_sha256"], "source digest")
    wide = np.empty((0, d), object)
    with np.load(path, allow_pickle=False) as data:
        if d == 25:
            a = data["points"]
            require(np.array_equal(data["metric"], np.eye(d)), "25D metric")
            mask = a[:, -1, :].any(axis=1)
            require(not a[~mask, :, 1:].any(), "unexpected equator digits")
            bulk = a[~mask, :, 0]
            rays = a[mask]
            wide = np.zeros(rays.shape[:2], object)
            for i in reversed(range(rays.shape[2])):
                wide = (wide << 62) + rays[:, :, i].astype(object)
        elif d == 26:
            bulk = data["fixed_integer"]
            wide = data["integer_rays"].astype(object)
        else:
            bulk = data["points"]
    x = bulk.astype(np.int16)
    require(np.array_equal(x, bulk) and (norm(x) == (32 if d == 25 else 128)).all(),
            "source normalization")
    return x, primitive(wide)


def compare(row, shell, folder):
    d = row["dimension"]
    before, rays = original(folder / f"d{d}.npz", row)
    after, wide, move, _, _ = decode(row, shell)
    keys = set(map(tuple, rays.tolist()))
    require(len(keys) == len(rays) and keys == set(map(tuple, wide.tolist())), "ray set")
    # The moving rows have nonzero tails shorter than any original integral lift.
    old = set(map(bytes, before))
    require(len(old) == len(before) and len(old) + len(keys) == row["published"], "source size")
    common = len(old.intersection(map(bytes, np.delete(after, move, axis=0))))
    changed = len(old) - common
    initial = unpaired(before) + sum(tuple(-v) not in keys for v in rays)
    require(changed == row["changed"] and initial == row["initial_unpaired"], "source comparison")
    print(f"{d}D  {changed:,} changed  {initial:,} originally unpaired")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="directory with d25.npz through d31.npz")
    args = parser.parse_args()
    base = build()
    for record in json.loads((HERE / "claims.json").read_text()):
        compare(record, base, args.folder)
