#!/usr/bin/env python3
"""Rebuild all eleven P48p lifts and check the final configurations offline."""

import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import numpy as np


if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "dim49-59-p48-exchanges"
BASE = HERE.parent / "dim49-59-p48-reassignment"
DIMS = range(49, 60)


def pin(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest, path


pin(OLD / "verify.py", "67cd087ac2c7e829a9db6facae418420771424b43f633df8f2fe44943b2f64b2")
pin(BASE / "verify.py", "f3efd69dbbf5583de069f20b8bd66891cf36368827ab6fe8291d8b5597642771")
spec = importlib.util.spec_from_file_location("p48_exchanges", OLD / "verify.py")
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
base = old.parent


def edits_by_line(x, lines, limit):
    """Pairs (line, local row) must be distinct and in the advertised ranges."""
    x = base.integers(x, max(lines, limit))
    assert x.ndim == 2 and x.shape[1] == 2
    assert (x >= 0).all() and (x[:, 0] < lines).all() and (x[:, 1] < limit).all()
    ids = np.sort(x[:, 0] * limit + x[:, 1])
    assert (np.diff(ids) > 0).all()
    counts = np.bincount(x[:, 0], minlength=lines)
    return np.split(ids % limit, counts.cumsum()[:-1])


def apply_edits(before, drop, add):
    assert np.isin(drop, before, assume_unique=True).all()
    assert not np.isin(add, before, assume_unique=True).any()
    after = np.union1d(np.setdiff1d(before, drop, assume_unique=True), add)
    assert len(after) == len(before) + len(add) - len(drop) > 0
    return after


def rebuild(d, source, edits, lines, old_size, size):
    prefix = f"{d}_"
    removed = edits[prefix + "drop"]
    inserted = edits[prefix + "add"]
    drop = edits_by_line(removed, lines, old_size)
    add = edits_by_line(inserted, lines, size)
    sizes, gaps = source[prefix + "sizes"], source[prefix + "gaps"]
    initial = old.decode(sizes, gaps, lines, old_size)
    groups = [apply_edits(*args) for args in zip(initial, drop, add, strict=True)]
    data = {
        prefix + "T": edits[prefix + "T"],
        prefix + "sizes": np.array([len(g) for g in groups]),
        prefix + "gaps": np.concatenate([np.diff(g, prepend=0) for g in groups]),
    }
    return data, len(removed), len(inserted)


def replay(expanded=False):
    pin(OLD / "claims.json", "4ce9abae96666639385764e121992ead7096b37c6651a7c39a7ea3b0f311560e")
    pin(OLD / "certificate.npz", "f58d7e633a8193c0c5174df592ad2298a4909e31c2506f6906ffd3d7328b94f7")
    pin(BASE / "certificate.npz", old.PARENT_DATA)
    previous = {r["dimension"]: r for r in json.loads((OLD / "claims.json").read_text())}
    result = []
    with (np.load(BASE / "certificate.npz", allow_pickle=False) as geometry,
          np.load(OLD / "certificate.npz", allow_pickle=False) as source,
          np.load(HERE / "edits.npz", allow_pickle=False) as edits):
        gram = base.integers(geometry["gram"], 100)
        assert gram.shape == (48, 48)
        assert sha256(gram.astype("<i8").tobytes()).hexdigest() == base.GRAM
        initial = base.integers(source["pool"], 100)
        pool = np.vstack((initial, base.integers(edits["extra"], 100)))
        base.check_heads(pool, gram)
        assert len(np.unique(base.keys(pool))) == len(pool)
        if expanded:
            masks = None
        else:
            base.check_local(pool[:old.PREFIX], gram)
            masks = old.conflicts(pool, gram)

        for d in DIMS:
            prefix = f"{d}_"
            tail_data = {k[len(prefix):]: geometry[k] for k in geometry.files if k.startswith(prefix)}
            lines, pure, exceptional, reserved, retired = base.tail(d, tail_data, gram)
            assignment, removed, inserted = rebuild(d, source, edits, lines, len(initial), len(pool))
            # Includes every same-line cap constraint, isometry and global
            # 48-tuple comparison, even for assignments untouched by the edits.
            retained, refill, pairs = old.verify_assignment(
                assignment, d, gram, pool, masks, lines, reserved)
            assigned = retained + refill
            count = base.SHELL + assigned + pure + exceptional - retired
            comparison = previous[d]["lower_bound"]
            gain = count - comparison
            assert comparison == base.SHELL + len(source[prefix+"gaps"]) + pure + exceptional - retired
            assert gain == inserted - removed > 0
            result.append(dict(dimension=d, comparison=comparison, removed=removed,
                               inserted=inserted, classes=lines, assigned=assigned,
                               pure=pure, exceptional=exceptional, retired=retired,
                               pairs=pairs, lower_bound=count, gain=gain))
            print(f"{d}D  {count:,}  (+{gain:,})  {assigned:,} assignments  {pairs:,} pairs",
                  flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expanded", action="store_true",
                        help="Check all pairs after applying the isometries.")
    rows = replay(parser.parse_args().expanded)
    assert rows == json.loads((HERE / "claims.json").read_text())
    print("PASS. Inherited P48p identification, minimum 6 and 52,416,000 shortest vectors.")
