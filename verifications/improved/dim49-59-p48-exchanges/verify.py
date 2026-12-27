#!/usr/bin/env python3
"""Replay the eleven P48p certificates with Python and NumPy."""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "dim49-59-p48-reassignment"
PARENT_DATA = "8c73ca997f67276d72264b837a402f50ad9fb5e6e0c0b8eabc8d8036ddde0fce"
PARENT_COUNTS = "d124ae206ebce3470b59e38cc0c2ba47f5bd2fc161659d782bf2109483427bab"
PREFIX = 16_500
PR6 = {51: 52_514_772, 52: 52_613_431, 53: 52_744_740,
       54: 53_006_672, 55: 53_445_925, 56: 54_362_027}

if not __debug__:
    raise SystemExit("Run without -O. This checker requires assertions.")

# Use the same exact tail and exceptional-family checks as the preceding lift.
spec = importlib.util.spec_from_file_location("p48p_parent", PARENT / "verify.py")
parent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parent)


def conflicts(pool, gram):
    """Bit j is set when the corresponding donor conflicts with prefix row j."""
    dual = pool[PREFIX:] @ gram
    assert 48 * int(abs(pool[:PREFIX]).max()) * int(abs(dual).max()) < 2**24
    prefix = pool[:PREFIX].astype("f4")
    masks = np.empty((len(dual), (PREFIX + 7) // 8), dtype=np.uint8)
    for i in range(0, len(dual), 256):
        products = dual[i:i+256].astype("f4") @ prefix.T
        masks[i:i+256] = np.packbits(products > 2, axis=1)
    return masks


def decode(sizes, gaps, count, limit):
    """Indices start anew at zero for each line. Only the first gap may be zero."""
    sizes = parent.integers(sizes, limit)
    gaps = parent.integers(gaps, limit)
    assert sizes.shape == (count,) and np.all(sizes > 0)
    assert gaps.shape == (int(sizes.sum()),) and np.all(gaps >= 0)
    for part in np.split(gaps, sizes.cumsum()[:-1]):
        assert np.all(part[1:] > 0)
        ids = part.cumsum()
        assert ids[-1] < limit
        yield ids


def verify_assignment(data, d, g, pool, masks, lines, reserved):
    names = ("T", "sizes", "gaps")
    ts, sizes, gaps = (data[f"{d}_{name}"] for name in names)
    ts = parent.integers(ts, 100)
    assert ts.shape == (lines, 48, 48)
    assert np.all(ts @ g @ ts.transpose(0, 2, 1) == g)
    groups = list(decode(sizes, gaps, lines, len(pool)))
    n = sum(map(len, groups))
    world = np.empty((n + len(reserved), 48), dtype=np.int8)
    parent.keys(reserved)  # Check the range before narrowing the coordinates.
    world[:len(reserved)] = reserved
    pos = len(reserved)
    retained = 0
    pairs = 0
    for ids, matrix in zip(groups, ts):
        cut = int(np.searchsorted(ids, PREFIX))
        retained += cut
        if masks is not None and cut < len(ids):
            keep = np.zeros(PREFIX, dtype=bool)
            keep[ids[:cut]] = True
            donor = ids[cut:]
            assert not (masks[donor-PREFIX] & np.packbits(keep)).any()
            parent.check_local(pool[donor], g)

        # The inputs are bounded by 100. Every partial sum is at most 480,000.
        image = pool[ids].astype("f4") @ matrix.astype("f4")
        assert abs(image).max() <= 127
        world[pos:pos+len(ids)] = image
        if masks is None:
            parent.check_local(world[pos:pos+len(ids)].astype(np.int64), g)
        pairs += len(ids) * (len(ids)-1) // 2
        pos += len(ids)
    assert pos == len(world)
    assert len(np.unique(parent.keys(world))) == len(world)
    return retained, n - retained, pairs


def replay(expanded=False):
    baseline = (PARENT / "claims.json").read_bytes()
    assert sha256(baseline).hexdigest() == PARENT_COUNTS
    previous = {r["dimension"]: r["lower_bound"] for r in json.loads(baseline)}
    source = PARENT / "certificate.npz"
    assert sha256(source.read_bytes()).hexdigest() == PARENT_DATA
    result = []
    with np.load(source, allow_pickle=False) as base, \
            np.load(HERE / "certificate.npz", allow_pickle=False) as data:
        g = parent.integers(base["gram"], 100)
        assert g.shape == (48, 48)
        assert sha256(g.astype("<i8").tobytes()).hexdigest() == parent.GRAM
        pool = parent.integers(data["pool"], 100)
        assert len(pool) > PREFIX
        parent.check_heads(pool, g)
        assert len(np.unique(parent.keys(pool))) == len(pool)
        parent.check_local(pool[:PREFIX], g)
        masks = None if expanded else conflicts(pool, g)
        for d in range(49, 60):
            prefix = f"{d}_"
            z = {k[len(prefix):]: base[k] for k in base.files if k.startswith(prefix)}
            lines, pure, special, reserved, retired = parent.tail(d, z, g)
            kept, added, pairs = verify_assignment(data, d, g, pool, masks, lines, reserved)
            total = parent.SHELL + kept + added + pure + special - retired
            comparison = PR6.get(d, previous[d])
            assert total > comparison >= previous[d]
            result.append(dict(dimension=d, previous=previous[d], comparison=comparison,
                               local=PREFIX, classes=lines, retained=kept, refill=added,
                               pure=pure, exceptional=special, retired=retired,
                               lower_bound=total, gain=total-comparison))
            print(f"{d}D  {total:,}  (+{total-comparison:,})  {pairs:,} within-line pairs",
                  flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expanded", action="store_true",
                        help="Check all pairs in every transformed class directly.")
    options = parser.parse_args()
    rows = replay(options.expanded)
    assert rows == json.loads((HERE / "claims.json").read_text())
    print("PASS. Inherited P48p Gram identification, minimum 6 and 52,416,000 heads.")
