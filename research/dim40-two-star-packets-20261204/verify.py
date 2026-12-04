#!/usr/bin/env python3
"""Check conditional 40D star packets against Carder's archived stock."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import itertools
import json

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = 1_139_175
SHA = "69051f0e81e1472f4418c331da6728b330665749dedac7acdc7e03c6071b6342"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def positive(a, b):
    """Sign of a + b sqrt(41), using small exact integers."""
    return ((a >= 0) & (b >= 0) & ((a != 0) | (b != 0))
            | ((a >= 0) & (b < 0) & (a*a > 41*b*b))
            | ((a < 0) & (b > 0) & (41*b*b > a*a)))


def main():
    source = (HERE.parent / "carder/zenodo-24619144"
              / "kissing-records-2026-11-28.zip")
    with ZipFile(source) as outer:
        inner = outer.read("kissing-40-1139175-submission.zip")
    with ZipFile(BytesIO(inner)) as archive:
        raw = archive.read("witness.npz")
    check(sha256(raw).hexdigest() == SHA, "Incorrect Carder witness")
    with np.load(BytesIO(raw), allow_pickle=False) as data:
        supports = list(map(int, data["supports"]))
        old_stars = data["stars"].astype(np.int64)
        roots = data["roots"].astype(np.int64)
    slots = np.array([[i for i in range(40) if u >> i & 1] for u in supports])
    stats = []
    for packet in json.loads((HERE / "packets.json").read_text()):
        blocker = packet["blocked_octad"]
        check(blocker in supports and len(packet["banks"]) == 2, "Bad packet")
        new = []
        faces = []
        for bank in packet["banks"]:
            rows = np.array(bank["stars"], dtype=np.int64)
            center = bank["center"]
            leaves = bank["leaves"]
            check(len(set(leaves)) == 4 and center not in leaves, "Bad star")
            shape = np.zeros(40, dtype=np.int64)
            shape[leaves] = 1
            shape[center] = 2
            check(rows.shape == (16, 40) and np.all(abs(rows) == shape),
                  "Wrong shape or population")
            face = sum(1 << i for i in [center, *leaves]) & blocker
            check(face.bit_count() == 4 and face >> center & 1, "Wrong blocker face")
            faces.append(face)
            new.extend(rows)
        check(faces[0] & faces[1] == 0 and faces[0] | faces[1] == blocker,
              "The two blocker faces must partition the octad")
        new = np.array(new)
        check(new.shape == (32, 40) and len({tuple(r) for r in new}) == 32,
              "Repeated or missing direction")
        dots = new @ new.T
        np.fill_diagonal(dots, 0)
        check(dots.max() <= 4 and (new @ old_stars.T).max() <= 4,
              "A new star clashes with another star")
        dirty = np.flatnonzero((np.abs(new[:, slots]).sum(2) > 4).any(0))
        check([supports[i] for i in dirty] == [blocker], "Incorrect octad blockers")
        # A star has at most five occupied coordinates. For the one blocker,
        # the remaining octad sign positions can always enforce even parity.
        # With one retained daughter hot at position i the unnormalized
        # product is a + b sqrt(41) and the daughter norm is 84 - 4 sqrt(41).
        a = new.sum(1)[:, None] + new
        b = -new
        excess = positive(a, b) & positive(4*(a*a + 41*b*b) - 8*84, 8*a*b + 32)
        check(not excess.any(), "A star clashes with a central daughter")
        # Dense rows have squared norm 40. The worst raw product is at most 6.
        check(np.all(np.abs(new).sum(1)**2 <= 80), "A star can clash with dense rows")
        bad_roots = (new @ roots.T > 2).any(0)
        loss = int(bad_roots.sum())
        check(loss == 24, "Wrong root debit")
        patch = BASE - 128 + len(new) - loss
        stats.append({"blocked_octad": blocker, "stars_added": len(new),
                      "roots_removed": loss, "net_star_root_gain": len(new)-loss,
                      "points_before_refill": patch,
                      "refill_points_required": BASE + 1 - patch})
    check(len(stats) == 4 and len({u["blocked_octad"] for u in stats}) == 4,
          "Wrong number of packets")
    print(json.dumps({"dimension": 40, "base_count": BASE, "packets": stats},
                     indent=2))


if __name__ == "__main__":
    main()
