"""Reproduce the alternate split or try to keep a 60th centre too."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "25-27-centres-and-frames-20261212"))
import search25 as base


def initial(source, extra):
    classes, owners, rows, angle, layout = base.initial(source, keep_all=False)
    mid, direction, labels, bulk = layout
    original = np.array(json.loads(source.read_bytes())["local_owners"])
    v = np.array([group["shift"] for group in classes])
    # The other distance-two insertion in the 990-centre graph.
    candidates = bulk[(bulk @ v.T == [8, 0, 0]).all(1)]
    candidates = candidates[(candidates @ mid[labels > 0][::3].T).max(1) <= 8]
    candidates = candidates[~(candidates == original[32]).all(1)]
    counts = (candidates @ original.T == 16).sum(1)
    assert len(candidates) == 930 and counts.min() == 2 and sum(counts == 2) == 1
    new = candidates[counts.argmin()].astype(int)
    assert np.flatnonzero(original @ new == 16).tolist() == [22, 32]
    old = owners[-1].copy()
    owners[-1] = new
    bulk = np.vstack([bulk[~(bulk == new).all(1)], old])

    def radial(x):
        return np.c_[np.tile(x*np.sqrt(.75), (2, 1)), [np.sqrt(8), -np.sqrt(8)]]

    rows[-7:-5] = radial(new)
    if extra:
        other = original[32] if extra == "original" else old
        bulk = bulk[~(bulk == other).all(1)]
        rows = np.vstack([rows[:-5], radial(other), rows[-5:]])
        owners = np.vstack([owners, other])
    return classes, owners, rows, angle, (mid, direction, labels, bulk)


def search(args):
    classes, owners, rows, t, layout = initial(args.source, args.extra)
    schedule = [(.57, 1.6, 55), (.4, 1.15, 75), (.32, .85, 105), (.21, .58, 145),
                (.15, .44, 180), (.115, .28, 240), (.09, .2, 290), (.07, .17, 360)]
    for slack in [2e-6, 1e-5, 1e-4, 5e-4]:
        for k in range(24):
            if slack == 2e-6:
                radius, margin, steps = schedule[k] if k < len(schedule) else (.044, .13, 540)
            else:
                radius, margin, steps = .026, .09, 1300
            rows, t, score = base.step(rows, t, layout, margin, radius, steps, slack)
            print(f"Margin {slack:g}  iteration {k+1}  loss {score:g}", flush=True)
            if score < 1e-18 and (slack != 2e-6 or k >= 5):
                break
        else:
            raise SystemExit("Unresolved conflicts. No file written.")
    base.save(args.output, classes, owners, rows, t, layout)
    print("Candidate written. Verify it independently before using it.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--extra", choices=["original", "mate"], help="Try a 60th split")
    search(parser.parse_args())
