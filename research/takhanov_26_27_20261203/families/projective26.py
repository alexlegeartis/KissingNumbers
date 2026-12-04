"""Generate an antipodal 201204-point member of the 26D search."""
from pathlib import Path
import argparse
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    opt = parser.parse_args()
    root = Path(__file__).parent
    with np.load(root / "base26.npz") as source:
        x = source["integer"]
        n = source["numerators"]
        q = source["denominators"]
    ids = np.loadtxt(root / "projective26_rows.txt", dtype=int)
    assert len(set(ids)) == len(ids) == 48
    n = np.concatenate((n[ids], -n[ids]))
    q = np.tile(q[ids], 2)
    assert len(x) + len(n) == 201204
    np.savez_compressed(opt.output, integer=x, numerators=n, denominators=q)


if __name__ == "__main__":
    main()
