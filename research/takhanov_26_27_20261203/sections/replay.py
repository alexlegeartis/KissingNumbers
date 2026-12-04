"""Reconstruct the archived sections and check every pair with the family verifier."""
import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
FAMILIES = HERE.parent / "families"
sys.path.insert(0, str(FAMILIES))
from verify_points import certify


def replay(delta_path, output):
    with np.load(delta_path) as delta:
        dimension = int(delta["dimension"])
        with np.load(FAMILIES / f"base{dimension}.npz") as base:
            rows = np.delete(base["integer"], delta["remove"], axis=0)
        integer = np.concatenate((rows, delta["add"]))
        numerators = delta["numerators"]
        expected = int(delta_path.stem.rsplit("_", 1)[1])
        assert len(integer) + len(numerators) == expected
        path = output / delta_path.name
        np.savez_compressed(path, integer=integer, numerators=numerators,
                            denominators=delta["denominators"])
    certify(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="directory for reconstructed coordinates")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        output = args.output or Path(temp)
        if output.resolve() in (HERE, FAMILIES):
            parser.error("Choose a separate output directory")
        output.mkdir(parents=True, exist_ok=True)
        for path in sorted(HERE.glob("*.npz")):
            replay(path, output)
