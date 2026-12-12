"""Read the two verified counts for the repository registry."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parent / "data"


def results():
    records = json.loads((DATA / "verification.json").read_text())
    if [row["dimension"] for row in records] != [28, 31]:
        raise ValueError("Expected 28D and 31D verification receipts")
    totals = []
    for row in records:
        d = row["dimension"]
        with np.load(DATA / f"coordinates{d}.npz", allow_pickle=False) as archive:
            x, y = archive["points"], archive["extra"]
        n = len(x) + len(y)
        design = DATA / f"design{d}.npz"
        if (row["status"] != "PASS" or row["points"] != n or
                x.shape[1:] != (d,) or y.shape[1:] != (d,) or
                sha256(x.tobytes() + y.tobytes()).hexdigest() != row["coefficient_sha256"] or
                sha256(design.read_bytes()).hexdigest() != row["design_sha256"]):
            raise ValueError(f"{d}D certificate and verification receipt disagree")
        totals.append(dict(dimension=d, total=n))
    return totals


if __name__ == "__main__":
    print(json.dumps(results()))
