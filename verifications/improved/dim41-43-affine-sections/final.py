"""Count the three affine configurations from their family and point arrays."""
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def results():
    records = []
    for dimension in (41, 42, 43):
        with np.load(HERE / f"configuration_{dimension}.npz", allow_pickle=False) as data:
            sizes = data["populations"]
            assert sizes.shape == data["radii"].shape and np.all(sizes > 0)
            assert len(data["tiny_bodies"]) == len(data["tiny_heads"])
            pure_count = len(data["pure"])
            if dimension == 43:
                with np.load(HERE / "heads_43.npz", allow_pickle=False) as heads:
                    for key in ("heads", "tiny_heads"):
                        assert heads[key].shape == data[key].shape
                    pure_count = len(heads["pure"])
            total = int(sizes.sum()) + len(data["tiny_bodies"]) + pure_count
            records.append({"dimension": dimension, "total": total})
    return records


if __name__ == "__main__":
    print(json.dumps(results(), indent=2))
