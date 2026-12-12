"""Read the 31-dimensional witness size for the repository registry."""
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def results():
    record = json.loads((HERE / 'manifest.json').read_text())
    with np.load(HERE / 'data/coordinates.npz', allow_pickle=False) as archive:
        n, d = archive['points'].shape
    if (n, d) != (record['count'], 31):
        raise ValueError('Witness size disagrees with manifest')
    return [{'dimension': d, 'total': n}]


if __name__ == '__main__':
    print(json.dumps(results()[0]))
