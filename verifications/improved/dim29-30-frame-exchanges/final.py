"""Read the two frame exchange certificates for the repository registry."""
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def results():
    records = json.loads((HERE / 'manifest.json').read_text())
    if [r['dimension'] for r in records] != [29, 30]:
        raise ValueError('Expected records for 29D and 30D')
    rows = []
    for record in records:
        d = record['dimension']
        with np.load(HERE / f'data/coordinates{d}.npz', allow_pickle=False) as archive:
            if archive['points'].shape != (record['count'], d):
                raise ValueError('Witness size disagrees with manifest')
        rows.append(dict(dimension=d, total=record['count']))
    return rows


if __name__ == '__main__':
    print(json.dumps(results()))
