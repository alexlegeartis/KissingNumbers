"""Read the witnessed cardinalities without running the discovery search."""

import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent


def results():
    out=[]
    for r in json.loads((HERE/'manifest.json').read_text())['records']:
        with np.load(HERE/r['coordinates'],allow_pickle=False) as z:
            count,dim=z['points'].shape
        if (count,dim)!=(r['count'],r['dimension']):
            raise ValueError('Witness shape does not match the manifest')
        out.append({'dimension':dim,'total':count})
    return out


if __name__=='__main__':
    for row in results():print(json.dumps(row))
