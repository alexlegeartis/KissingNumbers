"""Reproduce the 25D graph of possible split centres and its missing sign mate."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'verifications/improved/dim25-critical-cluster/source'))
from verify_general import independent_shell

DIGEST = '9c1e833046d06eba996cbe785f8490c16d2175374db7dbce8eba628e5c922ceb'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    args = parser.parse_args()
    raw = args.certificate.read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError('Expected the pinned version 0.3 certificate')
    data = json.loads(raw)
    shifts = np.array([group['shift'] for group in data['classes']])
    centres = []
    endpoints = set()
    for i, group in enumerate(data['classes']):
        left = np.asarray(group['owners'])
        right = left + shifts[i]
        endpoints.update(map(tuple, np.vstack((left, right))))
        if i:
            centres.extend(left + right)  # twice the midpoint
    shell, _ = independent_shell()
    pool = np.array(sorted(set(shell) - endpoints), dtype=np.int16)
    pool = pool[((pool @ shifts.T) == [8, 0, 0]).all(1)]
    good = pool[(pool @ np.asarray(centres).T).max(1) <= 16]
    graph = good @ good.T == 16
    if len(pool) != 4730 or len(good) != 990 or not np.all(graph.sum(1) == 100):
        raise ValueError('Unexpected centre graph')

    selected = np.array(data['local_owners'])
    index = {tuple(x): i for i, x in enumerate(good)}
    ids = np.array([index[tuple(x)] for x in selected])
    reflected = selected.copy()
    reflected[:, shifts[2] != 0] *= -1
    mates = np.array([index[tuple(x)] for x in reflected])
    missing = np.setdiff1d(mates, ids)
    if len(missing) != 1 or len(ids) != 59:
        raise ValueError('Unexpected partial symmetry')
    extended = np.r_[ids, missing]
    adj = graph[np.ix_(extended, extended)]
    degrees = np.bincount(adj.sum(1))
    if degrees.tolist() != [10, 44, 6]:
        raise ValueError('Unexpected degrees')
    print(f'{len(pool)} projected centres, {len(good)} survivors, degree 100')
    print('Missing sign mate', good[missing[0]].tolist())
    print('Adjacent original owners (zero based)', np.flatnonzero(adj[-1]).tolist())
    print('Induced edges before and after', adj[:-1, :-1].sum()//2, adj.sum()//2)
    print('The proposed 60 centres still need a feasible assignment of points.')


if __name__ == '__main__':
    main()
