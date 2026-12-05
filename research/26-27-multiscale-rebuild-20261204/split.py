"""Break 32-projection symmetry into independently selectable subbanks."""

import argparse
from pathlib import Path

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--parts', type=int, choices=(2, 4, 8, 16, 32), default=2)
    p.add_argument('--seed', type=int, default=1)
    a = p.parse_args()
    with np.load(a.source, allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    w = d['w']
    weights = w.shape[1]//a.parts
    rng = np.random.default_rng(a.seed)
    temp = np.zeros_like(w)
    # Correlated hyperplane cuts: every class sees the same list of
    # directions and chooses class-specific equal-size halves by quantiles.
    directions = rng.integers(-9, 10, (5, w.shape[2]))
    for i, g in enumerate(w):
        levels = [np.arange(len(g))]
        for vector in directions[:a.parts.bit_length()-1]:
            stages = []
            for ids in levels:
                words = ids[np.argsort(g[ids] @ vector, kind='stable')]
                stages.extend(np.split(words, 2))
            levels = stages
        temp[i] = g[np.concatenate(levels)]
    v = temp.reshape(-1, weights, w.shape[2])
    wide = temp.reshape(-1, w.shape[2]).astype(np.float32)
    x = (wide @ wide.T).reshape(len(v), weights, len(v), weights).max(axis=(1,3)).astype(np.int16)
    b = len(d['rows'])
    d.update(w=v, rows=np.repeat(d['rows'], a.parts, axis=0),
             cls=(np.repeat(d['cls']*a.parts, a.parts).astype(np.int16) + np.tile(np.arange(a.parts), b)),
             old=np.repeat(d['old'], a.parts), cross=x,
             active=np.ravel(d['active'][:,None]*a.parts + np.arange(a.parts)))
    np.savez_compressed(a.output, **d)
    print(len(v), 'subbanks of', weights, 'projections', len(d['rows']), 'options')


if __name__ == '__main__':
    main()
