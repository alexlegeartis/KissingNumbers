"""Reproduce the frame partition and check the large first move in each dimension."""
import json
import sys

import numpy as np

from verify import DATA, HERE, check, keys, read_points, undo

sys.path.insert(0, str(HERE.parents[2] / 'common'))
from leech import build


I = np.array([0, 2, 4, 5, 6, 10, 11, 23])
J = np.setdiff1d(np.arange(24), I)


def frames():
    shell = 2 * build().astype(np.int16)
    mixed = shell[np.sum(shell[:, I]**2, axis=1) == 64]
    a, i = np.unique(mixed[:, I], axis=0, return_inverse=True)
    b, j = np.unique(mixed[:, J], axis=0, return_inverse=True)
    check((len(a), len(b)) == (2160, 4320), 'Projection counts')
    check(np.all(np.bincount(i.ravel()) == 32), 'Fibre size')
    groups = j.ravel()[i.ravel().argsort()].reshape(-1, 32)
    labels = np.unique(np.sort(groups, axis=1), axis=0)
    check(labels.shape == (135, 32), 'Frame count')
    check(np.array_equal(np.sort(labels.ravel()), np.arange(len(b))), 'Partition')
    heads = b[labels]
    gram = heads @ heads.transpose(0, 2, 1)
    check(np.all(np.sort(gram, axis=2) == [-64] + [0]*30 + [64]), 'Signed axes')
    return heads


def split(x):
    return [np.sum(x[:, side]**2, axis=1) for side in (I, J)]


def symbols(x, heads):
    """Count first-move midpoint additions by complementary frame."""
    a, b = split(x)
    rows = keys(x[(a == 32) & (b == 64)][:, J])
    return {f: n for f, frame in enumerate(heads)
            if (n := int(np.isin(rows, keys(frame)).sum()))}


def layer(x):
    a, b = split(x)
    return x[(a == 0) & (b == 64)]


def assignments(x, heads, labels):
    out = {}
    for f in labels:
        y = x[np.isin(keys(x[:, J]), keys(heads[f]))]
        tails, counts = np.unique(y[:, 24:], axis=0, return_counts=True)
        check(np.all(counts == 32), f'Incomplete frame {f}')
        check(int(np.max(tails @ tails.T - 64*np.eye(len(tails), dtype=int))) == 0,
              f'Repeated head on incompatible tails in frame {f}')
        out[f] = tails
    return out


def describe(record, heads):
    d = record['dimension']
    current = read_points(DATA / f'coordinates{d}.npz')
    with np.load(DATA / f'exchange{d}.npz', allow_pickle=False) as archive:
        for i, step in reversed(list(enumerate(record['steps']))):
            before = undo(current, archive, i, step)
            if i == 0:
                gain = symbols(archive['added0'], heads)
                loss = symbols(archive['removed0'], heads)
                break
            current = before
    old, new = layer(before), layer(current)
    axial = np.count_nonzero(new[:, 24:], axis=1) == 1
    signed = new[~axial]
    if d == 29:
        check(gain == {39: 144, 69: 352, 72: 208, 108: 320, 133: 400} and not loss,
              '29D midpoint frames')
        check((len(old), len(new), axial.sum()) == (2416, 1808, 320), '29D layer sizes')
        for f, t in assignments(signed, heads, [15, 120]).items():
            check(len(t) == 8 and np.all(t[:, 4] == 0), '29D tail support')
            check(np.all(np.count_nonzero(t > 0, axis=1) % 2 == int(f == 120)), 'Parity')
    else:
        check(gain == {7: 256, 11: 256} and loss == {11: 256, 84: 256}, '30D midpoint frames')
        check((len(old), len(new), axial.sum()) == (3680, 3712, 384), '30D layer sizes')
        check(np.all(np.unique(new[axial, 24:], axis=0, return_counts=True)[1] == 32),
              '30D axial coverage')
        design = {7: (2, 5), 77: (2, 5), 11: (0, 3), 84: (0, 3), 47: (0, 1),
                  55: (2, 4), 115: (2, 4)}
        for f, t in assignments(signed, heads, design).items():
            check(len(t) == 8 and np.all(t[:, design[f]] == 0), '30D tail support')
            check(np.all(np.count_nonzero(t > 0, axis=1) % 2 == int(f in (77, 84, 115))),
                  'Parity')
        codes = assignments(signed, heads, [15, 41, 72, 120])
        for t in codes.values():
            check(len(t) == 12 and np.all(np.abs(t @ t.T) % 64 == 0), 'Tail orthoplex')
            check({tuple(np.flatnonzero(row == 0)) for row in t} == {(0, 2), (1, 4), (3, 5)},
                  '30D matching')
        check(len(np.unique(np.vstack(list(codes.values())), axis=0)) == 48, 'Distinct tails')
    print(f'{d}D  {len(before)} -> {len(current)}  midpoint insertions by frame {gain}')


if __name__ == '__main__':
    partition = frames()
    for entry in json.loads((HERE / 'manifest.json').read_text()):
        describe(entry, partition)
