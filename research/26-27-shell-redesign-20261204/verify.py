"""Verify dodecad panels and the two partial-patch witnesses with exact dots."""

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'common'))
from leech import build


def golay():
    g = [sum(1 << ((j+i) % 23) for j in (0, 2, 4, 5, 6, 10, 11)) | (1 << 23)
         for i in range(12)]
    code = [0]
    for h in g:
        code += [h ^ w for w in code]
    assert len(set(code)) == 4096 and min(w.bit_count() for w in code if w) == 8
    return np.array(code, dtype=np.int64)


def validate_added(q, shell):
    q = np.asarray(q, dtype=np.int64)
    assert np.all((q*q).sum(1) == 32)
    assert np.max(np.triu(q @ q.T, 1)) <= 16
    assert np.max(q[:, :24] @ shell.T) <= 16
    assert len(np.unique(q, axis=0)) == len(q)


def analyse(item, shell, g, dest):
    dim, dc = item['dimension'], item['dodecad']
    k = dim-24
    assert dc in g and dc.bit_count() == 12
    i = np.array([j for j in range(24) if (dc >> j) & 1])
    j = np.array([j for j in range(24) if not ((dc >> j) & 1)])
    h = g[((g >> i[0]) & 1) == 0]
    assert len(h) == 2048
    assert all(np.array_equal(h ^ h[x], h[np.arange(2048)^x]) for x in range(2048))
    assert len(np.unique([int(v) & (((1<<24)-1)^dc) for v in h])) == len(h)
    tail_dims = np.arange(24, dim)
    s = np.where((h[:, None] >> np.arange(24)) & 1, -1, 1)
    incidence = np.r_[i, tail_dims]
    old = shell[(shell[:, j] == 1).all(1)][:, i]
    assert old.shape == (24, 12)
    old = np.pad(old, ((0, 0), (0, k)))
    a = np.array(item['donors'], dtype=np.int64)
    assert a.shape == (len(a), 12+k)
    assert np.all((a*a).sum(1) == 20)
    assert np.min((a[:, 12:]**2).sum(1)) >= 17
    q = np.ones((len(a), dim), dtype=np.int64)
    q[:, incidence] = a
    validate_added(q, shell)
    tile = np.r_[old, a]
    assert np.max(np.triu(tile @ tile.T, 1)) <= 4
    # An upper bound for complete copies of this particular tile.  The old
    # rows are included in every tested copy and already pass the shell test.
    b, t = tile[:, :12], tile[:, 12:]
    permutations = list(itertools.permutations(range(k)))
    signs = np.array(list(itertools.product((-1, 1), repeat=k)))
    phase = np.stack([(t[:, p]*sg) @ t.T for p in permutations for sg in signs])
    near = {2: 0, 4: 0}
    for u in s:
        dist = np.count_nonzero(u[j] < 0)
        if dist not in near:
            continue
        near[dist] += 1
        v = (b*u[i]) @ b.T
        room = 4+2*dist
        assert np.all(np.max(v+phase, axis=(1, 2)) > room)
        assert np.all(np.max(-v+phase, axis=(1, 2)) > room)
    assert near == {2: 66, 4: 495}
    c = item['characters']
    assert len(c) == k and all(0 <= v < 2048 for v in c)
    picked = item['chosen']
    assert len(set(map(tuple, picked))) == len(picked)
    z = np.empty((len(picked), dim), dtype=np.int64)
    for ix, (p, label) in enumerate(picked):
        assert 0 <= p < len(a) and 0 <= label < len(h)
        z[ix, :24] = q[p, :24]*s[label]
        z[ix, 24:] = q[p, 24:]*[(-1)**((label & v).bit_count() % 2) for v in c]
    validate_added(z, shell)
    print(f'{dim}D dodecad {dc}: {len(tile)}-row tile, all 561 near offsets '
          f'blocked for complete copies, {len(shell)+len(z):,}-point partial witness')
    if dest:
        np.savez_compressed(dest / f'dodecad_{dim}_{dc}.npz', added=z.astype(np.int8))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, help='optional directory for generated extra points')
    args = ap.parse_args()
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    shell = build().astype(np.int64)
    assert shell.shape == (196560, 24)
    for item in json.loads((HERE / 'witnesses.json').read_text()):
        analyse(item, shell, golay(), args.output)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
