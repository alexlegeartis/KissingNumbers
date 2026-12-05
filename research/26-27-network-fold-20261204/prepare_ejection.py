"""Make an exact conflict graph for a pointwise 26D/27D midpoint ejection search."""

import argparse
import itertools
from pathlib import Path

import numpy as np

from verify import positive, shell
from verify_atlas import atlas


def phases(d):
    if d == 26:
        k = 3
        # Consecutive 30 degree directions in Q(sqrt(3)), modulo sign.
        axes = [([4,4],[0,0]), ([-2,2],[2,2]), ([2,2],[-2,2]),
                ([-4,4],[0,0]), ([-2,-2],[-2,2]), ([-2,2],[-2,-2])]
    else:
        k = 2
        axes = []
        for i,j in itertools.combinations(range(3), 2):
            for z in (-4,4):
                x = np.zeros(3, dtype='i8')
                x[i], x[j] = 4,z
                axes.append((x, np.zeros(3, dtype='i8')))
        for i in range(3):
            x = np.zeros(3, dtype='i8')
            x[i] = 4
            axes.append((np.zeros(3, dtype='i8'), x))
    return k, np.array([s*np.array(a) for a in axes for s in (1, -1)], dtype='i8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness', type=Path)
    parser.add_argument('output', type=Path)
    cli = parser.parse_args()
    body, owner = atlas()
    with np.load(cli.witness, allow_pickle=False) as z:
        assert not np.any(z['b'])
        pts = z['a'].astype('i8')
        off = len(z['owners'])
    old, aux = pts[:off], pts[off:]
    d = pts.shape[1]
    k, palette = phases(d)
    a,b = palette.transpose(1,0,2)
    count = len(a)
    dot_a = a @ a.T + k*(b @ b.T)
    dot_b = a @ b.T + b @ a.T
    assert np.all(dot_a.diagonal() == 32) and not dot_b.diagonal().any()
    weights = 1 << np.arange(count)
    ph_a, ph_b = aux[:, 24:] @ a.T, aux[:, 24:] @ b.T
    # These are upper limits-checked signed tail options with all aux fixed.
    raw = []
    for i in range(0,len(body),256):
        p = body[i:i+256].astype('i8') @ aux[:, :24].T - 64
        raw.append(~positive(p[:,:,None] + ph_a, ph_b, k).any(1) @ weights)
    allowed = np.concatenate(raw).astype('<i4')
    keep = allowed > 0
    body, owner, allowed = body[keep], owner[keep], allowed[keep]
    root_id, inv = np.unique(owner, return_inverse=True)
    roots = shell().astype('i8')
    reserved = np.concatenate([(r @ aux[:,:24].T > 64).any(1) for r in np.array_split(roots, 64)])
    signed = {tuple(p): j for j,p in enumerate(a) if not b[j].any()}
    loc = {tuple(p): j for j,p in enumerate(body)}
    seed = np.zeros(len(body), dtype='i4')
    for p in old:
        seed[loc[tuple(p[:24])]] |= 1 << signed[tuple(p[24:])]
    assert np.all((allowed & seed) == seed)
    assert set(seed) <= {0, *(3 << j for j in range(0,count,2))}
    selected = seed > 0
    seed_gain = 2*selected.sum() - (~reserved[np.unique(owner[selected])]).sum()
    print(f'{d}D seed size {196560 + len(aux) - reserved.sum() + seed_gain}, {len(body)} bodies', flush=True)
    # Any body dot <=32 leaves enough room for every tail pair. Binary32
    # products here are exact because the integral body norms are sqrt(96).
    xyz = body.astype('f')
    records, used = [], set()
    for start in range(0,len(xyz),256):
        dot = xyz[start:start+256] @ xyz.T
        i, j = np.where(dot > 32)
        f = i+start < j
        i, j = i[f], j[f]
        v = dot[i,j].astype('i4')
        used.update(map(int, np.unique(v)))
        records.append(np.c_[i+start,j,v].astype('<i4'))
    levels = sorted(used)
    masks = np.array([positive(dot_a-(64-v),dot_b,k) @ weights for v in levels], dtype='<i4')
    with cli.output.open('wb') as f:
        h = [d,len(body),len(root_id),count,sum(map(len,records)),1,len(levels),len(aux)-int(reserved.sum())]
        np.array(h, dtype='<i4').tofile(f)
        masks.tofile(f)
        inv.reshape(-1,2).astype('<i4').tofile(f)
        allowed.tofile(f)
        reserved[root_id].astype('<i4').tofile(f)
        for row in records:
            row[:,2] = np.searchsorted(levels, row[:,2])
            row.tofile(f)
        score = np.full(len(seed), -1, dtype='<i4')
        score[selected] = np.frexp(seed[selected] & -seed[selected])[1]-1
        score.tofile(f)
    np.savez_compressed(cli.output.with_suffix('.npz'), body=body, edges=owner,
                        palette=palette, radicand=k, presold=np.flatnonzero(reserved), other=aux)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
