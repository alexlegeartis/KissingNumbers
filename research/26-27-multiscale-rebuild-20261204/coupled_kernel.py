"""Prepare central ray donors with the native exterior intentionally unfrozen."""

import argparse
import json
from pathlib import Path

import numpy as np

import paths  # Locate the authenticated native input module.
from native import ROOT
from sections import load_chart


def chart(dim, blocks, plane):
    m = np.array(json.loads(blocks.read_text())['frame_rows'], dtype=np.int64)
    if dim == 26:
        return m, np.ones(10, dtype=np.int64)
    f = np.zeros((11, 11), dtype=np.int64)
    f[:8, :8] = m[:8, :8]
    h, k = [8+int(q) for q in plane]
    left = 27-h-k
    f[h,h] = f[h,k] = f[k,h] = f[left,left] = 8
    f[k,k] = -8
    w = np.ones(11, dtype=np.int64)
    w[left] = 2
    return f, w


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dim', type=int, choices=(26, 27))
    p.add_argument('certificate', type=Path)
    p.add_argument('blocks', type=Path)
    p.add_argument('model', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--plane', default='01', choices=('01', '02', '12'))
    p.add_argument('--height', type=int, default=5)
    p.add_argument('--cap', type=int, default=2)
    p.add_argument('--hold-axes', action='store_true')
    a = p.parse_args()
    p_old, _, stock, _, _, w = load_chart(a.dim, a.blocks, a.certificate, a.plane)
    f, weights = chart(a.dim, a.blocks, a.plane)
    assert np.array_equal(w, weights)
    with np.load(a.model, allow_pickle=False) as z:
        k, j = z['k'], z['j']
        keep = z['fixed']
    assert np.all(np.any(keep[:,j],axis=1))  # This model removes the whole old kernel.
    raw = keep[:,k].astype(np.int64) @ f.T
    assert np.all(raw % 32 == 0)
    hard = np.unique(raw//32, axis=0)
    assert set(map(tuple, hard)).issubset(set(map(tuple, p_old)))
    soft = sorted(set(map(tuple, p_old))-set(map(tuple, hard)))
    mag, index, freqs = np.unique(abs(hard), axis=0, return_inverse=True, return_counts=True)
    complete = freqs == 1 << np.count_nonzero(mag, axis=1)
    mag_full = mag[complete]
    maximal = [not np.any(np.all(mag_full>=r,axis=1)&np.any(mag_full!=r,axis=1)) for r in mag_full]
    always, conditional = mag_full[maximal], hard[~complete[index]]
    fixed_axes = sum(1 << int(i) for i in np.unique(np.argmax(abs(stock[:20]), axis=1))) if a.hold_axes else 0
    doubled = -1 if a.dim == 26 else int(np.argmax(weights))
    blockers = stock[20:] if a.hold_axes else stock
    scale = (blockers*blockers*weights).sum(1)
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out/'grid.input').open('w') as stream:
        print(len(weights),a.height,a.cap,fixed_axes,doubled,file=stream)
        for b in (always,conditional,np.c_[blockers,scale]):
            print(len(b),file=stream); np.savetxt(stream,b,fmt='%i')
    np.savez_compressed(a.out/'kernel_model.npz',f=f,k=k,j=j,weights=weights,
                        soft=np.asarray(soft),fixed=hard,stock=stock,blockers=blockers,
                        hold=20 if a.hold_axes else 0,dim=a.dim)
    print('fixed profiles',len(hard),'mutable-only profiles',len(soft),
          'fixed unconditional',len(always),'fixed signed',len(conditional),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
