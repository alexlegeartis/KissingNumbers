"""Combinatorial single-axis doublings on all native projection classes."""
import argparse
import json
from pathlib import Path
import numpy as np


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    q=np.load(a.stock);Z=q['frames'][:,:8,:8];U=Z.reshape(-1,8).astype('i2')
    W=q['projection'];cls=np.arange(len(U))//8
    g=q['graph'].reshape(135,32,135,32).max((1,3));dots=np.abs(U @ U.T)
    cap=64-g[cls[:,None],cls].astype('i2')
    same=g[cls[:,None],cls].astype('i2')
    allowed=(cls[:,None]!=cls)&(dots<=64-2*same)
    assert np.all(dots[(cls[:,None]!=cls)]<=cap[(cls[:,None]!=cls)])
    assert np.all(dots[allowed]<=16)
    degrees=allowed.sum(1);ident=np.unique(key(U));kind=np.searchsorted(np.sort(ident),key(U))
    print(json.dumps(dict(vertices=len(U),distinct_axes=len(ident),edges=int(allowed.sum()//2),
                          degrees=np.unique(degrees,return_counts=True)[0].tolist(),
                          degree_hist=np.unique(degrees,return_counts=True)[1].tolist(),allowed_body_dot_max=16,
                          welch_single_line_capacity=15,three_axis_total_bound=196560+64*45+12)),flush=True)
    np.savez_compressed(a.output,good=allowed,axes=U,classes=cls,labels=kind)
    with a.output.with_suffix('.in').open('wb') as f:
        np.array([len(U)],dtype='<i4').tofile(f);allowed.astype('i1').tofile(f)


if __name__=='__main__':main()
