"""Verify an exact normalized-integer ray patch against the pinned source."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load


def audit(x,y):
    # This calculation only screens pairs to verify with arbitrary precision.
    # Conversion to binary32 incurs relative error <= 2^-24 per component
    # (the prior binary64 normalization adds < 1e-13).  At most d rounded
    # multiply/add steps, and the absolute products sum to <=1 by Cauchy.
    # The conservative 1e-5 guard dominates the accumulated error for d<=27.
    assert 0<np.abs(y).max(initial=0)<2**53
    assert x.shape[1]==y.shape[1]<=27
    assert np.all(np.any(x,axis=1)) and np.all(np.any(y,axis=1))
    flo=lambda p: np.ascontiguousarray((p/np.linalg.norm(p.astype('f8'),axis=1,keepdims=True)).astype('f'))
    Y=flo(y); A=flo(x); BT=np.ascontiguousarray(A.T)
    xv=[int(w@w) for w in x]
    yo=y.astype(object)
    yn=[int(v@v) for v in yo]
    assert 2*int(np.max(np.abs(y)))*x.shape[1]*int(np.max(np.abs(x))) < 2**63
    checked=0
    peak=-1.
    for i in range(len(y)):
        u,v=np.nonzero(np.atleast_2d(Y[i:i+1]@BT)>.5-1e-5)
        dots=x[v]@y[i]
        for j,g in zip(v,dots):
            g=int(g)
            checked+=1
            if g>0 and 4*g*g>yn[i]*xv[j]:
                raise ValueError(f'Exact ray-stock conflict {(i,int(j))}, dot {g/(yn[i]*xv[j])**.5}')
            peak=max(peak,g/(yn[i]*xv[j])**.5)
        for j in range(i):
            g=int(yo[i]@yo[j])
            checked+=1
            if g>0 and 4*g*g>yn[i]*yn[j]:
                raise ValueError(f'Exact ray-ray conflict {(i,j)}, dot {g/(yn[i]*yn[j])**.5}')
            peak=max(peak,g/(yn[i]*yn[j])**.5)
    return checked,peak


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    arg=ArgumentParser(description=__doc__)
    arg.add_argument('dimension',type=int,choices=[26,27])
    arg.add_argument('patch',type=Path)
    arg.add_argument('--certificate26',type=Path)
    a=arg.parse_args()
    _,x,f,den=load(a.dimension,a.certificate26)
    stock=np.r_[x,f].astype(np.int64)
    assert np.array_equal(np.sum(stock**2,axis=1),
                          128*np.r_[np.ones(len(x),dtype='i8'),den]**2)
    with np.load(a.patch,allow_pickle=False) as z:
        remove=z['remove']
        y=z['integer_rays']
    assert np.issubdtype(remove.dtype,np.integer) and np.issubdtype(y.dtype,np.signedinteger)
    assert remove.ndim==1 and y.shape[1]==a.dimension
    assert np.all((0<=remove)&(remove<len(stock))) and len(remove)==len(np.unique(remove))
    kept=np.delete(stock,remove,axis=0)
    n,peak=audit(kept,y)
    print(json.dumps(dict(dimension=a.dimension,verified=len(kept)+len(y),
                          fixed=len(kept),removed=len(remove),added=len(y),
                          comparisons=(2*len(kept)+len(y)-1)*len(y)//2,
                          arbitrary_precision_comparisons=n,
                          largest_changed_dot_approx=peak)),flush=True)


if __name__=='__main__':
    main()
