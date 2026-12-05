"""Verify a signed 27D block rewire independently of optimizer tables."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive, load_points


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('witness',type=Path);p.add_argument('--full',action='store_true');p.add_argument('--export',type=Path)
    a=p.parse_args()
    X=load_points().astype('i2')
    with checked_archive('d27_certificate.npz') as z:
        drop=z['deleted_leech_indices']
    sys.path.insert(0,str(HERE.parent.parent/'common'))
    from leech import build
    L=2*build().astype('i2');L=L[np.lexsort(L.T[::-1])]
    W=np.load(a.witness);A,R,owners=[W[k].astype('i2' if k!='owners' else 'i8') for k in ('add','remove','owners')]
    C=np.isin(key(X),key(R))
    assert C.sum()==len(R)==len(np.unique(key(R)))
    assert np.all(np.isin(owners,drop)) and np.all(owners[:,0]!=owners[:,1])
    assert np.array_equal(L[owners].sum(1),2*A[:,:24])
    assert np.all((L[owners[:,0]]*L[owners[:,1]]).sum(1)==64)
    assert np.all((A.astype('i8')**2).sum(1)==128)
    assert not np.isin(key(A),key(X[~C])).any()
    F=X[~C];y=np.r_[F,A]
    assert np.all(A.astype('i8')@F.astype('i8').T<=64)
    aa=A.astype('i8')@A.astype('i8').T
    assert np.all(aa[np.triu_indices(len(A),1)]<=64)
    contacts=None
    if a.full:
        xy=y.astype('f');xyT=np.ascontiguousarray(xy.T);contacts=0;npair=0
        assert np.all((y.astype('i8')**2).sum(1)==128)
        for i in range(0,len(y),320):
            d=xy[i:i+320]@xyT[:,i:]
            m=len(d);d[:,:m][~np.triu(np.ones((m,m),bool),1)]=0
            assert d.max()<=64
            contacts+=int(np.count_nonzero(d==64))
            npair+=m*(len(y)-i-m)+m*(m-1)//2
        assert npair==len(y)*(len(y)-1)//2
    print(json.dumps(dict(count=len(y),replaced=len(R),new=len(A),verified_changed_pairs=len(A)*len(F)+len(A)*(len(A)-1)//2,
                          all_pairs=len(y)*(len(y)-1)//2 if a.full else None,contacts=contacts)),flush=True)
    if a.export:np.savez_compressed(a.export,coordinates=y)


if __name__=='__main__':main()
