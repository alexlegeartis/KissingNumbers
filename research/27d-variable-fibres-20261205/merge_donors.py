"""Combine earlier 27D donors with enlarged-plane 26D rays and mixed frames."""
import argparse
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from plane_fusion import keys,primitive
from phase_geometry import source

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('earlier',type=Path);p.add_argument('planes',type=Path);p.add_argument('frames',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    _,x,*_=source()
    z=np.load(a.earlier)
    assert np.array_equal(z['anchor'][:,:27],x) and np.all(z['anchor'][:,27]==1)
    y=[z['points'][:,:27].astype('i8')];deg=[z['degrees']]
    price=[z['blockers']];typ=[np.zeros(len(y[0]),dtype='i1')]
    for file in sorted(a.planes.glob('priced_*.npz')):
        u=np.load(file)
        keep=~u['core']
        y.append(u['donors'][keep]);deg.append(u['degree'][keep])
        price.append(u['blockers'][np.repeat(keep,u['degree'])])
        typ.append(np.ones(int(keep.sum()),dtype='i1'))
    n=np.load(a.frames)
    for k in range(3):
        q=np.unique(n[f'axis{k}'].reshape(-1,24),axis=0)
        q=np.r_[q,-q].astype('i8')
        for s in (-8,8):
            t=np.zeros(3,dtype='i8');t[k]=s
            g=np.flatnonzero((x[:,24:]==t).all(1))
            assert len(g)==48
            pts=np.c_[q,np.repeat(t[None,:],len(q),axis=0)]
            dot=q@x[g,:24].T
            new=~np.any(dot==64,axis=1)  # unit 8 bodies equal exactly at dot 64.
            cost=dot[new]>0
            i,j=np.where(cost)
            y.append(pts[new]);deg.append(np.count_nonzero(cost,axis=1))
            price.append(g[j]);typ.append(np.full(int(new.sum()),2,dtype='i1'))
    Y=primitive(np.concatenate(y))
    C=np.concatenate(deg);K=np.concatenate(price);T=np.concatenate(typ)
    u,k=np.unique(keys(Y)[::-1],return_index=True)
    k=len(Y)-1-k
    g=csr_matrix((np.ones(len(K),'i1'),K,np.r_[0,np.cumsum(C)]),shape=(len(Y),len(x)))
    A=g[k]
    np.savez_compressed(a.output,donors=Y[k],degree=np.diff(A.indptr),blockers=A.indices,kind=T[k])
    print('distinct donors',len(k),'mixture counts',np.bincount(T[k]).tolist(),flush=True)
if __name__=='__main__':main()
