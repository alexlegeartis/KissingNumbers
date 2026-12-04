"""Look for spare full-angle apertures after the certified 26D recombination."""
import argparse
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.spatial import HalfspaceIntersection, QhullError
from fusion import keys


def unit(x):
    return x/np.linalg.norm(x,axis=1,keepdims=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path);p.add_argument('patch',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--pairs',action='store_true')
    a=p.parse_args()
    q=np.load(a.stock);p0=np.load(a.patch)
    x=q['integer'];r=q['frac'];n0=len(x)
    paid=p0['remove']
    keep=np.ones(len(x)+len(r),bool);keep[paid]=False
    fixed_eq=(x[:,24:]==0).all(1)&keep[:n0]
    off=unit(np.r_[x[keep[:n0]&~fixed_eq],r[keep[n0:]],p0['integer_rays']].astype('f8'))
    shell=np.pad(q['shell'],((0,0),(0,2)))
    # Start with missing rays not directly blocked by the old integer
    # midpoint layer, plus all equatorial positions moved in the patch.
    old_absent=shell[~np.isin(keys(shell),keys(x))]
    off0=x[~np.all(x[:,24:]==0,axis=1)]
    active=[]
    for lo in range(0,len(old_absent),256):
        y=old_absent[lo:lo+256]
        good=(y.astype('f')@off0.astype('f').T<=64).all(1)
        active.extend(y[good])
    active=np.array(active+list(x[paid[paid<n0]]),dtype='i2')
    B=[u.astype('f8')/np.sqrt(128) for u in active]
    if a.pairs:
        B.extend((u.astype(float)+v)/(2*np.sqrt(128)) for u,v in combinations(active,2) if 0<=u@v<128)
    B=np.array(B)
    best=0.
    for i,b in enumerate(B):
        if not np.any(b):continue
        L=np.c_[off@b,off[:,24:]]
        cap=np.array([[-1.,0,0],[1.,0,0],[0.,1,0],[0.,-1,0],[0.,0,1.],[0.,0,-1.]])
        # The original inequalities can contain many exact duplicates;
        # Omitting small normals in this discovery relaxation
        # keeps the numerical hull local; all proposals are rescanned.
        sel=(np.linalg.norm(L,axis=1)>.38)
        Q=np.r_[np.unique(L[sel],axis=0),cap]
        c=np.r_[np.full(len(Q)-len(cap),.5),0.,1.,1.,1.,1.,1.]
        try:
            poly=HalfspaceIntersection(np.c_[Q,-c],np.array([.1,0.,0.]))
        except QhullError:
            continue
        vs=poly.intersections
        dirs=np.c_[vs[:,:1]*b[:24],vs[:,1:]]
        top=np.linalg.norm(dirs,axis=1)
        for j in np.argsort(-top)[:6]:
            if top[j]<1-1e-8: break
            c=dirs[j]/top[j]
            dot=max((off@c).max(), (x[fixed_eq]@c).max()/np.sqrt(128))
            if dot < .5-2e-8:
                y=np.r_[p0['integer_rays'],np.rint(c[None,:]*10**12).astype('i8')]
                np.savez_compressed(a.output,remove=p0['remove'],integer_rays=y)
                print('new strict candidate',i,dot,flush=True)
                return
        if top.max()>best:
            best=top.max()
            print('best relaxed radius',i,best,flush=True)
    print('tested tubes',len(B),flush=True)

if __name__=='__main__':
    main()
