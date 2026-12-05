"""Harvest off-ray directions after releasing literal shared midpoint guards."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import multiprocessing as mp
import numpy as np
from scipy.spatial import HalfspaceIntersection, QhullError
from sections import bank, key, upper_profile, checked_archive, load_points


def normalized_key(rows):
    g=np.gcd.reduce(np.abs(rows),axis=1)
    return rows//g[:,None]


def harvest(c):
    F=np.array([X[:,j]@c[j].astype('f') for j in TRIO],dtype='i2').T
    D=np.c_[F,T]
    fixed=D[EQ]
    added=D[~EQ]
    cost=(added.astype('i4')@START.T>64).sum(0)
    order=np.lexsort((np.arange(len(cost)),cost))
    rays=[]
    metrics=[]
    for k in order[:2]:
        ignore=added.astype('i4')@START[k]>64
        normal=np.r_[upper_profile(fixed),upper_profile(added[~ignore])]
        normal=upper_profile(normal)
        H=np.c_[normal.astype('f8'),np.full(len(normal),-64.)]
        H=np.r_[H,np.c_[-np.eye(3),np.zeros((3,4))]]
        try:
            q=HalfspaceIntersection(H,np.r_[np.full(3,.01),np.zeros(3)])
        except QhullError:
            continue
        norms=(q.intersections**2)@np.r_[np.full(3,32.),np.ones(3)]
        metrics.append((int(cost[k]),float(norms.max())))
        v=q.intersections[norms>128+1e-7]
        p=np.zeros((len(v),27))
        for i,j in enumerate(TRIO):
            p[:,j]=v[:,i,None]*c[j]
        p[:,24:]=v[:,3:]
        r=np.rint(p*10000).astype('i4')
        initial=np.r_[c,START[k,3:]][None,:]
        rays.extend(normalized_key(np.r_[r,initial]))
    return rays,metrics


def main():
    global X,T,TRIO,EQ,START
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=24)
    a=p.parse_args()
    stock=np.load(a.stock)
    with checked_archive('d27_certificate.npz') as z:
        old=z['added_integer'][z['midpoint_rows']]
        c=bank(stock,z['deleted_leech_indices'])
    c=c[~np.isin(key(c),key(old[:,:24]))]
    fixed=load_points().astype('i2')
    X=np.ascontiguousarray(fixed[:,:24],dtype='f')
    T=fixed[:,24:]
    EQ=(T==0).all(1)
    TRIO=stock['trio']
    START=np.array([[1,1,1,*v] for v in product((-4,0,4),repeat=3)
                    if np.count_nonzero(v)==2],dtype='i4')
    rays=[]
    stats=[]
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for q,s in E.map(harvest,c):
            rays.extend(q)
            stats.extend(s)
    r=np.unique(np.array(rays,dtype='i4'),axis=0)
    I=normalized_key(fixed.astype('i4'))
    key0=lambda x:np.ascontiguousarray(x,dtype='i4').view('V108').ravel()
    r=r[~np.isin(key0(r),key0(I))]
    fit=np.array((r.astype('i8')**2).sum(1),dtype='i8')
    assert 128*int(fit.max())<(1<<48)
    ptr=[0];block=[]
    # Float products only filter a conservative band. Every retained conflict
    # list is subsequently checked in signed integer arithmetic.
    S=fixed.astype('f').T.copy()
    for i in range(0,len(r),96):
        x=r[i:i+96].astype('i8')
        z=x.astype('f')@S
        rad=np.sqrt(32*fit[i:i+len(z)])[:,None]
        for j,y in enumerate(x):
            ids=np.flatnonzero(z[j]>=rad[j,0]-128)
            num=fixed[ids].astype('i8')@y
            bad=ids[(num>0)&(num*num>32*fit[i+j])]
            block.extend(bad.tolist());ptr.append(len(block))
    print('fits',len(stats),'best post-release squared norm',max(v for k,v in stats),
          'novel rounded rays',len(r),'minimum blockers',int(np.min(np.diff(ptr))),flush=True)
    np.savez_compressed(a.output,rays=r,norm=fit,ptr=ptr,block=block,stats=stats)


if __name__=='__main__':
    main()
