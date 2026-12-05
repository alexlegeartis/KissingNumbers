"""Enumerate shorter midpoint bodies with signed rational-ray tails."""
import argparse
from itertools import permutations, product
from math import isqrt
from pathlib import Path
import json
import numpy as np
from numba import njit,prange


def palette(d=4):
    # Listed in numerator units for a denominator-four midpoint body. A row
    # is eventually normalized as a rational ray, with no snap to the shell.
    seed=[(17,15,0),(18,14,0),(19,13,0),(20,12,0),(20,8,8),(21,8,8),
          (22,9,0),(22,9,4),(24,8,0),(24,6,6),(26,4,0),(18,10,10),
          (20,10,6),(22,6,6),(21,11,0),(23,9,0),(16,13,10),(19,11,8),
          (17,12,10),(23,6,3),(18,12,9)]
    Z=set()
    for row in seed:
        for u in set(permutations(row)):
            for sig in product((-1,1),repeat=3):
                t=tuple(u[j]*sig[j] for j in range(3));i=next(x for x in t if x)
                if i>0:Z.add(t)
    Q=np.asarray(sorted(Z),dtype='i2');norm=96*d*d+(Q.astype('i8')**2).sum(1)
    bound=np.array([isqrt(32*int(u)) for u in norm],dtype='i2')
    return Q,norm,bound


@njit(cache=True,parallel=True)
def score(dots,head,shape,caps,kind,p1,p2,ceiling):
    n=len(dots);m=len(shape)
    out=np.full((n,m),32767,dtype=np.int16)
    for i in prange(n):
        h=head[i];hist=np.zeros((6,11),np.int16)
        for j in range(len(kind)):
            u=dots[i,j]
            if u>=32:hist[kind[j],(u-32)//8]+=1
        for j in range(6):
            for k in range(9,-1,-1):hist[j,k]+=hist[j,k+1]
        for t in range(m):
            if h[0]>caps[t,0] or h[1]>caps[t,1] or h[2]>caps[t,2]:continue
            c=0
            for j in range(6):c+=hist[j,p1[t,j]]+hist[j,p2[t,j]]
            if c<=ceiling:out[i,t]=c
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int,default=17);p.add_argument('--limit',type=int);p.add_argument('--stride',type=int,default=1);p.add_argument('--old-bank',type=Path);a=p.parse_args()
    z=np.load(a.phases);q=np.load(a.stock);X=z['base'];B=q['body'];old=z['body'];T=z['tail'];G=X[z['guards']]
    # A row coming from a contracted whole chord needs only its two shell
    # endpoints. This deck uses only the originally absent endpoints.
    U,N,V=palette();re=G[(G[:,:24]==0).all(1),24:];assert len(re)==12
    ok=(U@re.T<=V[:,None]).all(1);U,N,V=U[ok],N[ok],V[ok]
    C=[]
    for j in range(3):
        s=np.zeros(3);s[j]=8;h=G[np.all(G[:,24:]==s,axis=1),:24];m=G[np.all(G[:,24:]==-s,axis=1),:24]
        assert len(h)==48 and np.array_equal(np.unique(h,axis=0),np.unique(m,axis=0));C.append(h)
    H=np.concatenate(C).astype('f').T
    cap=(V[:,None]-np.abs(8*U))//4
    ps=np.argmax(T!=0,axis=1);sign=T[np.arange(len(T)),ps]>0;T=np.where(sign[:,None],T,-T)
    R,ty=np.unique(T,axis=0,return_inverse=True);assert len(R)==6
    D=np.abs(U @ R.T);p1=np.maximum(0,(V[:,None]-D-128)//32+1);p2=np.maximum(0,(V[:,None]+D-128)//32+1)
    assert p1.max()<11 and p2.max()<11 and p1.min()>=0
    F=np.ascontiguousarray(old.astype('f').T);hold=[];T0=[];charge=[];elig=0;cand=0
    stop=min(a.limit or len(B),len(B))
    # The norm test for this entire bank is analytic: it is greater than
    # 128*d^2, so the normalized body lies strictly inside the chord.
    assert np.all(N>128*16)
    for k in range(0,stop,896):
        idx=np.arange(k,min(stop,k+896),a.stride);BB=B[idx].astype('f')
        hd=(BB@H).reshape(-1,3,48).max(2).astype('i2')
        use=np.flatnonzero((hd[:,None,:]<=cap).all(2).any(1));elig+=len(use)
        if not len(use):continue
        g=(BB[use]@F).astype('i1');assert not (g%8).any() and g.max()<=96
        price=score(g,hd[use],U,cap,ty.ravel(),p1,p2,a.ceiling)
        i,j=np.where(price<=a.ceiling)
        if len(i):hold.append(idx[use[i]]);T0.append(j);charge.append(price[i,j]);cand+=len(i)
        if (k//896)%400==0:print(k,elig,cand,flush=True)
    idx=np.concatenate(hold) if hold else np.empty(0,'i4');t=np.concatenate(T0) if T0 else idx.copy();p=np.concatenate(charge) if charge else idx.copy()
    Y=np.c_[4*B[idx].astype('i2'),U[t]]
    print(json.dumps(dict(bodies=stop,head_eligible=elig,lines=len(U),priced=len(idx),
                          distinct_bodies=len(np.unique(idx)),hist=np.bincount(p,minlength=a.ceiling+1).tolist())),flush=True)
    np.savez_compressed(a.output,donor=Y,body_index=idx,tails=U[t],owners=q['units'][q['edges'][idx]],price=p,palette=U)


if __name__=='__main__':main()
