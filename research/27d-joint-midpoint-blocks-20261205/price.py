"""Price signed contact lifts on all deleted endpoints against the pinned stock."""
import argparse
from itertools import permutations
from pathlib import Path
import json
from math import gcd

import numpy as np
from numba import njit, prange


def bank():
    native = sorted(set(permutations((4, 4, 0))) | set(permutations((4, -4, 0))) | set(permutations((-4, -4, 0))))
    return np.array(native, dtype='i2')


def palette(expand):
    P=bank().astype('i8');Z={(*u,1) for u in P}
    if expand:
        for i,j in [(0,1),(0,2),(1,2)]:
            for c,s,d in ((12,5,13),(20,21,29),(24,7,25)):
                for sign in (-1,1):
                    S=P*d
                    S[:,i]=c*P[:,i]-sign*s*P[:,j]
                    S[:,j]=sign*s*P[:,i]+c*P[:,j]
                    for x in S:
                        div=gcd(d,gcd(int(x[0]),gcd(int(x[1]),int(x[2]))))
                        Z.add((*map(int,x//div),d//div))
    alt=np.asarray(sorted(Z),dtype='i2')
    assert np.all((alt[:,:3].astype('i8')**2).sum(1)==32*alt[:,3].astype('i8')**2)
    return alt[:,:3],alt[:,3]


@njit(cache=True, parallel=True)
def price(dots, headroom, cap, old_type, pos, neg, ceiling):
    n = len(dots)
    out = np.full((n, len(cap)), 32767, dtype=np.int16)
    for i in prange(n):
        h = headroom[i]
        hist = np.zeros((6,11), np.int16)
        tally = 0
        for j in range(len(old_type)):
            d = dots[i,j]
            if d <= 32:continue
            if d>64:
                tally+=1
                if tally>ceiling:break
            hist[old_type[j], (d-40)//8] += 1
        if tally>ceiling:continue
        for j in range(6):
            for k in range(9,-1,-1):
                hist[j,k]+=hist[j,k+1]
        for t in range(len(cap)):
            if h[0]<cap[t,0] or h[1]<cap[t,1] or h[2]<cap[t,2] or cap[t,3]==0:continue
            k=0
            for g in range(6):
                k+=hist[g,pos[t,g]]+hist[g,neg[t,g]]
            if k <= ceiling:out[i,t]=k
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--ceiling',type=int,default=32)
    p.add_argument('--expanded',action='store_true')
    a=p.parse_args()
    with np.load(a.stock) as s:
        b,edges,old_pos=[s[k] for k in ('body','edges','old_pos')]
    with np.load(a.phases) as z:
        m,t,x,guard=[z[k] for k in ('body','tail','base','guards')]
    X=x[guard];H=[]
    for k in range(3):
        unit=np.zeros(3);unit[k]=8
        plus=X[np.all(X[:,24:]==unit,axis=1),:24]
        minus=X[np.all(X[:,24:]==-unit,axis=1),:24]
        assert len(plus)==48 and np.array_equal(np.unique(plus,axis=0),np.unique(minus,axis=0))
        H.append(plus)
    H=np.concatenate(H).astype('f').T
    P=bank()
    ix=np.nonzero(P)[1].reshape(-1,2)[:,0]
    half=P[P[np.arange(len(P)),ix]>0]
    table={tuple(v):i for i,v in enumerate(half)}
    typ=np.array([table[tuple(u)] if tuple(u) in table else table[tuple(-u)] for u in t],dtype='i2')
    P,den=palette(a.expanded)
    dot=np.abs(P.astype('i8') @ half.astype('i8').T)
    div=den[:,None].astype('i8')
    # First bin with body dot strictly larger than the threshold.
    pos=np.maximum(0,((64-40)*div-dot)//(8*div)+1).astype('i2')
    neg=np.maximum(0,((64-40)*div+dot)//(8*div)+1).astype('i2')
    assert neg.max()<11
    cap=(np.abs(8*P)+div-1)//div
    pair_rows=np.flatnonzero((X[:,:24]==0).all(1))
    assert len(pair_rows)==12
    pole_legal=(P.astype('i8') @ X[pair_rows,24:].astype('i8').T <= 64*div).all(1)
    ncap=np.c_[cap,pole_legal].astype('i2')
    M=np.ascontiguousarray(m.astype('f').T)
    keep=[];prices=[];head_count=0
    hist=np.zeros(a.ceiling+1,'i8')
    for k in range(0,len(b),896):
        L=b[k:k+896].astype('f')
        hd=(64-(L@H).reshape(-1,3,48).max(2)).astype('i2')
        sel=np.flatnonzero((hd[:,None,:]>=cap[pole_legal]).all(2).any(1))
        head_count+=len(sel)
        if not len(sel):continue
        D=(L[sel]@M).astype('i1');D[D<0]=0
        assert not np.any(D%8) and D.max()<=96
        score=price(D,hd[sel],ncap,typ,pos,neg,a.ceiling)
        mask=(score<=a.ceiling).any(1)
        keep.append(k+sel[mask]);prices.append(score[mask])
        ss=score[mask].min(1)
        hist+=np.bincount(ss,minlength=len(hist))
        if k//896%500==0:print(k,len(sel),int(hist.sum()),flush=True)
    j=np.concatenate(keep);q=np.concatenate(prices)
    assert np.isin(old_pos,j).all()
    included=np.isin(j,old_pos)
    print(json.dumps(dict(total=len(b),head_eligible=head_count,priced=len(j),new=int((~included).sum()),
                          price_hist=hist.tolist(),new_hist=np.bincount(q[~included].min(1),minlength=len(hist)).tolist())),flush=True)
    np.savez_compressed(a.output,stock_rows=j,body=b[j],edges=edges[j],cost=q,tails=P,den=den,old_map=np.searchsorted(j,old_pos))


if __name__=='__main__':
    main()
