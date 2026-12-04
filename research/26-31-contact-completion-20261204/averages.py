"""Test free-owner orthogonal and quarter-contact averages in 28–31 dimensions."""

import argparse
import collections
from itertools import combinations, product, permutations
from pathlib import Path
import sys

import numpy as np

from common import ROOT, base, keys
sys.path.insert(0,str(ROOT/'common'))
from leech import build


def tails(d,shape):
    n=d-24; labels=[]
    for subset in combinations(range(n),len(shape)):
        for amplitudes in sorted(set(permutations(shape))):
            v=np.zeros((1<<len(shape),n),dtype='i2')
            v[:,list(subset)]=np.array(list(product((-1,1),repeat=len(shape))),dtype='i2')*amplitudes
            labels.extend(v)
    return np.array(labels,dtype='i2').reshape(-1,n)


def price_family(d, x, L, roots, rng, anchor_limit, mates, samples, parent_dot, cap):
    k=d-24; y=x[(x[:,24:]!=0).any(1)]
    lookup={key.tobytes(): i for i,key in enumerate(keys(x))}
    loc=np.array([lookup.get(q.tobytes(),-1) for q in keys(np.pad(L,((0,0),(0,k))))])
    miss=np.flatnonzero(loc<0); anchors=rng.choice(miss,min(len(miss),anchor_limit),replace=False)
    pool=np.r_[miss,rng.choice(np.flatnonzero(loc>=0),min(14000,(loc>=0).sum()),replace=False)]
    l0=L[pool].astype('f').T; rs=[]
    for i in range(0,len(anchors),128):
        q=anchors[i:i+128]; m=L[q].astype('f')@l0
        for j,h in zip(q,m):
            c=pool[h==parent_dot]
            for ids,num in ((c[loc[c]<0],mates),(c[loc[c]>=0],max(3,mates//5))):
                if len(ids):
                    ids=rng.choice(ids,min(len(ids),num),replace=False)
                    rs.extend(zip(np.full(len(ids),j),ids))
    e=np.array(rs,dtype='i4'); e.sort(1); e=np.unique(e,axis=0); b=L[e].sum(1)
    # Uneven sums permit half-integral lifts. This pass tests integer lifts only.
    even=(b%2==0).all(1); b,e=b[even]//2,e[even]
    b,ind=np.unique(b,axis=0,return_index=True); e=e[ind]
    eq=loc[e] if parent_dot else np.full(e.shape,-1,dtype='i4')
    assert np.all((b*b).sum(1)==(128+parent_dot)//2)
    options=np.r_[tails(d,(4,4,4)),tails(d,(6,2,2,2))] if parent_dot else np.r_[tails(d,(8,)),tails(d,(4,4,4,4)),tails(d,(6,4,2,2,2))]
    # Complete axial menu plus random non-axial alternatives per body.
    axial=0 if parent_dot else 2*k
    y= y[rng.permutation(len(y))]; row=np.array([lookup[k.tobytes()] for k in keys(y)],dtype='i4')
    z=y.astype('f').T
    stock=np.sort(keys(x)); counts=collections.Counter(); parts=[]; lists=[]
    print(parent_dot,'bodies',len(b),'palette',len(options),'trials per body',samples+axial,flush=True)
    for i in range(0,len(b),96):
        u=b[i:i+96]; own=eq[i:i+len(u)]
        choices=rng.integers(axial,len(options),size=(len(u),samples))
        if axial: choices=np.c_[np.broadcast_to(np.arange(axial),(len(u),axial)),choices]
        v=np.c_[np.repeat(u,choices.shape[1],axis=0),options[choices.ravel()]].astype('i2')
        v,keep=np.unique(v,axis=0,return_index=True)
        owners=np.repeat(own,choices.shape[1],axis=0)[keep]
        vk=keys(v); pos=np.searchsorted(stock,vk).clip(max=len(stock)-1); good=stock[pos]!=vk
        v,owners=v[good],owners[good]
        active=np.arange(len(v)); toll=(owners>=0).sum(1); ev=[rr[rr>=0].tolist() for rr in owners]
        for off in range(0,len(y),4096):
            if not len(active):break
            M=v[active].astype('f') @ z[:,off:off+4096] >64
            toll[active]+=M.sum(1)
            keep=toll[active]<=cap
            for j,list0 in zip(active[keep],M[keep]):
                ev[j].extend(row[off+np.flatnonzero(list0)].tolist())
            active=active[keep]
        for j in active:
            counts[int(toll[j])]+=1
            cuts=sorted(ev[j]); assert len(cuts)==toll[j]
            parts.append(v[j]);lists.append(cuts+[-1]*(cap-len(cuts)))
        if i%9600==0:print(parent_dot,'body progress',i+len(u),dict(counts),flush=True)
    print(parent_dot,'complete prices',dict(sorted(counts.items())),flush=True)
    return np.array(parts,dtype='i2').reshape(-1,d),np.array(lists,dtype='i4').reshape(-1,cap)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(28,32));p.add_argument('output',type=Path);p.add_argument('--cert29',type=Path)
    p.add_argument('--anchors',type=int,default=950);p.add_argument('--mates',type=int,default=38)
    p.add_argument('--tails',type=int,default=22);p.add_argument('--cap',type=int,default=12);p.add_argument('--seed',type=int,default=910423)
    a=p.parse_args();d=a.dimension
    x,_,_=base(d,cert29=a.cert29); L=2*build().astype('i2'); rng=np.random.default_rng(a.seed)
    s,t=[],[]
    for dot in (32,0):
        y,e=price_family(d,x,L,None,rng,a.anchors,a.mates,a.tails,dot,a.cap);s.append(y);t.append(e)
    np.savez_compressed(a.output,points=np.concatenate(s),blockers=np.concatenate(t))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
