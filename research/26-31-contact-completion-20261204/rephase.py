"""Price individual rephasings on existing body fibres, including algebraic tails."""

import argparse
import collections
from itertools import combinations, product
from pathlib import Path

import numpy as np

from common import base, keys
from merge import positive


def rows(k,n,value):
    p=[]
    for support in combinations(range(k),n):
        sign=np.array(list(product((-1,1), repeat=n)),dtype='i2')
        q=np.zeros((len(sign),k),dtype='i2');q[:,support]=value*sign;p.extend(q)
    return np.array(p,dtype='i2').reshape(-1,k)


def palette(k,t,rng):
    if t==32:
        a=rows(k,2,4);b=np.r_[rows(k,1,4),rows(k,4,2)];limit=2*k+68
    elif t==64:
        a=np.r_[rows(k,1,8),rows(k,4,4)];b=rows(k,2,4);limit=120
        take=2*k+140
        if len(a)>take:
            a=np.r_[a[:2*k],a[2*k:][rng.choice(len(a)-2*k,take-2*k,replace=False)]]
    elif t==48:
        a=rows(k,3,4);b=rows(k,6,2);limit=80
    else:
        raise ValueError(t)
    if len(b)>limit:
        keep=2*k if t==32 else 0
        b=np.r_[b[:keep],b[keep:][rng.choice(len(b)-keep,limit-keep,replace=False)]]
    return np.r_[a,np.zeros_like(b)],np.r_[np.zeros_like(a),b]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(26,32));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--cert29',type=Path)
    p.add_argument('--max-blockers',type=int,default=10);p.add_argument('--seed',type=int,default=108427)
    a=p.parse_args();d=a.dimension;k=d-24;cap=a.max_blockers
    x,F,den=base(d,a.cert26,a.cert29)
    tail_sq=(x[:,24:].astype('i4')**2).sum(1); ji=np.flatnonzero(tail_sq!=0)
    guard=x[ji]; gb=guard[:,:24].astype('f').T
    labels,label=np.unique(guard[:,24:],axis=0,return_inverse=True)
    basek=np.sort(keys(x)); rng=np.random.default_rng(a.seed)
    pts,irr,cost=[],[],[]
    for t2 in (32,48,64):
        b=np.unique(x[tail_sq==t2,:24],axis=0);u,v=palette(k,t2,rng)
        if not len(b) or not len(u):continue
        ar=(u.astype('i8') @ labels.astype('i8').T);br=(v.astype('i8') @ labels.astype('i8').T)
        bound=64-np.ceil(np.sqrt(t2*tail_sq[ji])).astype('i4')
        counts=collections.Counter(); budget=0
        for i in range(0,len(b),144):
            c=b[i:i+144];g=(c.astype('f')@gb).astype('i4')
            f0=c.astype('i8')@F[:,:24].astype('i8').T
            ph=F[:,24:].astype('i8');fa=u.astype('i8')@ph.T;fb=v.astype('i8')@ph.T
            for j,row in enumerate(c):
                relevant=np.flatnonzero(g[j]>bound)
                t=label[relevant]
                ban=positive(ar[:,t]+g[j,relevant]-64,br[:,t]);fees=ban.sum(1)
                fr=positive(fa+f0[j]-64*den,fb);fees+=fr.sum(1)
                for z in np.flatnonzero(fees<=cap):
                    P=np.r_[row,u[z]];R=np.r_[np.zeros(24,dtype='i2'),v[z]]
                    if not np.any(R):
                        key=keys(P[None])[0];col=np.searchsorted(basek,key);
                        if col<len(basek) and basek[col]==key:continue
                    h=np.r_[ji[relevant[ban[z]]],len(x)+np.flatnonzero(fr[z])].tolist()
                    assert len(h)==fees[z]
                    pts.append(P);irr.append(R);cost.append(h+[-1]*(cap-len(h)))
                    counts[int(fees[z])]+=1
            if i%14400==0:
                print(f'{t2} priced at body {i} / {len(b)}, phases {len(u)}, prices {dict(counts)}',flush=True)
        print(f'{t2} complete, bodies {len(b)}, phases {len(u)}, prices {dict(sorted(counts.items()))}',flush=True)
    np.savez_compressed(a.output,points=np.array(pts,dtype='i2').reshape(-1,d),
                        radicals=np.array(irr,dtype='i2').reshape(-1,d),blockers=np.array(cost,dtype='i4').reshape(-1,cap))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
