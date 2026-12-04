"""Complete affine contact corners and price their conflicts exactly."""

import argparse
import collections
from pathlib import Path
import sys

import numpy as np

from common import ROOT, base, keys, points
sys.path.insert(0,str(ROOT/'common'))
from leech import build


def donors(x,rng,anchors,samples):
    rad=(x[:,24:].astype('i4')**2).sum(1)
    outer=np.flatnonzero(rad==0); lift=np.flatnonzero(rad==32)
    aux=np.flatnonzero((rad!=0)&(rad!=32))
    def draw(ids,k):
        return rng.choice(ids,min(k,len(ids)),replace=False)
    selected=np.r_[draw(aux,anchors//3),draw(lift,anchors//3),draw(outer,anchors-2*(anchors//3))]
    selected=rng.permutation(selected)
    af=x.astype('f'); rows=[]; good_count=0; original=np.sort(keys(x))
    for i in range(0,len(selected),96):
        block=selected[i:i+96]
        dots=af[block]@af.T
        for k,r in zip(block,dots):
            c=np.flatnonzero(r==64)
            if not len(c):continue
            v=np.flatnonzero((r>=32)&(r<=64))
            co=c[rad[c]!=0];vo=v[rad[v]!=0]
            # Include both mixed-shell pairs and exclusively off-equator
            # pairs. Otherwise common equatorial contacts dominate the draw.
            for i0,j0 in ((c,vo),(co,v),(co,vo),(c,c)):
                if not (len(i0) and len(j0)):continue
                ii=rng.choice(i0,samples);jj=rng.choice(j0,samples)
                u=x[ii];v0=x[jj]; p=(u*v0).sum(1)==(r[jj]-64)
                good_count+=int(p.sum())
                if not p.any():continue
                z=u[p]+v0[p]-x[k]
                # Reject existing rows cheaply before global deduplication.
                zz=keys(z); ids=np.searchsorted(original,zz).clip(max=len(original)-1)
                nice=original[ids]!=zz
                if nice.any():rows.append(z[nice])
    y=np.unique(np.concatenate(rows),axis=0) if rows else np.zeros((0,x.shape[1]),dtype='i2')
    assert np.all((y.astype('i8')**2).sum(1)==128)
    print('anchors',len(selected),'successful sampled triples',good_count,'distinct new corners',len(y),flush=True)
    return y


def price(x,frac,den,y,cap):
    assert len(np.unique(keys(y)))==len(y)
    assert np.all((y.astype('i8')**2).sum(1)==128)
    assert not np.isin(keys(y),keys(x)).any()
    count=collections.Counter(); result=[]; losses=[]
    r=np.flatnonzero((x[:,24:]!=0).any(1)); s=np.flatnonzero((x[:,24:]==0).all(1))
    order=np.r_[r,s]; m=x[order].astype('f').T
    for i in range(0,len(y),320):
        v=y[i:i+320]
        if len(frac):
            # Integer binary32 products remain exact at these scales.
            q=v.astype('f')@frac.astype('f').T>64*den
        else:
            q=np.zeros((len(v),0),dtype=bool)
        survivors=np.arange(len(v)); toll=q.sum(1).astype('i4'); a0=[(len(x)+np.flatnonzero(r)).tolist() for r in q]
        for start in range(0,len(order),8192):
            if not len(survivors):break
            dot=v[survivors].astype('f')@m[:,start:start+8192]
            a=dot>64
            toll[survivors]+=a.sum(1)
            next0=toll[survivors]<=cap
            for k,fee in zip(survivors[next0],a[next0]):
                a0[k].extend(order[start+np.flatnonzero(fee)].tolist())
            survivors=survivors[next0]
        for k in survivors:
            fee=sorted(a0[k]); assert len(fee)==toll[k]
            count[len(fee)]+=1;result.append(v[k]);losses.append(fee+[-1]*(cap-len(fee)))
        if i%25600==0:print('priced',i+len(v),'accepted',len(result),flush=True)
    print('complete prices',dict(sorted(count.items())),flush=True)
    return np.array(result,dtype='i2').reshape(-1,x.shape[1]),np.array(losses,dtype='i4').reshape(-1,cap)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=range(26,32));p.add_argument('output',type=Path)
    p.add_argument('--cert26',type=Path);p.add_argument('--cert29',type=Path);p.add_argument('--start',type=Path)
    p.add_argument('--anchors',type=int,default=5400);p.add_argument('--samples',type=int,default=220)
    p.add_argument('--seed',type=int,default=18723);p.add_argument('--cap',type=int,default=10)
    a=p.parse_args();d=a.dimension;rng=np.random.default_rng(a.seed)
    x,f,den=base(d,a.cert26,a.cert29)
    if a.start:
        if len(f):p.error('An alternate seed is not implemented for 26D')
        x=points(a.start)
    y=donors(x,rng,a.anchors,a.samples)
    r=np.pad(2*build().astype('i2'),((0,0),(0,d-24)))
    r=r[~np.isin(keys(r),keys(x))]
    y=np.unique(np.r_[y,r],axis=0)
    print('plus equatorial refunds',len(y),flush=True)
    q,fees=price(x,f,den,y,a.cap)
    np.savez_compressed(a.output,points=q,blockers=fees)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
