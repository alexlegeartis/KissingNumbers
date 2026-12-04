"""Exact larger-to-smaller sections over signed partitions of the tail axes."""

import argparse
import itertools
from pathlib import Path
import sys

import numpy as np

from common import ROOT, base, keys, points, save
sys.path.insert(0,str(ROOT/'common'))
from leech import build


def catalogue(n):
    # Each nontrivial balanced component contributes a signed-sum-zero block.
    # All unbalanced/free components are represented by their union.
    def walk(left,free,zeros,blocks,rank):
        if not left:
            yield free,zeros,blocks,rank;return
        i,*tail=left;tail=tuple(tail)
        yield from walk(tail,free+(i,),zeros,blocks,rank+1)
        yield from walk(tail,free,zeros+(i,),blocks,rank)
        for k in range(1,len(tail)+1):
            for rem in itertools.combinations(tail,k):
                b=(i,*rem);left0=tuple(j for j in tail if j not in rem)
                for sign in itertools.product((-1,1),repeat=k):
                    yield from walk(left0,free,zeros,blocks+((b,(1,*sign)),),rank+k)
    yield from walk(tuple(range(n)),(),(),(),0)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=(29,30,31));p.add_argument('output',type=Path)
    p.add_argument('--cert29',type=Path);p.add_argument('--start',type=Path)
    a=p.parse_args();d=a.dimension;k=d-24;a.output.mkdir(parents=True,exist_ok=True)
    x=points(a.start) if a.start else base(d,cert29=a.cert29)[0]
    L=2*build().astype('i2'); L=L[np.lexsort(L.T[::-1])];
    zero=~x[:,24:].any(1); X=x[~zero]; tail=X[:,24:]
    eq=~np.isin(keys(L),keys(x[zero,:24])); absent=np.flatnonzero(eq); assert (~eq).sum()==zero.sum()
    tf,label,mult=np.unique(tail,axis=0,return_inverse=True,return_counts=True)
    coords=L[absent].astype('f').T; fees=[]
    # Pricing only roots absent from the source is complete because every
    # source row clears every retained equatorial root.
    for i,t in enumerate(tf):
        body=X[label==i,:24]; cut=np.zeros(len(absent),dtype=bool)
        for j in range(0,len(body),128):cut|=(body[j:j+128].astype('f')@coords>64).any(0)
        fees.append(int.from_bytes(np.packbits(cut,bitorder='little').tobytes(),'little'))
    best={}; best_coordinate={}; count={}
    for fr,ze,bl,r in catalogue(k):
        if r<2 or r>=k:continue
        count[r]=count.get(r,0)+1
        ok=~tf[:,list(ze)].any(1)
        for c,h in bl:ok&=(tf[:,c]@h==0)
        js=np.flatnonzero(ok); n=int(mult[js].sum()); paid=0
        for i in js:paid|=fees[i]
        total=len(L)+n-paid.bit_count()
        if total>best.get(r,0):
            best[r]=total
            print(d,'to',24+r,'points',total,'free',fr,'zeros',ze,'sum-zero',bl,flush=True)
        if not bl and total>best_coordinate.get(r,0):
            best_coordinate[r]=total
            ids=np.array([i for i in range(len(absent)) if (paid>>i)&1],dtype='i4')
            keep=np.ones(len(L),dtype=bool);keep[absent[ids]]=False
            Y=np.r_[np.pad(L[keep],((0,0),(0,r))),X[ok[label]][:,np.r_[np.arange(24),np.array(fr)+24]]]
            assert len(Y)==total; save(a.output/f'coordinate{d}_to{24+r}.npz',Y)
    print('final',d,'best',best,'coordinate',best_coordinate,'planes',count,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
